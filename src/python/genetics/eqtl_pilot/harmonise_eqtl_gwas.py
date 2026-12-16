import csv
import hashlib
import json
import os
import subprocess

from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import duckdb
from pyliftover import LiftOver

previous = Path(os.environ["IGA_PREVIOUS"])
ref = Path(os.environ["IGA_REF"])
raw = Path(os.environ["IGA_RAW"])
out = Path(os.environ["IGA_OUT"])
gwas = Path(os.environ["IGA_GWAS"])
hg19 = Path(os.environ["IGA_HG19"])
ld = Path(os.environ["IGA_LD"])

def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(
            handle, "sha256"
        ).hexdigest()

def literal(value):
    return "'" + str(value).replace("'", "''") + "'"

def write_tsv(path, rows):
    assert rows, f"Empty output: {path}"
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(rows[0]),
            delimiter="\t",
            lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)

report = json.loads(
    (previous / "reference_qc_report.json").read_text()
)

assert report["exact_reconstruction_passed"]
assert report["consolidated_associations"] == 153620

for name, expected in report["reference_sha256"].items():
    assert digest(ref / name) == expected, name

for name, expected in report["output_sha256"].items():
    assert digest(previous / name) == expected, name

assert digest(gwas) == (
    "c366ffd1b4466195ab3f0ae9dcb9081ee626ac90ae7e2184c3680f78084dff5c"
)

assert digest(Path(str(gwas) + ".tbi")) == (
    "0d57e7f1b0d29cba3c3ceb233a6575b0dfbfde8f2afa567a06ef9b4a200be5bd"
)

assert digest(hg19) == (
    "92b96d16b307d824f3b6b9dc63feb237a75226f82ca2166d51ecec039bee4449"
)

print("PASS: All reference and GWAS inputs verified.", flush=True)

# Read a single genomic base using a FASTA index.
# Positions supplied to this function are 1-based.

class IndexedFasta:

    def __init__(self, path):

        self.handle = path.open("rb")
        self.index = {}

        with Path(str(path) + ".fai").open() as f:

            for line in f:

                name, length, offset, bases, width, *_ = (
                    line.rstrip().split("\t")
                )

                self.index[name] = tuple(
                    map(int, (length, offset, bases, width))
                )

    def base(self, chrom, pos):

        length, offset, bases, width = self.index[chrom]

        assert 1 <= pos <= length

        i = pos - 1

        byte = offset + (i // bases) * width + i % bases

        self.handle.seek(byte)

        result = self.handle.read(1).decode().upper()

        assert result in "ACGTN"

        return result

    def close(self):
        self.handle.close()

fasta37 = IndexedFasta(hg19)
fasta38 = IndexedFasta(ref / "chr1.fa")

assert fasta37.index["chr1"][0] == 249250621
assert fasta38.index["chr1"][0] == 248956422

to37 = LiftOver(
    str(ref / "hg38ToHg19.over.chain.gz")
)

to38 = LiftOver(
    str(ref / "hg19ToHg38.over.chain.gz")
)

# A mapping must be unique.
# Do not select the highest-scoring hit when
# multiple mappings are available.

def unique_mapping(converter, pos):

    hits = converter.convert_coordinate(
        "chr1", pos - 1
    ) or []

    if len(hits) != 1:
        return None

    chrom, position, strand, score = hits[0]

    return chrom, position + 1, strand

lead37 = unique_mapping(to37, 113834946)
lead38 = unique_mapping(to38, 114377568)

assert lead37 == ("chr1", 114377568, "+"), lead37
assert lead38 == ("chr1", 113834946, "+"), lead38

assert fasta37.base("chr1", 114377568) == "A"
assert fasta38.base("chr1", 113834946) == "A"

print("PASS: PTPN22 lead reciprocal mapping verified.")

# Build a union of variant inventories.
# Identical variants across cell types must have
# identical biological identifiers.

datasets = report["datasets"]

variants = {}

for dataset in datasets:

    name = dataset["dataset_id"]

    with (previous / f"{name}.reference_audit.tsv").open() as f:

        for row in csv.DictReader(f, delimiter="\t"):

            key = row["variant"]

            identity = (
                int(row["position_grch38"]),
                row["reference_allele"],
                row["alternate_allele"],
                row["status"]
            )

            if key in variants:
                assert variants[key] == identity

            variants[key] = identity

print("Union of distinct eQTL variants:", len(variants))

mapping = {}

for key, (pos, ra, aa, status) in sorted(variants.items()):

    row = {
        "variant": key,
        "position_grch38": pos,
        "position_grch37": "",
        "ref": ra,
        "alt": aa,
        "variant_key_grch37": "",
        "mapping_status": "",
        "harmonisation_status": "",
        "gwas_rsid": "",
        "gwas_beta": "",
        "gwas_se": "",
        "gwas_p_value": "",
        "gwas_reported_grch38": "",
        "in_primary_ld_panel": False
    }

    mapping[key] = row

    if status == "non_snp_deferred":
        row["mapping_status"] = "non_snp_deferred"
        continue

    if fasta38.base("chr1", pos) != ra:
        row["mapping_status"] = "grch38_reference_mismatch"
        continue

    hit = unique_mapping(to37, pos)

    if hit is None:
        row["mapping_status"] = "unmapped_or_multiple"
        continue

    chrom, pos37, strand = hit

    if chrom != "chr1" or strand != "+":
        row["mapping_status"] = "other_chromosome_or_strand"
        continue

    row["position_grch37"] = pos37

    if unique_mapping(to38, pos37) != ("chr1", pos, "+"):
        row["mapping_status"] = "reciprocal_mapping_failed"
        continue

    if fasta37.base("chr1", pos37) != ra:
        row["mapping_status"] = "grch37_reference_mismatch"
        continue

    row["variant_key_grch37"] = f"1:{pos37}:{ra}:{aa}"

    if {ra, aa} in ({"A", "T"}, {"C", "G"}):
        row["mapping_status"] = "palindromic_deferred"
        continue

    row["mapping_status"] = "reciprocal_reference_match"

fasta37.close()
fasta38.close()

candidates = [
    row for row in mapping.values()
    if row["mapping_status"] == "reciprocal_reference_match"
]

assert candidates

keys = [row["variant_key_grch37"] for row in candidates]

assert len(keys) == len(set(keys))

start = min(row["position_grch37"] for row in candidates)
end = max(row["position_grch37"] for row in candidates)

region = f"1:{start}-{end}"

print("GWAS query region:", region, flush=True)

# Query the existing indexed GWAS file rather than
# loading the entire genome-wide dataset.

conda = os.environ.get("CONDA_EXE", "conda")

with (out / "gwas_regional_extract.tsv").open("w") as handle:

    subprocess.run(
        [
            conda, "run",
            "--no-capture-output",
            "-n", "iga-genetics",
            "tabix", "-h",
            str(gwas), region
        ],
        stdout=handle,
        check=True
    )

gwas_rows = {}
gwas_positions = set()

with (out / "gwas_regional_extract.tsv").open() as f:

    reader = csv.DictReader(f, delimiter="\t")

    required = {
        "variant_key",
        "position_grch37",
        "reference_allele",
        "alternate_allele",
        "effect_allele",
        "other_allele",
        "beta",
        "standard_error",
        "p_value",
        "rsid",
        "position_grch38_reported"
    }

    assert required.issubset(reader.fieldnames), reader.fieldnames

    for row in reader:

        key = row["variant_key"]

        assert key not in gwas_rows

        assert row["effect_allele"] == row["alternate_allele"]
        assert row["other_allele"] == row["reference_allele"]

        gwas_rows[key] = row
        gwas_positions.add(int(row["position_grch37"]))

assert gwas_rows

with ld.open() as f:

    ld_keys = {
        row["variant_key"]
        for row in csv.DictReader(f, delimiter="\t")
    }

assert len(ld_keys) == 2197
assert "1:114377568:A:G" in ld_keys

# Match only exact allele-aligned canonical keys.

for row in mapping.values():

    if row["mapping_status"] != "reciprocal_reference_match":

        row["harmonisation_status"] = row["mapping_status"]
        continue

    key = row["variant_key_grch37"]

    match = gwas_rows.get(key)

    if match is None:

        if row["position_grch37"] in gwas_positions:

            row["harmonisation_status"] = (
                "gwas_position_present_alleles_differ"
            )

        else:

            row["harmonisation_status"] = "gwas_variant_absent"

        continue

    row["gwas_rsid"] = match["rsid"]
    row["gwas_beta"] = match["beta"]
    row["gwas_se"] = match["standard_error"]
    row["gwas_p_value"] = match["p_value"]

    reported = match["position_grch38_reported"]

    row["gwas_reported_grch38"] = reported

    if reported in {"", ".", "NA"}:

        row["harmonisation_status"] = (
            "gwas_reported_grch38_missing"
        )
        continue

    if int(reported) != row["position_grch38"]:

        row["harmonisation_status"] = (
            "gwas_reported_grch38_disagreement"
        )
        continue

    row["harmonisation_status"] = "primary_exact_match"

    row["in_primary_ld_panel"] = key in ld_keys

lead = mapping["chr1_113834946_A_G"]

assert lead["harmonisation_status"] == "primary_exact_match"
assert lead["gwas_rsid"] == "rs2476601"
assert lead["in_primary_ld_panel"]

print("PASS: Lead variant harmonised.")
print(json.dumps(lead, indent=2))

mapping_path = out / "variant_harmonisation.tsv"

write_tsv(mapping_path, list(mapping.values()))

mapping_counts = Counter(
    row["mapping_status"]
    for row in mapping.values()
)

final_counts = Counter(
    row["harmonisation_status"]
    for row in mapping.values()
)

print("\n===== VARIANT MAPPING COUNTS =====")
print(json.dumps(mapping_counts, indent=2))

print("\n===== FINAL HARMONISATION COUNTS =====")
print(json.dumps(final_counts, indent=2))

# Join the mapping to each cell-type association table.
# Keep excluded variants in the audit table.

con = duckdb.connect()

con.execute("SET threads = 2")
con.execute("SET memory_limit = '1GB'")

con.execute(f"""
    CREATE TABLE mapping AS
    SELECT *
    FROM read_csv(
        {literal(mapping_path)},
        delim = '\\t',
        header = true,
        all_varchar = true
    )
""")

summaries = []
gene_coverage = []

for dataset in datasets:

    name = dataset["dataset_id"]

    source = (
        previous / f"{name}.associations.parquet"
    )

    print(f"\n===== HARMONISE {name} =====")

    con.execute("DROP VIEW IF EXISTS joined")

    con.execute(f"""
        CREATE VIEW joined AS
        SELECT
            a.*,
            m.position_grch37,
            m.variant_key_grch37,
            m.harmonisation_status,
            m.gwas_rsid,
            m.gwas_beta,
            m.gwas_se,
            m.gwas_p_value,
            m.in_primary_ld_panel
        FROM read_parquet({literal(source)}) a
        LEFT JOIN mapping m
        USING (variant)
    """)

    raw_n, missing_n = con.execute("""
        SELECT
            count(*),
            count(*) FILTER (
                WHERE harmonisation_status IS NULL
            )
        FROM joined
    """).fetchone()

    assert raw_n == dataset["consolidated_associations"]
    assert missing_n == 0

    counts = dict(con.execute("""
        SELECT harmonisation_status, count(*)
        FROM joined
        GROUP BY harmonisation_status
    """).fetchall())

    assert sum(counts.values()) == raw_n

    matched_n, matched_variants, matched_genes, ld_n = (
        con.execute("""
            SELECT
                count(*),
                count(DISTINCT variant),
                count(DISTINCT gene_id),
                count(*) FILTER (
                    WHERE in_primary_ld_panel = 'True'
                )
            FROM joined
            WHERE harmonisation_status = 'primary_exact_match'
        """).fetchone()
    )

    harmonised_path = out / f"{name}.harmonised.parquet"

    con.execute(f"""
        COPY (
            SELECT *
            FROM joined
            WHERE harmonisation_status = 'primary_exact_match'
            ORDER BY molecular_trait_id, variant
        )
        TO {literal(harmonised_path)}
        (FORMAT PARQUET, COMPRESSION ZSTD)
    """)

    # Record complete matching denominators
    # for every gene and molecular trait.

    cursor = con.execute("""
        SELECT
            gene_id,
            molecular_trait_id,
            count(*) AS original_associations,

            count(*) FILTER (
                WHERE harmonisation_status = 'primary_exact_match'
            ) AS matched_associations,

            count(*) FILTER (
                WHERE harmonisation_status = 'primary_exact_match'
                  AND in_primary_ld_panel = 'True'
            ) AS associations_in_ld_panel,

            count(*) FILTER (
                WHERE harmonisation_status = 'primary_exact_match'
                  AND variant = 'chr1_113834946_A_G'
            ) AS lead_variant_present

        FROM joined
        GROUP BY gene_id, molecular_trait_id
        ORDER BY gene_id, molecular_trait_id
    """)

    fields = [column[0] for column in cursor.description]

    for values in cursor.fetchall():

        row = {
            "dataset_id": name,
            "cell_type": dataset["cell_type"],
            **dict(zip(fields, values))
        }

        row["matched_fraction"] = (
            row["matched_associations"] /
            row["original_associations"]
        )

        gene_coverage.append(row)

    lead_n = con.execute("""
        SELECT count(*)
        FROM joined
        WHERE variant = 'chr1_113834946_A_G'
          AND harmonisation_status = 'primary_exact_match'
    """).fetchone()[0]

    expected_lead = {
        "QTD000021": 17,
        "QTD000026": 15,
        "QTD000031": 20
    }

    assert lead_n == expected_lead[name]

    summary = {
        "dataset_id": name,
        "cell_type": dataset["cell_type"],
        "consolidated_associations": raw_n,
        "matched_associations": matched_n,
        "matched_variants": matched_variants,
        "matched_genes": matched_genes,
        "matched_fraction": matched_n / raw_n,
        "matched_associations_in_ld_panel": ld_n,
        "lead_associations": lead_n,
        "status_counts": counts,
        "sha256": digest(harmonised_path)
    }

    summaries.append(summary)

    print(json.dumps(summary, indent=2))

con.close()

write_tsv(
    out / "gene_level_overlap.tsv",
    gene_coverage
)

write_tsv(
    out / "harmonisation_summary.tsv",
    [
        {k: v for k, v in row.items() if k != "status_counts"}
        for row in summaries
    ]
)

assert sum(
    row["consolidated_associations"]
    for row in summaries
) == 153620

assert sum(
    row["lead_associations"]
    for row in summaries
) == 52

final = {
    "status": "reciprocal_gwas_eqtl_harmonisation_completed",
    "created_at_utc": datetime.now(timezone.utc).isoformat(),
    "gwas_build": "GRCh37",
    "eqtl_build": "GRCh38",
    "primary_effect_allele": "ALT",
    "gwas_query_region": region,
    "distinct_eqtl_variants_across_datasets": len(variants),
    "mapping_status_counts": dict(mapping_counts),
    "harmonisation_status_counts": dict(final_counts),
    "lead_variant": lead,
    "datasets": summaries,
    "allele_flips_applied": 0,
    "original_associations": 153620,
    "gene_cell_contexts": len(gene_coverage),
    "full_cis_window_coverage_verified": False,
    "real_data_colocalisation": "not_performed",
    "gwas_governance": "IGA-DATA-001_open",
    "limitations": [
        "Conservative forward-strand reciprocal mapping.",
        "Palindromic and non-SNP variants deferred.",
        "Exact canonical variant identity required.",
        "GWAS reported GRCh38 coordinates must agree.",
        "Gene-level overlap uses provisional regional extracts.",
        "No significance threshold applied during matching.",
        "No shared causal association inferred."
    ],
    "output_sha256": {
        path.name: digest(path)
        for path in sorted(out.iterdir())
        if path.is_file() and path.suffix != ".log"
    }
}

(out / "harmonisation_report.json").write_text(
    json.dumps(final, indent=2) + "\n"
)

print("\n===== FINAL HARMONISATION REPORT =====")
print(json.dumps(final, indent=2))

print("PASS: Reciprocal coordinate conversion.")
print("PASS: Exact allele-aligned matching.")
print("PASS: All 52 lead-variant associations retained.")
