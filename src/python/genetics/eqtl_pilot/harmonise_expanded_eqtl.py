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

root = Path(os.environ["IGA_ROOT"])
out = Path(os.environ["IGA_OUT"])

coverage = root / "scratch/eqtl-cis-coverage.9EkArr"
previous = root / "scratch/eqtl-harmonisation.bOU4R8"
refqc = root / "scratch/eqtl-reference-qc.jU5VJo"

ref = root / "data/raw/reference/hg38/chr1.mP9cuS"
hg19 = root / "data/raw/reference/hg19/hg19.fa"

gwas = (
    root / "scratch/gwas-standardised.yCdcLT"
    / "standardised_snps.tsv.gz"
)

ld = (
    root / "scratch/gwas-ld-ptpn22.Vth78C"
    / "ptpn22_region_matched.tsv"
)

pvar = (
    root / "scratch/ld-reference-chr1-filtered.IMqLPK"
    / "chr1_eur_maf01.pvar"
)

def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

def read_json(path):
    return json.loads(path.read_text())

def read_tsv(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))

def write_tsv(path, rows):
    assert rows, path
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(
            f, fieldnames=list(rows[0]),
            delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)

def sql(value):
    return "'" + str(value).replace("'", "''") + "'"

def parquet(path):
    return f"read_parquet({sql(path)})"

cov = read_json(coverage / "coverage_report.json")
old = read_json(previous / "harmonisation_report.json")
rq = read_json(refqc / "reference_qc_report.json")

assert cov["all_provider_variant_counts_agree"]
assert cov["expanded_unique_associations"] == 482082
assert cov["gene_cell_contexts"] == 74

for directory, report in [
    (coverage, cov),
    (previous, old),
    (refqc, rq)
]:
    for name, expected in report["output_sha256"].items():
        assert digest(directory / name) == expected, name

for name, expected in rq["reference_sha256"].items():
    assert digest(ref / name) == expected, name

assert digest(gwas) == (
    "c366ffd1b4466195ab3f0ae9dcb9081ee626ac90ae7e2184c3680f78084dff5c"
)

assert digest(Path(str(gwas) + ".tbi")) == (
    "0d57e7f1b0d29cba3c3ceb233a6575b0dfbfde8f2afa567a06ef9b4a200be5bd"
)

assert digest(hg19) == (
    "92b96d16b307d824f3b6b9dc63feb237a75226f82ca2166d51ecec039bee4449"
)

print("PASS: Existing scientific inputs verified.", flush=True)

datasets = cov["datasets"]

con = duckdb.connect()
con.execute("SET threads = 2")
con.execute("SET memory_limit = '1GB'")
con.execute(
    "SET temp_directory = " + sql(out / "duckdb-temp")
)

print("\n===== EXPANDED STATISTICAL QC =====")

variants = {}
qc_results = {}

for ds in datasets:

    name = ds["dataset_id"]

    source = parquet(
        coverage / f"{name}.expanded_associations.parquet"
    )

    cursor = con.execute(f"""
        SELECT
            count(*) AS association_rows,
            count(*) FILTER (
                WHERE beta IS NULL OR NOT isfinite(beta)
            ) AS invalid_beta,
            count(*) FILTER (
                WHERE se IS NULL OR NOT isfinite(se) OR se <= 0
            ) AS invalid_se,
            count(*) FILTER (
                WHERE pvalue IS NULL OR NOT isfinite(pvalue)
                   OR pvalue < 0 OR pvalue > 1
            ) AS invalid_p,
            count(*) FILTER (
                WHERE pvalue = 0
            ) AS reported_zero_p,
            count(*) FILTER (
                WHERE maf IS NULL OR NOT isfinite(maf)
                   OR maf < 0 OR maf > 0.5
            ) AS invalid_maf,
            count(*) FILTER (
                WHERE ac IS NULL OR an IS NULL
                   OR an <= 0 OR ac < 0 OR ac > an
            ) AS invalid_counts,
            count(*) FILTER (
                WHERE variant IS NULL OR ref IS NULL
                   OR alt IS NULL OR position IS NULL
                   OR chromosome IS NULL OR chromosome <> '1'
                   OR position < {cov["expanded_start"]}
                   OR position > {cov["expanded_end"]}
                   OR gene_id IS NULL OR molecular_trait_id IS NULL
                   OR variant <> concat(
                       'chr', chromosome, '_', position,
                       '_', ref, '_', alt
                   )
            ) AS invalid_identity
        FROM {source}
    """)

    qc = dict(zip(
        [c[0] for c in cursor.description],
        cursor.fetchone()
    ))

    assert qc["association_rows"] == ds[
        "expanded_unique_associations"
    ]

    duplicates = con.execute(f"""
        SELECT count(*) FROM (
            SELECT variant, molecular_trait_id
            FROM {source}
            GROUP BY variant, molecular_trait_id
            HAVING count(*) > 1
        )
    """).fetchone()[0]

    qc["duplicate_keys"] = duplicates
    qc_results[name] = qc

    print(name, json.dumps(qc), flush=True)

    assert duplicates == 0
    assert all(
        v == 0 for k, v in qc.items()
        if k.startswith("invalid_")
    ), (name, qc)

    rows = con.execute(f"""
        SELECT DISTINCT variant, chromosome, position, ref, alt
        FROM {source}
    """).fetchall()

    for key, chrom, pos, ra, aa in rows:

        identity = (str(chrom), int(pos), ra, aa)

        if key in variants:
            assert variants[key] == identity

        variants[key] = identity

print("Distinct expanded variants:", len(variants))

print("\n===== RECIPROCAL COORDINATE CONVERSION =====")

class IndexedFasta:

    def __init__(self, path):

        self.handle = path.open("rb")
        self.index = {}

        for line in Path(str(path) + ".fai").read_text().splitlines():

            name, length, offset, bases, width, *_ = line.split("\t")

            self.index[name] = tuple(
                map(int, (length, offset, bases, width))
            )

    def base(self, chrom, pos):

        length, offset, bases, width = self.index[chrom]

        assert 1 <= pos <= length

        i = pos - 1

        self.handle.seek(
            offset + (i // bases) * width + i % bases
        )

        return self.handle.read(1).decode().upper()

    def close(self):
        self.handle.close()

f37 = IndexedFasta(hg19)
f38 = IndexedFasta(ref / "chr1.fa")

assert f37.index["chr1"][0] == 249250621
assert f38.index["chr1"][0] == 248956422

to37 = LiftOver(str(ref / "hg38ToHg19.over.chain.gz"))
to38 = LiftOver(str(ref / "hg19ToHg38.over.chain.gz"))

def convert(converter, pos):

    hits = converter.convert_coordinate("chr1", pos - 1) or []

    if len(hits) != 1:
        return None

    chrom, location, strand, score = hits[0]

    return chrom, location + 1, strand

assert convert(to37, 113834946) == ("chr1", 114377568, "+")
assert convert(to38, 114377568) == ("chr1", 113834946, "+")

mapping = {}

for key, (chrom, pos, ra, aa) in sorted(variants.items()):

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
        "in_primary_ld_panel": False,
        "in_filtered_chr1_reference": False
    }

    mapping[key] = row

    if ra not in "ACGT" or aa not in "ACGT" or \
       len(ra) != 1 or len(aa) != 1 or ra == aa:

        status = "non_snp_deferred"

    elif f38.base("chr1", pos) != ra:

        status = "grch38_reference_mismatch"

    else:

        hit = convert(to37, pos)

        if hit is None:

            status = "unmapped_or_multiple"

        elif hit[0] != "chr1" or hit[2] != "+":

            status = "other_chromosome_or_strand"

        else:

            p37 = hit[1]
            row["position_grch37"] = p37

            if convert(to38, p37) != ("chr1", pos, "+"):

                status = "reciprocal_mapping_failed"

            elif f37.base("chr1", p37) != ra:

                status = "grch37_reference_mismatch"

            else:

                row["variant_key_grch37"] = f"1:{p37}:{ra}:{aa}"

                if {ra, aa} in ({"A", "T"}, {"C", "G"}):
                    status = "palindromic_deferred"
                else:
                    status = "reciprocal_reference_match"

    row["mapping_status"] = status
    row["harmonisation_status"] = status

f37.close()
f38.close()

candidates = [
    row for row in mapping.values()
    if row["mapping_status"] == "reciprocal_reference_match"
]

assert candidates

keys = {r["variant_key_grch37"] for r in candidates}

assert len(keys) == len(candidates)

region = (
    f"1:{min(r['position_grch37'] for r in candidates)}"
    f"-{max(r['position_grch37'] for r in candidates)}"
)

print("GRCh37 GWAS query:", region, flush=True)

print("\n===== EXTRACT MATCHING GWAS REGION =====")

gwas_extract = out / "expanded_gwas_extract.tsv"

with gwas_extract.open("w") as f:

    subprocess.run(
        [
            os.environ.get("CONDA_EXE", "conda"),
            "run", "--no-capture-output",
            "-n", "iga-genetics",
            "tabix", "-h", str(gwas), region
        ],
        stdout=f,
        check=True
    )

gwas_rows = {}
positions = set()

for row in read_tsv(gwas_extract):

    key = row["variant_key"]

    assert key not in gwas_rows
    assert row["effect_allele"] == row["alternate_allele"]
    assert row["other_allele"] == row["reference_allele"]

    gwas_rows[key] = row
    positions.add(int(row["position_grch37"]))

assert gwas_rows

print("GWAS variants extracted:", len(gwas_rows))

print("\n===== AUDIT LD REFERENCE AVAILABILITY =====")

regional_ld = {
    r["variant_key"] for r in read_tsv(ld)
}

assert len(regional_ld) == 2197

# Check availability in the existing filtered chromosome 1
# reference. This is not an expanded LD matrix calculation.

wanted = keys | regional_ld
reference_keys = set()
n_reference = 0

with pvar.open() as f:

    for line in f:

        if line.startswith("##"):
            continue

        fields = line.rstrip("\n").split("\t")

        if line.startswith("#CHROM"):

            header = {
                name: i for i, name in enumerate(fields)
            }

            assert {"#CHROM", "POS", "ID", "REF", "ALT"}.issubset(header)

            continue

        n_reference += 1

        key = fields[header["ID"]]

        if key in wanted:

            expected = ":".join([
                fields[header["#CHROM"]],
                fields[header["POS"]],
                fields[header["REF"]],
                fields[header["ALT"]]
            ])

            assert key == expected

            reference_keys.add(key)

assert n_reference == 661226, n_reference
assert regional_ld.issubset(reference_keys)

print("Filtered chromosome 1 reference variants:", n_reference)

for row in candidates:

    key = row["variant_key_grch37"]
    match = gwas_rows.get(key)

    row["in_filtered_chr1_reference"] = key in reference_keys

    if match is None:

        row["harmonisation_status"] = (
            "gwas_position_present_alleles_differ"
            if row["position_grch37"] in positions
            else "gwas_variant_absent"
        )

        continue

    row.update({
        "gwas_rsid": match["rsid"],
        "gwas_beta": match["beta"],
        "gwas_se": match["standard_error"],
        "gwas_p_value": match["p_value"],
        "gwas_reported_grch38": match["position_grch38_reported"]
    })

    reported = match["position_grch38_reported"]

    if reported in {"", ".", "NA"}:

        row["harmonisation_status"] = "gwas_reported_grch38_missing"

    elif int(reported) != row["position_grch38"]:

        row["harmonisation_status"] = "gwas_reported_grch38_disagreement"

    else:

        row["harmonisation_status"] = "primary_exact_match"
        row["in_primary_ld_panel"] = key in regional_ld

assert mapping["chr1_113834946_A_G"]["gwas_rsid"] == "rs2476601"
assert mapping["chr1_113834946_A_G"]["harmonisation_status"] == (
    "primary_exact_match"
)

print("\n===== REGRESSION TEST: ORIGINAL REGIONAL MAPPING =====")

old_mapping = read_tsv(previous / "variant_harmonisation.tsv")

assert len(old_mapping) == 3113

for old_row in old_mapping:

    new_row = mapping[old_row["variant"]]

    for field in old_row:

        assert str(new_row[field]) == old_row[field], (
            old_row["variant"], field,
            new_row[field], old_row[field]
        )

print("PASS: All 3,113 original variant mappings reproduced.")

mapping_path = out / "expanded_variant_harmonisation.tsv"

write_tsv(mapping_path, list(mapping.values()))

con.execute(f"""
    CREATE TABLE mapping AS
    SELECT * FROM read_csv(
        {sql(mapping_path)},
        delim = '\\t',
        header = true,
        all_varchar = true
    )
""")

print("\n===== BUILD EXPANDED HARMONISED ASSOCIATIONS =====")

summaries = []
gene_coverage = []

for ds in datasets:

    name = ds["dataset_id"]

    source = parquet(
        coverage / f"{name}.expanded_associations.parquet"
    )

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
            m.in_primary_ld_panel,
            m.in_filtered_chr1_reference
        FROM {source} a
        LEFT JOIN mapping m USING (variant)
    """)

    total, missing = con.execute("""
        SELECT count(*), count(*) FILTER (
            WHERE harmonisation_status IS NULL
        )
        FROM joined
    """).fetchone()

    assert missing == 0
    assert total == ds["expanded_unique_associations"]

    matched = out / f"{name}.expanded_harmonised.parquet"

    con.execute(f"""
        COPY (
            SELECT * FROM joined
            WHERE harmonisation_status = 'primary_exact_match'
            ORDER BY molecular_trait_id, position, variant
        )
        TO {sql(matched)}
        (FORMAT PARQUET, COMPRESSION ZSTD)
    """)

    # Reproduce the original harmonised data.
    # Every column of the previous output must agree.

    old_source = parquet(
        previous / f"{name}.harmonised.parquet"
    )

    original_query = f"SELECT * FROM {old_source}"

    recovered_query = f"""
        SELECT * EXCLUDE (in_filtered_chr1_reference)
        FROM {parquet(matched)}
        WHERE position BETWEEN 113334946 AND 114334946
    """

    for left, right in [
        (original_query, recovered_query),
        (recovered_query, original_query)
    ]:

        differences = con.execute(f"""
            SELECT count(*) FROM (
                ({left}) EXCEPT ALL ({right})
            )
        """).fetchone()[0]

        assert differences == 0, (
            name, "Original harmonised records differ"
        )

    print("PASS: Original matched associations reproduced:", name)

    cursor = con.execute("""
        SELECT
            gene_id,
            molecular_trait_id,
            count(*) AS full_eqtl_variants,

            count(*) FILTER (
                WHERE ref IN ('A','C','G','T')
                  AND alt IN ('A','C','G','T')
                  AND ref <> alt
                  AND concat(ref, alt) NOT IN ('AT','TA','CG','GC')
            ) AS nonpalindromic_snps,

            count(*) FILTER (
                WHERE harmonisation_status = 'primary_exact_match'
            ) AS shared_variants,

            count(*) FILTER (
                WHERE harmonisation_status = 'primary_exact_match'
                  AND in_filtered_chr1_reference = 'True'
            ) AS shared_in_chr1_reference,

            count(*) FILTER (
                WHERE harmonisation_status = 'primary_exact_match'
                  AND in_primary_ld_panel = 'True'
            ) AS shared_in_existing_regional_ld

        FROM joined
        GROUP BY gene_id, molecular_trait_id
        ORDER BY molecular_trait_id
    """)

    fields = [c[0] for c in cursor.description]

    provider = {
        r["molecular_trait_id"]: int(r["provider_tested_variants"])
        for r in read_tsv(coverage / f"{name}.cis_coverage.tsv")
    }

    context_rows = []

    for values in cursor.fetchall():

        row = {
            "dataset_id": name,
            "cell_type": ds["cell_type"],
            **dict(zip(fields, values))
        }

        full = row["full_eqtl_variants"]
        eligible = row["nonpalindromic_snps"]
        shared = row["shared_variants"]
        reference = row["shared_in_chr1_reference"]
        existing = row["shared_in_existing_regional_ld"]

        assert full == provider[row["molecular_trait_id"]]
        assert 0 <= existing <= reference <= shared <= eligible <= full

        row["provider_variant_count"] = full
        row["shared_fraction_all_variants"] = shared / full

        row["shared_fraction_nonpalindromic_snps"] = (
            shared / eligible if eligible else None
        )

        row["reference_fraction_shared_variants"] = (
            reference / shared if shared else None
        )

        context_rows.append(row)
        gene_coverage.append(row)

    assert len(context_rows) == ds["gene_cell_contexts"]

    status_counts = dict(con.execute("""
        SELECT harmonisation_status, count(*)
        FROM joined
        GROUP BY harmonisation_status
    """).fetchall())

    assert sum(status_counts.values()) == total

    summary = {
        "dataset_id": name,
        "cell_type": ds["cell_type"],
        "gene_cell_contexts": len(context_rows),
        "expanded_associations": total,
        "matched_associations": sum(
            r["shared_variants"] for r in context_rows
        ),
        "matched_in_chr1_reference": sum(
            r["shared_in_chr1_reference"] for r in context_rows
        ),
        "matched_in_existing_regional_ld": sum(
            r["shared_in_existing_regional_ld"] for r in context_rows
        ),
        "status_counts": status_counts
    }

    summaries.append(summary)

    print(json.dumps(summary, indent=2), flush=True)

con.close()

assert len(gene_coverage) == 74

assert sum(
    r["full_eqtl_variants"] for r in gene_coverage
) == 482082

write_tsv(
    out / "expanded_gene_cell_coverage.tsv",
    gene_coverage
)

write_tsv(
    out / "expanded_dataset_summary.tsv",
    [
        {k: v for k, v in r.items() if k != "status_counts"}
        for r in summaries
    ]
)

report = {
    "status": "expanded_gwas_eqtl_harmonisation_completed",
    "created_at_utc": datetime.now(timezone.utc).isoformat(),
    "gene_cell_contexts": 74,
    "expanded_associations": 482082,
    "distinct_expanded_variants": len(variants),
    "distinct_exact_matches": sum(
        r["harmonisation_status"] == "primary_exact_match"
        for r in mapping.values()
    ),
    "mapping_status_counts": dict(Counter(
        r["mapping_status"] for r in mapping.values()
    )),
    "harmonisation_status_counts": dict(Counter(
        r["harmonisation_status"] for r in mapping.values()
    )),
    "matched_associations": sum(
        r["matched_associations"] for r in summaries
    ),
    "matched_in_chr1_reference": sum(
        r["matched_in_chr1_reference"] for r in summaries
    ),
    "matched_in_existing_regional_ld": sum(
        r["matched_in_existing_regional_ld"] for r in summaries
    ),
    "original_regional_regression_passed": True,
    "provider_variant_counts_agree": True,
    "allele_flips_applied": 0,
    "expanded_ld_matrix_calculated": False,
    "real_data_colocalisation": "not_performed",
    "gwas_governance": "IGA-DATA-001_open",
    "statistical_qc": qc_results,
    "datasets": summaries,
    "input_sha256": {
        "filtered_chr1_pvar": digest(pvar),
        "regional_ld_variants": digest(ld),
        "gwas": digest(gwas)
    },
    "limitations": [
        "Non-SNP and palindromic variants deferred.",
        "Conservative reciprocal forward-strand conversion.",
        "Exact REF and ALT matching required.",
        "LD reference membership is not an LD matrix.",
        "GWAS governance issue remains open.",
        "No real-data causal inference performed."
    ],
    "output_sha256": {
        p.name: digest(p)
        for p in sorted(out.iterdir())
        if p.is_file() and p.suffix != ".log"
    }
}

(out / "expanded_report.json").write_text(
    json.dumps(report, indent=2) + "\n"
)

print("\n===== FINAL EXPANDED REPORT =====")
print(json.dumps(report, indent=2))

print("PASS: Expanded technical harmonisation.")
print("PASS: All 74 gene-cell contexts accounted for.")
print("PASS: Original regional results reproduced.")
