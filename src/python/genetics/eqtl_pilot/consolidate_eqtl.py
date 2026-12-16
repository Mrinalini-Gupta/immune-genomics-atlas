import csv
import hashlib
import json
import os

from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import duckdb

raw = Path(os.environ["IGA_RAW"])
out = Path(os.environ["IGA_OUT"])
ref = Path(os.environ["IGA_REF"])

def digest(path):

    with path.open("rb") as handle:
        return hashlib.file_digest(
            handle, "sha256"
        ).hexdigest()

def literal(value):

    return "'" + str(value).replace("'", "''") + "'"

def write_tsv(path, rows, fields):

    with path.open("w", newline="") as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=fields,
            delimiter="\t",
            lineterminator="\n"
        )

        writer.writeheader()
        writer.writerows(rows)

acquisition = json.loads(
    (raw / "acquisition_report.json").read_text()
)

region_start = 113334946
region_end = 114334946

lines = (
    out / "ptpn22_region.fa"
).read_text().splitlines()

assert lines[0] == (
    ">chr1:113334946-114334946"
)

sequence = "".join(lines[1:]).upper()

assert len(sequence) == (
    region_end - region_start + 1
)

assert set(sequence).issubset(
    set("ACGTN")
)

con = duckdb.connect()

con.execute("SET threads = 2")

con.execute("SET memory_limit = '1GB'")

expected = {
    "QTD000021": 50362,
    "QTD000026": 45159,
    "QTD000031": 58099
}

summaries = []

for dataset in acquisition["datasets"]:

    identifier = dataset["dataset_id"]

    source_path = (
        raw / f"{identifier}.regional.parquet"
    )

    assert digest(source_path) == dataset["sha256"]

    source = (
        f"read_parquet({literal(source_path)})"
    )

    print(
        f"\n===== CONSOLIDATE {identifier} =====",
        flush=True
    )

    con.execute("DROP VIEW IF EXISTS regional")

    con.execute(f"""
        CREATE VIEW regional AS
        SELECT * FROM {source}
    """)

    association_path = (
        out / f"{identifier}.associations.parquet"
    )

    annotation_path = (
        out / f"{identifier}.rsid_annotations.parquet"
    )

    # All scientific fields are retained.
    # Only rsID is moved into a separate table.

    con.execute(f"""
        COPY (
            SELECT DISTINCT * EXCLUDE (rsid)
            FROM regional
            ORDER BY variant, molecular_trait_id
        )
        TO {literal(association_path)}
        (FORMAT PARQUET, COMPRESSION ZSTD)
    """)

    con.execute(f"""
        COPY (
            SELECT DISTINCT
                variant,
                molecular_trait_id,
                rsid
            FROM regional
            ORDER BY variant, molecular_trait_id, rsid
        )
        TO {literal(annotation_path)}
        (FORMAT PARQUET, COMPRESSION ZSTD)
    """)

    associations = (
        f"read_parquet({literal(association_path)})"
    )

    annotations = (
        f"read_parquet({literal(annotation_path)})"
    )

    raw_n = con.execute("""
        SELECT count(*) FROM regional
    """).fetchone()[0]

    unique_n = con.execute(f"""
        SELECT count(*) FROM {associations}
    """).fetchone()[0]

    annotation_n = con.execute(f"""
        SELECT count(*) FROM {annotations}
    """).fetchone()[0]

    duplicate_keys = con.execute(f"""
        SELECT count(*)
        FROM (
            SELECT variant, molecular_trait_id
            FROM {associations}
            GROUP BY variant, molecular_trait_id
            HAVING count(*) > 1
        )
    """).fetchone()[0]

    assert unique_n == expected[identifier]
    assert duplicate_keys == 0
    assert annotation_n == raw_n

    # Reconstruct the complete original data.
    # Compare every column in both directions,
    # retaining multiplicity through EXCEPT ALL.

    reconstructed = f"""
        SELECT a.*, r.rsid
        FROM {associations} a
        INNER JOIN {annotations} r
        USING (variant, molecular_trait_id)
    """

    original = """
        SELECT * EXCLUDE (rsid), rsid
        FROM regional
    """

    missing = con.execute(f"""
        SELECT count(*)
        FROM (
            ({original})
            EXCEPT ALL
            ({reconstructed})
        )
    """).fetchone()[0]

    extra = con.execute(f"""
        SELECT count(*)
        FROM (
            ({reconstructed})
            EXCEPT ALL
            ({original})
        )
    """).fetchone()[0]

    assert missing == 0
    assert extra == 0

    print(
        "PASS: Exact reconstruction of all",
        raw_n, "original rows."
    )

    # Validate variant identity and reference bases.
    # Analyse all distinct variants without changing
    # any association estimates.

    variants = con.execute(f"""
        SELECT
            variant,
            chromosome,
            position,
            ref,
            alt,
            count(*) AS association_rows
        FROM {associations}
        GROUP BY
            variant, chromosome, position, ref, alt
        ORDER BY position, ref, alt
    """).fetchall()

    audit = []

    variant_counts = Counter()
    association_counts = Counter()

    for key, chrom, pos, ra, aa, n in variants:

        assert str(chrom) == "1"
        assert region_start <= pos <= region_end

        snp = (
            ra in {"A", "C", "G", "T"}
            and aa in {"A", "C", "G", "T"}
            and ra != aa
        )

        observed_ref = sequence[
            pos - region_start
        ]

        palindromic = (
            snp
            and {ra, aa} in (
                {"A", "T"},
                {"C", "G"}
            )
        )

        if not snp:

            status = "non_snp_deferred"

        elif observed_ref == ra:

            if palindromic:

                status = (
                    "reference_match_palindromic"
                )

            else:

                status = (
                    "reference_match_nonpalindromic"
                )

        else:

            status = "reference_mismatch"

        variant_counts[status] += 1
        association_counts[status] += n

        audit.append({
            "variant": key,
            "chromosome": chrom,
            "position_grch38": pos,
            "reference_allele": ra,
            "alternate_allele": aa,
            "fasta_base": observed_ref,
            "palindromic": palindromic,
            "association_rows": n,
            "status": status
        })

    assert sum(
        association_counts.values()
    ) == unique_n

    audit_path = (
        out / f"{identifier}.reference_audit.tsv"
    )

    write_tsv(
        audit_path,
        audit,
        list(audit[0])
    )

    lead = [
        row for row in audit
        if row["position_grch38"] == 113834946
    ]

    print("Variants at reported PTPN22 lead position:")
    print(json.dumps(lead, indent=2))

    summary = {
        "dataset_id": identifier,
        "cell_type": dataset["cell_type"],
        "original_rows": raw_n,
        "consolidated_associations": unique_n,
        "preserved_annotation_rows": annotation_n,
        "additional_rows_consolidated": raw_n - unique_n,
        "reconstruction_missing_rows": missing,
        "reconstruction_extra_rows": extra,
        "distinct_variants": len(variants),
        "reference_matched_nonpalindromic_snps":
            variant_counts[
                "reference_match_nonpalindromic"
            ],
        "reference_matched_palindromic_snps":
            variant_counts[
                "reference_match_palindromic"
            ],
        "reference_mismatched_snps":
            variant_counts[
                "reference_mismatch"
            ],
        "deferred_non_snp_variants":
            variant_counts[
                "non_snp_deferred"
            ],
        "reference_matched_nonpalindromic_associations":
            association_counts[
                "reference_match_nonpalindromic"
            ],
        "reference_matched_palindromic_associations":
            association_counts[
                "reference_match_palindromic"
            ],
        "reference_mismatched_associations":
            association_counts[
                "reference_mismatch"
            ],
        "deferred_non_snp_associations":
            association_counts[
                "non_snp_deferred"
            ]
    }

    summaries.append(summary)

    print(json.dumps(summary, indent=2))

    assert digest(source_path) == dataset["sha256"]

    print("PASS: Original input preserved.")

con.close()

write_tsv(
    out / "reference_qc_summary.tsv",
    summaries,
    list(summaries[0])
)

assert sum(
    item["consolidated_associations"]
    for item in summaries
) == 153620

assert sum(
    item["preserved_annotation_rows"]
    for item in summaries
) == 167943

reference_files = [
    "md5sum.txt",
    "chr1.fa.gz",
    "chr1.fa",
    "chr1.fa.fai",
    "hg19ToHg38.over.chain.gz",
    "hg38ToHg19.over.chain.gz"
]

report = {
    "status": "eqtl_consolidation_and_reference_audit_completed",
    "created_at_utc": datetime.now(
        timezone.utc
    ).isoformat(),
    "resource": "eQTL Catalogue Release 8",
    "study": "BLUEPRINT",
    "genome_build": "GRCh38",
    "reference_provider": "UCSC Genome Browser",
    "reference_chromosome": "chr1",
    "reference_chromosome_length": 248956422,
    "reference_publisher_md5_verified": True,
    "coordinate_chain_publisher_checksums_verified": False,
    "original_association_rows": 167943,
    "consolidated_associations": 153620,
    "preserved_annotation_rows": 167943,
    "additional_rows_consolidated": 14323,
    "exact_reconstruction_passed": True,
    "alleles_flipped": 0,
    "scientific_estimates_modified": 0,
    "datasets": summaries,
    "reference_sha256": {
        name: digest(ref / name)
        for name in reference_files
    },
    "output_sha256": {
        path.name: digest(path)
        for path in sorted(out.iterdir())
        if path.is_file()
        and path.suffix != ".log"
    },
    "limitations": [
        "SNP reference-allele audit only.",
        "Non-SNP variants deferred.",
        "Palindromic SNPs flagged, not removed.",
        "Conversion chains acquired but not yet applied.",
        "Coordinate conversion not yet validated.",
        "Complete gene-specific cis coverage not established.",
        "Real-data colocalisation not performed."
    ]
}

(out / "reference_qc_report.json").write_text(
    json.dumps(report, indent=2) + "\n"
)

print("\n===== COMBINED REFERENCE AUDIT =====")

print(json.dumps(summaries, indent=2))

print("PASS: Association consolidation completed.")
print("PASS: All annotations preserved.")
print("PASS: Exact reconstruction verified.")
print("PASS: SNP reference-allele audit completed.")
