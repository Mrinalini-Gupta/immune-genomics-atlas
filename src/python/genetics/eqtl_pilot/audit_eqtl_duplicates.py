import csv
import hashlib
import json
import os

from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import duckdb

out = Path(os.environ["IGA_OUT"])
qc = Path(os.environ["IGA_QC"])

acquisition = json.loads(
    (out / "acquisition_report.json").read_text()
)

def digest(path):

    sha = hashlib.sha256()

    with path.open("rb") as handle:

        for chunk in iter(
            lambda: handle.read(1024 * 1024),
            b""
        ):
            sha.update(chunk)

    return sha.hexdigest()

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

con = duckdb.connect()

con.execute("SET threads = 2")

con.execute("SET memory_limit = '1GB'")

con.execute(
    "SET temp_directory = " +
    literal(qc / "duckdb-temp")
)

summaries = []

categories = [
    "exact_duplicate",
    "rsid_annotation_only",
    "other_metadata_difference",
    "conflicting_core_statistics_or_identity"
]

for dataset in acquisition["datasets"]:

    identifier = dataset["dataset_id"]

    path = out / f"{identifier}.regional.parquet"

    assert digest(path) == dataset["sha256"]

    print(
        f"\n===== INVESTIGATE {identifier} =====",
        flush=True
    )

    source = f"read_parquet({literal(path)})"

    con.execute("DROP VIEW IF EXISTS regional")

    con.execute(f"""
        CREATE VIEW regional AS
        SELECT * FROM {source}
    """)

    schema = con.execute("""
        DESCRIBE SELECT * FROM regional
    """).fetchall()

    columns = {row[0] for row in schema}

    required = {
        "variant",
        "molecular_trait_id",
        "gene_id",
        "chromosome",
        "position",
        "ref",
        "alt",
        "rsid",
        "beta",
        "se",
        "pvalue",
        "maf",
        "ac",
        "an"
    }

    assert required.issubset(columns), (
        required - columns
    )

    raw_groups = con.execute("""
        SELECT
            variant,
            molecular_trait_id,
            count(*) AS n
        FROM regional
        GROUP BY variant, molecular_trait_id
        HAVING count(*) > 1
        ORDER BY variant, molecular_trait_id
    """).fetchall()

    # Number of distinct complete records.

    full_counts = {
        (v, t): n
        for v, t, n in con.execute("""
            SELECT
                variant,
                molecular_trait_id,
                count(*)
            FROM (
                SELECT DISTINCT *
                FROM regional
            )
            GROUP BY variant, molecular_trait_id
        """).fetchall()
    }

    # Number of distinct records after excluding rsID.
    # This identifies differences confined to annotation.

    no_rsid_counts = {
        (v, t): n
        for v, t, n in con.execute("""
            SELECT
                variant,
                molecular_trait_id,
                count(*)
            FROM (
                SELECT DISTINCT * EXCLUDE (rsid)
                FROM regional
            )
            GROUP BY variant, molecular_trait_id
        """).fetchall()
    }

    # Compare the association statistics and
    # essential biological identifiers.

    core_counts = {
        (v, t): n
        for v, t, n in con.execute("""
            SELECT
                variant,
                molecular_trait_id,
                count(*)
            FROM (
                SELECT DISTINCT
                    variant,
                    molecular_trait_id,
                    gene_id,
                    chromosome,
                    position,
                    ref,
                    alt,
                    beta,
                    se,
                    pvalue,
                    maf,
                    ac,
                    an
                FROM regional
            )
            GROUP BY variant, molecular_trait_id
        """).fetchall()
    }

    details = []
    group_counts = Counter()
    extra_counts = Counter()

    for variant, trait, n in raw_groups:

        key = (variant, trait)

        full_n = full_counts[key]
        no_rsid_n = no_rsid_counts[key]
        core_n = core_counts[key]

        assert 1 <= core_n <= no_rsid_n <= full_n <= n

        if core_n > 1:

            category = (
                "conflicting_core_statistics_or_identity"
            )

        elif full_n == 1:

            category = "exact_duplicate"

        elif no_rsid_n == 1:

            category = "rsid_annotation_only"

        else:

            category = "other_metadata_difference"

        group_counts[category] += 1
        extra_counts[category] += n - 1

        details.append({
            "variant": variant,
            "molecular_trait_id": trait,
            "raw_rows": n,
            "distinct_full_rows": full_n,
            "distinct_rows_excluding_rsid": no_rsid_n,
            "distinct_core_records": core_n,
            "additional_rows": n - 1,
            "classification": category
        })

    raw_n = con.execute("""
        SELECT count(*) FROM regional
    """).fetchone()[0]

    unique_n = len(full_counts)

    assert raw_n == dataset["association_rows"]

    assert unique_n == dataset[
        "distinct_variant_trait_pairs"
    ]

    assert sum(extra_counts.values()) == raw_n - unique_n

    assert sum(extra_counts.values()) == dataset[
        "additional_duplicate_pair_rows"
    ]

    summary = {
        "dataset_id": identifier,
        "cell_type": dataset["cell_type"],
        "association_rows": raw_n,
        "unique_variant_trait_pairs": unique_n,
        "duplicate_groups": len(raw_groups),
        "additional_duplicate_rows": raw_n - unique_n
    }

    for category in categories:

        summary[f"{category}_groups"] = (
            group_counts[category]
        )

        summary[f"{category}_additional_rows"] = (
            extra_counts[category]
        )

    summaries.append(summary)

    write_tsv(
        qc / f"{identifier}.duplicate_groups.tsv",
        details,
        [
            "variant",
            "molecular_trait_id",
            "raw_rows",
            "distinct_full_rows",
            "distinct_rows_excluding_rsid",
            "distinct_core_records",
            "additional_rows",
            "classification"
        ]
    )

    conflicts = [
        row for row in details
        if row["classification"] ==
            "conflicting_core_statistics_or_identity"
    ]

    write_tsv(
        qc / f"{identifier}.conflicting_groups.tsv",
        conflicts,
        [
            "variant",
            "molecular_trait_id",
            "raw_rows",
            "distinct_full_rows",
            "distinct_rows_excluding_rsid",
            "distinct_core_records",
            "additional_rows",
            "classification"
        ]
    )

    # Extract records at the reported lead position.
    # This is not yet genome-build harmonisation.

    lead_path = qc / f"{identifier}.lead_position.tsv"

    con.execute(f"""
        COPY (
            SELECT *
            FROM regional
            WHERE chromosome = '1'
              AND position = 113834946
            ORDER BY variant, molecular_trait_id
        )
        TO {literal(lead_path)}
        (FORMAT CSV, DELIMITER '\\t', HEADER)
    """)

    print(json.dumps(summary, indent=2))

    print("PASS: Duplicate groups classified.")

con.close()

write_tsv(
    qc / "duplicate_summary.tsv",
    summaries,
    list(summaries[0])
)

totals = {
    "association_rows": sum(
        item["association_rows"]
        for item in summaries
    ),
    "unique_variant_trait_pairs": sum(
        item["unique_variant_trait_pairs"]
        for item in summaries
    ),
    "duplicate_groups": sum(
        item["duplicate_groups"]
        for item in summaries
    ),
    "additional_duplicate_rows": sum(
        item["additional_duplicate_rows"]
        for item in summaries
    )
}

for category in categories:

    for suffix in ["groups", "additional_rows"]:

        field = f"{category}_{suffix}"

        totals[field] = sum(
            item[field]
            for item in summaries
        )

assert totals["association_rows"] == 167943

assert totals["unique_variant_trait_pairs"] == 153620

assert totals["additional_duplicate_rows"] == 14323

assert sum(
    totals[f"{c}_additional_rows"]
    for c in categories
) == 14323

# Verify that the original Parquet files were unchanged.

for dataset in acquisition["datasets"]:

    path = out / (
        dataset["dataset_id"] + ".regional.parquet"
    )

    assert digest(path) == dataset["sha256"]

hashes = {
    path.name: digest(path)
    for path in sorted(qc.iterdir())
    if path.is_file()
}

report = {
    "status": "eqtl_duplicate_investigation_completed",
    "created_at_utc": datetime.now(
        timezone.utc
    ).isoformat(),
    "resource": "eQTL Catalogue Release 8",
    "study_id": "QTS000002",
    "genome_build": "GRCh38",
    "duckdb_version": duckdb.__version__,
    "datasets": summaries,
    "totals": totals,
    "original_inputs_unchanged": True,
    "records_removed": 0,
    "alleles_flipped": 0,
    "gwas_harmonisation": "not_started",
    "colocalisation": "not_started",
    "scientific_review": "pending",
    "output_sha256": hashes,
    "limitations": [
        "Exact comparisons of stored numeric values.",
        "Duplicate groups are classified, not resolved.",
        "Annotation differences do not establish validity.",
        "Reference genome validation pending.",
        "Only provisional regional extracts available.",
        "Publisher full-file checksums not verified."
    ]
}

(qc / "duplicate_qc_report.json").write_text(
    json.dumps(report, indent=2) + "\n"
)

print("\n===== COMBINED DUPLICATE STATISTICS =====")

print(json.dumps(totals, indent=2))

print("PASS: All duplicate rows accounted for.")

print("PASS: Original regional datasets unchanged.")
