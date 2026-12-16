import csv
import hashlib
import json
import os

from datetime import datetime, timezone
from pathlib import Path

import duckdb

out = Path(os.environ["IGA_OUT"])
work = Path(os.environ["IGA_WORK"])

# Publisher-reported GRCh38 coordinate of rs2476601.
# This defines a provisional acquisition window.
# It is not a validated conversion of the GRCh37 region.

chromosome = "1"
centre = 113834946
window = 500_000

start = centre - window
end = centre + window

with (out / "selected_datasets.tsv").open() as handle:

    datasets = list(
        csv.DictReader(handle, delimiter="\t")
    )

def digest(path):

    with path.open("rb") as handle:
        return hashlib.file_digest(
            handle, "sha256"
        ).hexdigest()

def literal(value):

    return "'" + str(value).replace("'", "''") + "'"

con = duckdb.connect()

con.execute("SET threads = 2")
con.execute("SET memory_limit = '1GB'")
con.execute(
    "SET temp_directory = " +
    literal(work / "duckdb-temp")
)

con.execute("INSTALL httpfs")
con.execute("LOAD httpfs")

required_columns = {
    "chromosome",
    "position",
    "variant",
    "ref",
    "alt",
    "rsid",
    "molecular_trait_id",
    "gene_id",
    "beta",
    "se",
    "pvalue",
    "maf",
    "ac",
    "an"
}

results = []

for dataset in datasets:

    identifier = dataset["dataset_id"]

    url = dataset["summary_statistics_url"]

    source = f"read_parquet({literal(url)})"

    path = out / f"{identifier}.regional.parquet"

    print("\n===== ACQUIRE", identifier, "=====", flush=True)

    print("Cell type:", dataset["tissue_label"], flush=True)
    print("Source:", url, flush=True)
    print("GRCh38 region:", chromosome, start, end, flush=True)

    schema = con.execute(
        f"DESCRIBE SELECT * FROM {source}"
    ).fetchall()

    columns = {row[0] for row in schema}

    if not required_columns.issubset(columns):

        raise RuntimeError(
            f"Unexpected schema in {identifier}: "
            f"{required_columns - columns}"
        )

    (out / f"{identifier}.schema.json").write_text(
        json.dumps(schema, indent=2) + "\n"
    )

    # Predicate pushdown allows DuckDB to retrieve
    # relevant Parquet row groups using HTTP ranges.
    # No association-significance filtering is applied.

    query = f"""
        SELECT *
        FROM {source}
        WHERE chromosome = {literal(chromosome)}
          AND position BETWEEN {start} AND {end}
    """

    con.execute(f"""
        COPY ({query})
        TO {literal(path)}
        (FORMAT PARQUET, COMPRESSION ZSTD)
    """)

    local = f"read_parquet({literal(path)})"

    stats_query = f"""
        SELECT
            count(*) AS association_rows,

            count(DISTINCT variant)
                AS distinct_variants,

            count(DISTINCT molecular_trait_id)
                AS molecular_traits,

            count(DISTINCT gene_id)
                AS distinct_genes,

            min(position) AS minimum_position,

            max(position) AS maximum_position,

            count(*) FILTER (
                WHERE chromosome IS NULL
                   OR chromosome <> '1'
                   OR position IS NULL
                   OR position < {start}
                   OR position > {end}
            ) AS outside_requested_region,

            count(*) FILTER (
                WHERE beta IS NULL
                   OR NOT isfinite(beta)
            ) AS invalid_beta,

            count(*) FILTER (
                WHERE se IS NULL
                   OR NOT isfinite(se)
                   OR se <= 0
            ) AS invalid_standard_error,

            count(*) FILTER (
                WHERE pvalue IS NULL
                   OR NOT isfinite(pvalue)
                   OR pvalue < 0
                   OR pvalue > 1
            ) AS invalid_p_value,

            count(*) FILTER (
                WHERE pvalue = 0
            ) AS reported_zero_p_values,

            count(*) FILTER (
                WHERE maf IS NULL
                   OR NOT isfinite(maf)
                   OR maf < 0
                   OR maf > 0.5
            ) AS invalid_maf,

            count(*) FILTER (
                WHERE ac IS NULL
                   OR an IS NULL
                   OR an <= 0
                   OR ac < 0
                   OR ac > an
            ) AS invalid_allele_counts,

            count(*) FILTER (
                WHERE variant IS NULL
                   OR ref IS NULL
                   OR alt IS NULL
                   OR variant <>
                       concat(
                           'chr', chromosome, '_',
                           position, '_', ref, '_', alt
                       )
            ) AS variant_identity_mismatches,

            count(*) FILTER (
                WHERE molecular_trait_id IS NULL
                   OR gene_id IS NULL
            ) AS missing_trait_identifiers,

            count(*) FILTER (
                WHERE length(ref) = 1
                  AND length(alt) = 1
                  AND ref IN ('A','C','G','T')
                  AND alt IN ('A','C','G','T')
                  AND ref <> alt
            ) AS snp_association_rows,

            count(*) FILTER (
                WHERE position = {centre}
            ) AS lead_position_rows

        FROM {local}
    """

    cursor = con.execute(stats_query)

    summary = dict(zip(
        [col[0] for col in cursor.description],
        cursor.fetchone()
    ))

    unique_pairs = con.execute(f"""
        SELECT count(*)
        FROM (
            SELECT DISTINCT
                variant,
                molecular_trait_id
            FROM {local}
        )
    """).fetchone()[0]

    summary["distinct_variant_trait_pairs"] = unique_pairs

    summary["additional_duplicate_pair_rows"] = (
        summary["association_rows"] - unique_pairs
    )

    assert summary["association_rows"] > 0
    assert summary["distinct_variants"] > 0
    assert summary["outside_requested_region"] == 0

    summary.update({
        "dataset_id": identifier,
        "cell_type": dataset["tissue_label"],
        "dataset_sample_size": int(dataset["sample_size"]),
        "genome_build": "GRCh38",
        "source_url": url,
        "file_bytes": path.stat().st_size,
        "sha256": digest(path)
    })

    # Preserve duplicates for explicit investigation.
    # A duplicated variant-trait key can occur because
    # the Catalogue lists multiple rsIDs separately.

    results.append(summary)

    (out / f"{identifier}.qc.json").write_text(
        json.dumps(summary, indent=2) + "\n"
    )

    print(json.dumps(summary, indent=2), flush=True)

    print("PASS: Regional acquisition:", identifier, flush=True)

con.close()

with (out / "acquisition_summary.tsv").open("w") as handle:

    writer = csv.DictWriter(
        handle,
        fieldnames=list(results[0]),
        delimiter="\t",
        lineterminator="\n"
    )

    writer.writeheader()
    writer.writerows(results)

report = {
    "status": "regional_eqtl_acquisition_completed",
    "acquired_at_utc": datetime.now(
        timezone.utc
    ).isoformat(),
    "resource": "EMBL-EBI eQTL Catalogue",
    "release": 8,
    "study_id": "QTS000002",
    "study": "BLUEPRINT",
    "quantification_method": "ge",
    "data_licence": "CC BY 4.0",
    "genome_build": "GRCh38",
    "effect_allele": "ALT",
    "chromosome": chromosome,
    "lead_variant": "rs2476601",
    "window_centre": centre,
    "window_start": start,
    "window_end": end,
    "window_definition": (
        "Provisional GRCh38 window around "
        "publisher-reported lead coordinate"
    ),
    "duckdb_version": duckdb.__version__,
    "datasets": results,
    "gwas_harmonisation": "not_started",
    "colocalisation": "not_started",
    "publisher_full_file_checksum": "not_verified",
    "scientific_qc_review": "pending",
    "limitations": [
        "Regional extracts only.",
        "Not complete cis windows for every gene.",
        "GRCh37-to-GRCh38 conversion not validated.",
        "Duplicate variant-trait pairs retained.",
        "No significance-based filtering applied.",
        "GWAS governance exceptions remain open."
    ],
    "metadata_sha256": {
        name: digest(out / name)
        for name in [
            "metadata.tsv",
            "selected_datasets.tsv",
            "licence.html",
            "release_notes.html",
            "column_documentation.md"
        ]
    }
}

(out / "acquisition_report.json").write_text(
    json.dumps(report, indent=2) + "\n"
)

print("\n===== ACQUISITION REPORT =====")
print(json.dumps(report, indent=2))
