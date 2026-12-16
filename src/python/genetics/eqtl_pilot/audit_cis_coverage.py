import csv
import hashlib
import json
import os

from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import duckdb

raw = Path(os.environ["IGA_RAW"])
refqc = Path(os.environ["IGA_REFQC"])
harm = Path(os.environ["IGA_HARM"])
out = Path(os.environ["IGA_OUT"])

def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

def sql(value):
    return "'" + str(value).replace("'", "''") + "'"

def write_tsv(path, rows):
    assert rows
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=list(rows[0]),
            delimiter="\t",
            lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)

acquisition = json.loads(
    (raw / "acquisition_report.json").read_text()
)

reference = json.loads(
    (refqc / "reference_qc_report.json").read_text()
)

previous = json.loads(
    (harm / "harmonisation_report.json").read_text()
)

assert previous["status"] == (
    "reciprocal_gwas_eqtl_harmonisation_completed"
)

assert previous["gene_cell_contexts"] == 74

for directory, report in [
    (refqc, reference),
    (harm, previous)
]:
    for name, expected in report["output_sha256"].items():
        assert digest(directory / name) == expected, name

print("PASS: Previous scientific outputs verified.")

original_start = acquisition["window_start"]
original_end = acquisition["window_end"]

# Any two variants in a +/-1 Mb cis window
# are at most 2 Mb apart.
#
# Expand both sides of the original region.
# The provider's n_variants will independently
# assess whether all tested variants were recovered.

start = original_start - 2_000_000 - 1
end = original_end + 2_000_000 + 1

print("Expanded GRCh38 query:", start, end)

con = duckdb.connect()

con.execute("SET threads = 2")
con.execute("SET memory_limit = '1GB'")

con.execute(
    "SET temp_directory = " + sql(out / "duckdb-temp")
)

con.execute("LOAD httpfs")

coverage = []
summaries = []

for dataset in acquisition["datasets"]:

    name = dataset["dataset_id"]

    print(f"\n===== PROCESS {name} =====", flush=True)

    local = (
        f"read_parquet("
        f"{sql(refqc / (name + '.associations.parquet'))})"
    )

    matched = (
        f"read_parquet("
        f"{sql(harm / (name + '.harmonised.parquet'))})"
    )

    traits = [
        row[0]
        for row in con.execute(f"""
            SELECT DISTINCT molecular_trait_id
            FROM {local}
            ORDER BY molecular_trait_id
        """).fetchall()
    ]

    expected_traits = {
        "QTD000021": 26,
        "QTD000026": 21,
        "QTD000031": 27
    }

    assert len(traits) == expected_traits[name]

    trait_filter = ", ".join(map(sql, traits))

    url = dataset["source_url"]

    source = f"read_parquet({sql(url)})"

    expanded_path = out / f"{name}.expanded.parquet"

    # No significance filtering.
    # Preserve every association for the selected traits.

    con.execute(f"""
        COPY (
            SELECT *
            FROM {source}
            WHERE chromosome = '1'
              AND position BETWEEN {start} AND {end}
              AND molecular_trait_id IN ({trait_filter})
        )
        TO {sql(expanded_path)}
        (FORMAT PARQUET, COMPRESSION ZSTD)
    """)

    expanded = f"read_parquet({sql(expanded_path)})"

    clean_path = out / f"{name}.expanded_associations.parquet"

    con.execute(f"""
        COPY (
            SELECT DISTINCT * EXCLUDE (rsid)
            FROM {expanded}
            ORDER BY molecular_trait_id, position, variant
        )
        TO {sql(clean_path)}
        (FORMAT PARQUET, COMPRESSION ZSTD)
    """)

    clean = f"read_parquet({sql(clean_path)})"

    duplicate_groups = con.execute(f"""
        SELECT count(*)
        FROM (
            SELECT variant, molecular_trait_id
            FROM {clean}
            GROUP BY variant, molecular_trait_id
            HAVING count(*) > 1
        )
    """).fetchone()[0]

    assert duplicate_groups == 0, (
        name, "Conflicting expanded association records"
    )

    # Confirm that the expanded acquisition reproduces
    # every field of the original regional associations.

    original_query = f"SELECT * FROM {local}"

    recovered_query = f"""
        SELECT *
        FROM {clean}
        WHERE position BETWEEN
            {original_start} AND {original_end}
    """

    for left, right in [
        (original_query, recovered_query),
        (recovered_query, original_query)
    ]:

        differences = con.execute(f"""
            SELECT count(*)
            FROM (
                ({left})
                EXCEPT ALL
                ({right})
            )
        """).fetchone()[0]

        assert differences == 0, (
            name, "Original regional data not reproduced"
        )

    print("PASS: Original regional associations reproduced.")

    # Retrieve the provider's independent count of
    # tested cis variants for each molecular trait.

    assert url.endswith(".all.parquet")

    permutation_url = url.replace(
        ".all.parquet",
        ".permuted.parquet"
    )

    provider_counts = {}
    provider_error = None

    try:

        perm_source = (
            f"read_parquet({sql(permutation_url)})"
        )

        perm_path = out / f"{name}.permutation_metadata.parquet"

        con.execute(f"""
            COPY (
                SELECT *
                FROM {perm_source}
                WHERE molecular_trait_id IN ({trait_filter})
            )
            TO {sql(perm_path)}
            (FORMAT PARQUET, COMPRESSION ZSTD)
        """)

        for trait, n_variants, n_traits in con.execute(f"""
            SELECT DISTINCT
                molecular_trait_id,
                n_variants,
                n_traits
            FROM read_parquet({sql(perm_path)})
        """).fetchall():

            if trait in provider_counts:
                assert provider_counts[trait] == (
                    n_variants, n_traits
                )

            provider_counts[trait] = (
                n_variants, n_traits
            )

    except duckdb.Error as exc:

        provider_error = str(exc)

        print(
            "WARNING: Provider count verification unavailable:",
            provider_error
        )

    full_counts = con.execute(f"""
        SELECT
            molecular_trait_id,
            gene_id,
            count(*) AS n_variants,
            min(position),
            max(position),

            count(*) FILTER (
                WHERE ref IN ('A','C','G','T')
                  AND alt IN ('A','C','G','T')
                  AND ref <> alt
                  AND concat(ref, alt) NOT IN
                    ('AT','TA','CG','GC')
            ) AS nonpalindromic_snps

        FROM {clean}
        GROUP BY molecular_trait_id, gene_id
        ORDER BY molecular_trait_id
    """).fetchall()

    assert len(full_counts) == len(traits)

    regional_counts = dict(con.execute(f"""
        SELECT molecular_trait_id, count(*)
        FROM {local}
        GROUP BY molecular_trait_id
    """).fetchall())

    matched_counts = {
        trait: (n, ld_n)
        for trait, n, ld_n in con.execute(f"""
            SELECT
                molecular_trait_id,
                count(*),
                count(*) FILTER (
                    WHERE lower(
                        cast(in_primary_ld_panel AS VARCHAR)
                    ) = 'true'
                )
            FROM {matched}
            GROUP BY molecular_trait_id
        """).fetchall()
    }

    dataset_coverage = []

    for trait, gene, full_n, low, high, snps in full_counts:

        regional_n = regional_counts[trait]
        shared_n, ld_n = matched_counts.get(trait, (0, 0))

        assert 0 <= ld_n <= shared_n <= regional_n <= full_n

        provider_n, provider_traits = provider_counts.get(
            trait, (None, None)
        )

        if provider_n is None:

            status = "provider_count_unavailable"

        elif provider_traits != 1:

            status = "provider_trait_structure_requires_review"

        elif provider_n == full_n:

            status = "provider_variant_count_agrees"

        else:

            status = "provider_variant_count_disagrees"

        row = {
            "dataset_id": name,
            "cell_type": dataset["cell_type"],
            "gene_id": gene,
            "molecular_trait_id": trait,
            "minimum_grch38_position": low,
            "maximum_grch38_position": high,
            "expanded_variant_count": full_n,
            "expanded_nonpalindromic_snps": snps,
            "provider_tested_variants": provider_n,
            "original_regional_variants": regional_n,
            "original_harmonised_variants": shared_n,
            "original_variants_in_ld_panel": ld_n,
            "additional_variants_acquired": full_n - regional_n,
            "regional_fraction_of_expanded": regional_n / full_n,
            "harmonised_fraction_of_expanded": shared_n / full_n,
            "ld_fraction_of_expanded": ld_n / full_n,
            "coverage_status": status
        }

        dataset_coverage.append(row)
        coverage.append(row)

    raw_n = con.execute(f"""
        SELECT count(*) FROM {expanded}
    """).fetchone()[0]

    clean_n = con.execute(f"""
        SELECT count(*) FROM {clean}
    """).fetchone()[0]

    summary = {
        "dataset_id": name,
        "cell_type": dataset["cell_type"],
        "gene_cell_contexts": len(dataset_coverage),
        "expanded_raw_rows": raw_n,
        "expanded_unique_associations": clean_n,
        "original_regional_associations": sum(
            r["original_regional_variants"]
            for r in dataset_coverage
        ),
        "additional_unique_associations": sum(
            r["additional_variants_acquired"]
            for r in dataset_coverage
        ),
        "provider_count_agreements": sum(
            r["coverage_status"] ==
                "provider_variant_count_agrees"
            for r in dataset_coverage
        ),
        "provider_count_disagreements": sum(
            r["coverage_status"] ==
                "provider_variant_count_disagrees"
            for r in dataset_coverage
        ),
        "original_region_truncated_contexts": sum(
            r["additional_variants_acquired"] > 0
            for r in dataset_coverage
        ),
        "nominal_source_url": url,
        "permutation_source_url": permutation_url,
        "provider_query_error": provider_error
    }

    summaries.append(summary)

    write_tsv(
        out / f"{name}.cis_coverage.tsv",
        dataset_coverage
    )

    print(json.dumps(summary, indent=2), flush=True)

con.close()

assert len(coverage) == 74

assert sum(
    r["original_regional_variants"]
    for r in coverage
) == 153620

assert sum(
    r["original_harmonised_variants"]
    for r in coverage
) == 100564

assert sum(
    r["original_variants_in_ld_panel"]
    for r in coverage
) == 96446

write_tsv(
    out / "all_gene_cell_coverage.tsv",
    coverage
)

write_tsv(
    out / "dataset_coverage_summary.tsv",
    summaries
)

statuses = Counter(
    row["coverage_status"]
    for row in coverage
)

truncated = sum(
    row["additional_variants_acquired"] > 0
    for row in coverage
)

report = {
    "status": "gene_specific_cis_coverage_audited",
    "created_at_utc": datetime.now(timezone.utc).isoformat(),
    "resource": "eQTL Catalogue Release 8",
    "study": "BLUEPRINT",
    "genome_build": "GRCh38",
    "expanded_start": start,
    "expanded_end": end,
    "gene_cell_contexts": len(coverage),
    "coverage_status_counts": dict(statuses),
    "original_region_truncated_contexts": truncated,
    "original_regional_associations": 153620,
    "original_harmonised_associations": 100564,
    "expanded_unique_associations": sum(
        r["expanded_variant_count"] for r in coverage
    ),
    "additional_unique_associations": sum(
        r["additional_variants_acquired"] for r in coverage
    ),
    "all_provider_variant_counts_agree": (
        statuses["provider_variant_count_agrees"] == 74
    ),
    "datasets": summaries,
    "expanded_reference_audit": "pending",
    "expanded_gwas_harmonisation": "pending",
    "expanded_ld_coverage": "pending",
    "real_data_colocalisation": "not_performed",
    "gwas_governance": "IGA-DATA-001_open",
    "output_sha256": {
        p.name: digest(p)
        for p in sorted(out.iterdir())
        if p.is_file() and p.suffix != ".log"
    }
}

(out / "coverage_report.json").write_text(
    json.dumps(report, indent=2) + "\n"
)

print("\n===== COMBINED CIS COVERAGE REPORT =====")

print(json.dumps(report, indent=2))

print("PASS: All 74 gene-cell contexts audited.")

if report["all_provider_variant_counts_agree"]:

    print("PASS: All provider variant counts agree.")

else:

    print("REVIEW: Some provider counts require investigation.")
