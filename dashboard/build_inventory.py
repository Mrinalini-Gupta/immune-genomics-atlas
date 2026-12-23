"""Build an inventory of Git-tracked scientific results."""

import csv
import hashlib
import json
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

MODULES = [
    (
        "bulk_transcriptomics",
        "Bulk transcriptomics",
        "Differential expression and minimum-effect inference",
        "Compare edgeR, limma-voom and DESeq2 across the primary "
        "rheumatoid arthritis contrast. Cohort imbalance and "
        "method-specific test availability require careful interpretation."
    ),
    (
        "single_cell_atlas",
        "Single-cell atlas",
        "Cell populations and annotation uncertainty",
        "Explore provisional cell populations, balanced embeddings "
        "and strict marker-supported annotations. Retained profiles "
        "are not independent biological replicates."
    ),
    (
        "differential_abundance",
        "Differential abundance",
        "Sample-level permutation inference",
        "Compare rheumatoid and psoriatic arthritis using exact "
        "sample-label permutations. The primary comparison does "
        "not establish significant abundance changes after FDR control."
    ),
    (
        "pseudobulk_expression",
        "Pseudobulk expression",
        "Population-specific expression models",
        "Inspect sample-level differential expression and model "
        "sensitivity. TMEM196 is an exploratory, method-dependent "
        "finding rather than a validated biomarker."
    ),
    (
        "functional_enrichment",
        "Functional enrichment",
        "Pathway-level statistical evidence",
        "Compare GSEA, ORA and CAMERA evidence. Redundancy reduction "
        "organises overlapping biological terms without establishing "
        "independent pathway replication."
    ),
    (
        "cross_transcriptomic_integration",
        "Cross-transcriptomic integration",
        "Gene and pathway concordance",
        "Examine agreement across studies and transcriptomic scales. "
        "The contrasts differ and must not be interpreted as "
        "independent replication."
    ),
    (
        "statistical_genetics",
        "Statistical genetics",
        "GWAS probability reconstruction and MHC sensitivity",
        "Explore reported and reconstructed Wald probabilities, "
        "genomic inflation and MHC-excluded analyses. Significant "
        "variant records are not independent genetic loci."
    ),
    (
        "regulatory_genomics",
        "Regulatory genomics",
        "Regulatory and genetic evidence integration",
        "Inspect regulatory direction consistency and candidate "
        "context coverage. Contextual associations do not establish "
        "causal regulatory mechanisms."
    ),
    (
        "candidate_prioritisation",
        "Candidate prioritisation",
        "Evidence weighting and rank robustness",
        "Examine candidate evidence coverage and ranking sensitivity. "
        "Composite scores are exploratory priorities, not "
        "probabilities of therapeutic success."
    ),
    (
        "statistical_validation",
        "Statistical validation",
        "Numerical safeguards and execution evidence",
        "Inspect valid and rejected statistical test families, "
        "numerical checks and reproducibility limitations."
    )
]

CHARTS = {
    "bulk_transcriptomics": [
        {
            "table": "bulk_formal_inference_summary.tsv",
            "title": "Method-specific differential expression",
            "label": "method",
            "value": "discoveries",
            "where": {"minimum_log2FC": 0},
            "unit": "Discoveries",
            "note": "Ordinary null tests; method-specific evaluable families."
        }
    ],
    "single_cell_atlas": [
        {
            "table": "balanced_embedding_group_summary.tsv",
            "title": "Retained profiles by disease group",
            "label": "disease_group",
            "value": "available_profiles",
            "unit": "Profiles",
            "note": "Profiles are nested within sample-associated captures."
        }
    ],
    "differential_abundance": [
        {
            "table": "primary_B2_abundance_results.tsv",
            "title": "RA minus PsA abundance differences",
            "label": "annotation",
            "value": "RA_minus_PsA_difference_pp",
            "unit": "Percentage points",
            "note": "Descriptive effects; consult the FDR and permutation results."
        }
    ],
    "pseudobulk_expression": [
        {
            "table": "controlled_QL_summary.tsv",
            "title": "Modern edgeR discoveries",
            "label": "annotation",
            "value": "modern_discoveries",
            "unit": "Discoveries",
            "note": "Controlled QL implementation comparison."
        }
    ],
    "functional_enrichment": [
        {
            "table": "pathway_redundancy_summary.tsv",
            "title": "Representative pathway counts",
            "label": "annotation",
            "value": "representatives",
            "unit": "Pathways",
            "note": "Individual annotation/database rows; not independent pathways."
        }
    ],
    "cross_transcriptomic_integration": [
        {
            "table": "cross_study_gene_concordance.tsv",
            "title": "Cross-study gene concordance",
            "label": "annotation",
            "value": "spearman_rho",
            "unit": "Spearman correlation",
            "note": "Different study contrasts; not biological replication."
        }
    ],
    "statistical_genetics": [
        {
            "table": "GWAS_MHC_sensitivity_summary.tsv",
            "title": "Genome-wide significant GWAS records",
            "label": "scenario",
            "value": "reported_genomewide_significant",
            "unit": "Variant records",
            "note": "Counts are not numbers of independent loci."
        }
    ],
    "regulatory_genomics": [
        {
            "table": "primary_multiomics_summary.tsv",
            "title": "Candidate regulatory support",
            "label": "annotation",
            "value": "regulatory_direction_support",
            "unit": "Candidate records",
            "note": "Direction consistency is contextual, not causal evidence."
        }
    ],
    "candidate_prioritisation": [
        {
            "table": "realised_score_contribution.tsv",
            "title": "Realised evidence score composition",
            "label": "component",
            "value": "realised_contribution_fraction",
            "scale": 100,
            "unit": "Percent",
            "note": "Realised score contribution, not biological feature importance."
        }
    ]
}

def tracked_paths():
    raw = subprocess.check_output(
        ["git", "ls-files", "-z"],
        cwd=ROOT
    )
    return sorted(x for x in raw.decode().split("\0") if x)

def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def describe_table(name):
    path = ROOT / name

    with path.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.reader(f, delimiter="\t")
        header = next(reader)
        rows = list(reader)

    assert len(set(header)) == len(header), name
    assert all(len(row) == len(header) for row in rows), name

    return {
        "name": path.name,
        "path": name,
        "columns": header,
        "rows": len(rows),
        "bytes": path.stat().st_size,
        "sha256": sha256(path)
    }

def describe_figure(name):
    path = ROOT / name
    raw = path.read_bytes()

    assert raw[:8] == b"\x89PNG\r\n\x1a\n", name

    return {
        "name": path.stem,
        "path": name,
        "width": int.from_bytes(raw[16:20], "big"),
        "height": int.from_bytes(raw[20:24], "big"),
        "bytes": len(raw),
        "sha256": hashlib.sha256(raw).hexdigest()
    }

def numeric_match(value, expected):
    try:
        return float(value) == float(expected)
    except (ValueError, TypeError):
        return value == str(expected)

def prepare_chart(module, spec):
    table = ROOT / "results" / module / "tables" / spec["table"]

    with table.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))

    points = []

    for row in rows:
        if not all(
            numeric_match(row[key], expected)
            for key, expected in spec.get("where", {}).items()
        ):
            continue

        try:
            value = float(row[spec["value"]])
        except (ValueError, TypeError):
            continue

        import math
        if not math.isfinite(value):
            continue

        label = row[spec["label"]]

        if module == "functional_enrichment":
            label += " / " + row["database"]

        points.append({
            "label": label,
            "value": value * spec.get("scale", 1)
        })

    assert points, f"Chart has no valid data: {spec['title']}"

    result = dict(spec)
    result["points"] = points
    result["source"] = table.relative_to(ROOT).as_posix()

    return result

def build():
    tracked = tracked_paths()

    modules = []

    for slug, title, subtitle, interpretation in MODULES:
        prefix = f"results/{slug}/"

        figures = [
            describe_figure(x)
            for x in tracked
            if x.startswith(prefix) and x.endswith(".png")
        ]

        tables = [
            describe_table(x)
            for x in tracked
            if x.startswith(prefix) and x.endswith(".tsv")
        ]

        documentation = prefix + "README.md"

        assert documentation in tracked
        assert tables, slug

        modules.append({
            "id": slug,
            "title": title,
            "subtitle": subtitle,
            "interpretation": interpretation,
            "documentation": documentation,
            "figures": figures,
            "tables": tables,
            "charts": [
                prepare_chart(slug, spec)
                for spec in CHARTS.get(slug, [])
            ]
        })

    overview = describe_figure(
        "results/overview/research_architecture.png"
    )

    png_count = 1 + sum(len(m["figures"]) for m in modules)
    table_count = sum(len(m["tables"]) for m in modules)

    assert png_count == 53, png_count
    assert table_count == 71, table_count

    docs = [
        "results/ANALYSIS_GUIDE.md",
        "results/DATA_SOURCES.md",
        "results/METHOD_REFERENCES.md",
        "results/FINAL_PUBLICATION_REVIEW.md",
        "reproducibility/REPRODUCTION_STATUS.md",
        "reproducibility/README.md",
        "THIRD_PARTY_NOTICES.md"
    ]

    for name in docs:
        assert name in tracked, name

    inventory = {
        "title": "Immune Genomics Atlas",
        "author": "Mrinalini Gupta",
        "scientific_scope": "Exploratory inflammatory arthritis research",
        "source_commit": subprocess.check_output(
            ["git", "rev-parse", "HEAD"],
            cwd=ROOT,
            text=True
        ).strip(),
        "counts": {
            "modules": len(modules),
            "figures": png_count,
            "tables": table_count
        },
        "overview": overview,
        "modules": modules,
        "documentation": docs
    }

    destination = ROOT / "dashboard" / "assets" / "inventory.json"

    destination.write_text(
        json.dumps(
            inventory,
            ensure_ascii=False,
            indent=2,
            allow_nan=False
        ) + "\n",
        encoding="utf-8"
    )

    print("PASS: Scientific inventory generated")
    print("Modules:", len(modules))
    print("PNG images:", png_count)
    print("Tables:", table_count)
    print("Interactive charts:", sum(len(m["charts"]) for m in modules))

if __name__ == "__main__":
    build()
