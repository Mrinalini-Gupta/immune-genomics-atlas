"""Generate and execute scientific evidence notebooks.

Uses only the Python standard library.
No statistical model refitting is performed.
"""

import argparse
import contextlib
import csv
import hashlib
import io
import json
import subprocess
import textwrap

from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

INVENTORY = json.loads(
    (ROOT / "dashboard/assets/inventory.json").read_text()
)

MODULES = {
    m["id"]: m for m in INVENTORY["modules"]
}

COMMON = '''
from pathlib import Path
import csv
import math
import statistics

ROOT = next(
    p for p in [Path.cwd(), *Path.cwd().parents]
    if (p / "dashboard/assets/inventory.json").is_file()
    and (p / "results").is_dir()
)

def read_table(name):
    path = ROOT / "results" / MODULE / "tables" / name

    with path.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f, delimiter="\\t")
        rows = list(reader)

    assert all(
        None not in row and None not in row.values()
        for row in rows
    ), name

    return rows

def number(value):
    try:
        x = float(value)
        return x if math.isfinite(x) else None
    except (ValueError, TypeError):
        return None

def numeric(row, key):
    value = number(row[key])
    assert value is not None, (key, row)
    return value

def print_rows(rows, columns, limit=30):
    print(" | ".join(columns))
    print("-" * 70)

    for row in rows[:limit]:
        values = []

        for column in columns:
            value = row[column]

            if isinstance(value, float):
                value = format(value, ".7g")

            values.append(str(value))

        print(" | ".join(values))

    if len(rows) > limit:
        print(f"Showing {limit} of {len(rows)} rows.")

def close(a, b, tolerance=1e-8):
    return math.isclose(
        a, b,
        rel_tol=tolerance,
        abs_tol=tolerance
    )

def bh_adjust(probabilities):
    assert all(
        0 <= p <= 1 for p in probabilities
    )

    n = len(probabilities)
    order = sorted(
        range(n), key=lambda i: probabilities[i]
    )

    adjusted = [0.0] * n
    running = 1.0

    for rank in range(n, 0, -1):
        index = order[rank - 1]

        running = min(
            running,
            probabilities[index] * n / rank
        )

        adjusted[index] = running

    return adjusted

print("Research module:", MODULE)
print("Input scope: published numerical evidence")
'''

SPECS = []

def add(filename, module, question, methods, cells, interpretation):
    SPECS.append({
        "filename": filename,
        "module": module,
        "question": question,
        "methods": methods,
        "cells": cells,
        "interpretation": interpretation
    })


# =====================================================
# 01 — BULK TRANSCRIPTOMICS
# =====================================================

add(
    "01_bulk_transcriptomics",
    "bulk_transcriptomics",
    "How robust are differential-expression conclusions "
    "to alternative statistical methods and effect thresholds?",
    """
    The primary analysis uses rheumatoid arthritis versus healthy
    controls with age and sex adjustment. Examine method-specific
    evaluable feature families and distinguish ordinary null tests
    from formal minimum-effect inference.

    A post hoc observed effect-size filter is not equivalent to
    testing a composite null hypothesis.
    """,
    [
        (
            "Method-specific discovery fractions",
            '''
rows = read_table("bulk_formal_inference_summary.tsv")
summary = []

for row in rows:
    family = numeric(row, "family_size")
    available = numeric(row, "available")
    discoveries = numeric(row, "discoveries")
    unavailable = numeric(row, "unavailable")

    assert family == available + unavailable
    assert discoveries <= available

    summary.append({
        "method": row["method"],
        "threshold": row["minimum_log2FC"],
        "discoveries": int(discoveries),
        "available": int(available),
        "percent_all": 100 * discoveries / family,
        "percent_available": (
            100 * discoveries / available if available else 0
        )
    })

print_rows(summary, [
    "method", "threshold", "discoveries",
    "available", "percent_all", "percent_available"
])
'''
        ),
        (
            "Independent reconstruction of method agreement",
            '''
rows = read_table("bulk_minimum_effect_agreement.tsv")

for row in rows:
    limma = numeric(row, "limma_discoveries")
    deseq = numeric(row, "DESeq2_discoveries")
    shared = numeric(row, "shared_discoveries")

    union = limma + deseq - shared

    if union:
        jaccard = shared / union

        assert close(
            jaccard,
            numeric(row, "discovery_Jaccard"),
            1e-6
        )

        print(
            "Threshold:", row["threshold"],
            "| shared:", int(shared),
            "| Jaccard:", round(jaccard, 6),
            "| effect Spearman:", row["effect_spearman"]
        )
'''
        ),
        (
            "Cohort imbalance and secondary contrasts",
            '''
rows = read_table("cohort_standardised_differences.tsv")

ranked = sorted(
    rows,
    key=lambda r: abs(numeric(r, "standardised_difference")),
    reverse=True
)

print("Covariate imbalance:")
print_rows(ranked, ["covariate", "standardised_difference"])

print("\\nSecondary contrasts:")
rows = read_table("secondary_full_family_audit.tsv")

for row in rows:
    tested = numeric(row, "tested_features")
    discoveries = numeric(row, "local_discoveries")
    pooled = numeric(row, "pooled_discoveries")

    assert 0 <= discoveries <= tested
    assert 0 <= pooled <= tested

    print(
        row["contrast"],
        "| local discovery fraction:",
        round(discoveries / tested, 4),
        "| pooled discovery fraction:",
        round(pooled / tested, 4)
    )
'''
        )
    ],
    """
    Extensive differential-expression evidence is present in the
    primary bulk contrast, but discovery counts are not identical
    across statistical methods or minimum-effect thresholds.

    Cohort imbalance, fractional input counts, method-specific
    filtering and unavailable tests affect interpretation.

    Early and established rheumatoid arthritis are cross-sectional
    categories, not a longitudinal disease-progression trajectory.
    """
)


# =====================================================
# 02 — SINGLE-CELL ATLAS
# =====================================================

add(
    "02_single_cell_atlas",
    "single_cell_atlas",
    "How does annotation stringency change the interpretation "
    "of the retained single-cell atlas?",
    """
    Compare retained profile counts, balanced embedding
    training subsets and broad versus strict marker-supported
    annotation summaries. Profiles are not independent donors.
    """,
    [
        (
            "Retained profile and training composition",
            '''
rows = read_table("balanced_embedding_group_summary.tsv")

total = sum(
    numeric(r, "available_profiles") for r in rows
)

training = sum(
    numeric(r, "training_profiles") for r in rows
)

assert total == 190846
assert training == 14000

for row in rows:
    available = numeric(row, "available_profiles")
    selected = numeric(row, "training_profiles")

    assert selected <= available

    print(
        row["disease_group"],
        "| profiles:", int(available),
        "| cohort share:", round(100 * available / total, 3),
        "| training fraction:", round(selected / available, 5)
    )

print("Total retained profiles:", int(total))
print("Total training profiles:", int(training))
'''
        ),
        (
            "Annotation uncertainty",
            '''
rows = read_table("cohort_annotation_summary.tsv")

groups = {}

for row in rows:
    groups.setdefault(row["population"], []).append(row)

for population, records in groups.items():
    broad = sum(
        numeric(r, "broad_cluster_profiles") for r in records
    )

    strict = sum(
        numeric(r, "strict_marker_supported_profiles")
        for r in records
    )

    assert broad == strict

    print("\\nPopulation scope:", population)
    print("Broad and strict totals:", int(broad), int(strict))

    for row in records:
        broad_share = (
            numeric(row, "broad_cluster_profiles") / broad
        )

        strict_share = (
            numeric(row, "strict_marker_supported_profiles") / strict
        )

        print(
            row["annotation"],
            "| broad %:", round(100 * broad_share, 3),
            "| strict %:", round(100 * strict_share, 3),
            "| change pp:",
            round(100 * (strict_share - broad_share), 3)
        )
'''
        )
    ],
    """
    Stricter marker requirements can substantially increase the
    proportion of unresolved profiles. The balanced embedding
    is a selected training representation rather than a
    population-prevalence estimator.

    Healthy controls originate from a separate study, creating
    disease-study confounding. Donor independence is not fully
    established by the published capture inventory.
    """
)


# =====================================================
# 03 — DIFFERENTIAL ABUNDANCE
# =====================================================

add(
    "03_differential_abundance",
    "differential_abundance",
    "Do the primary RA versus PsA abundance differences "
    "remain statistically significant after multiplicity control?",
    """
    Reconstruct exact permutation probabilities using published
    extreme-allocation counts and independently implement
    Benjamini-Hochberg adjustment.

    This checks the reported permutation probabilities and FDR;
    it does not regenerate the original sample allocations.
    """,
    [
        (
            "Exact permutation probability reconstruction",
            '''
rows = read_table("primary_B2_abundance_results.tsv")

probabilities = []

for row in rows:
    n_ra = int(numeric(row, "RA_samples"))
    n_psa = int(numeric(row, "PsA_samples"))

    allocations = int(numeric(row, "total_allocations"))
    extreme = int(numeric(row, "extreme_allocations"))

    assert allocations == math.comb(n_ra + n_psa, n_ra)
    assert 0 <= extreme <= allocations

    probability = extreme / allocations

    assert close(
        probability,
        numeric(row, "exact_permutation_pvalue"),
        1e-7
    )

    probabilities.append(probability)

    print(
        row["annotation"],
        "| allocations:", allocations,
        "| extreme:", extreme,
        "| exact p:", round(probability, 8)
    )
'''
        ),
        (
            "Independent BH adjustment and effect summary",
            '''
adjusted = bh_adjust(probabilities)

discoveries = 0

for row, q in zip(rows, adjusted):
    assert close(
        q, numeric(row, "BH_FDR"), 1e-7
    )

    effect = numeric(
        row, "RA_minus_PsA_difference_pp"
    )

    assert close(
        effect,
        numeric(row, "RA_mean_abundance_pct") -
        numeric(row, "PsA_mean_abundance_pct"),
        1e-5
    )

    discoveries += q < 0.05

    print(
        row["annotation"],
        "| effect pp:", round(effect, 4),
        "| BH FDR:", round(q, 6),
        "| omission range:",
        row["leave_one_out_min_pp"],
        row["leave_one_out_max_pp"]
    )

assert discoveries == 0

print("\\nFDR discoveries:", discoveries)
'''
        )
    ],
    """
    No primary abundance comparison survives BH correction
    at the 5% level. Directional abundance differences may
    motivate additional research but are not established disease
    associations.

    Small sample sizes limit power and the available permutation
    resolution. Clinical adjustment was not performed for this
    primary comparison.
    """
)


# =====================================================
# 04 — PSEUDOBULK EXPRESSION
# =====================================================

add(
    "04_pseudobulk_expression",
    "pseudobulk_expression",
    "How sensitive are population-level expression discoveries "
    "to statistical model implementation?",
    """
    Evaluate modern and legacy edgeR quasi-likelihood
    implementations and compare valid model evidence for TMEM196.

    Rejected probability families must not be interpreted as
    valid statistical discoveries.
    """,
    [
        (
            "Controlled QL implementation comparison",
            '''
rows = read_table("controlled_QL_summary.tsv")

for row in rows:
    modern = numeric(row, "modern_discoveries")
    legacy = numeric(row, "legacy_discoveries")
    shared = numeric(row, "shared_modern_legacy")
    tested = numeric(row, "tested_genes")

    assert 0 <= shared <= min(modern, legacy)
    assert max(modern, legacy) <= tested

    union = modern + legacy - shared

    print(
        row["annotation"],
        "| tested:", int(tested),
        "| modern:", int(modern),
        "| legacy:", int(legacy),
        "| discovery Jaccard:",
        round(shared / union, 6) if union else "undefined"
    )
'''
        ),
        (
            "TMEM196 effect direction and statistical evidence",
            '''
rows = read_table("TMEM196_exact_model_evidence.tsv")

print_rows(rows, [
    "model", "threshold", "log2FC",
    "pvalue", "local_FDR", "pooled_FDR"
])

valid_effects = [
    number(r["log2FC"]) for r in rows
    if number(r["log2FC"]) is not None
]

assert valid_effects
assert all(x < 0 for x in valid_effects)

print("\\nNegative reported effects:", len(valid_effects))
print("Effect range:", min(valid_effects), max(valid_effects))

for row in rows:
    for column in ["pvalue", "local_FDR", "pooled_FDR"]:
        value = number(row[column])

        if value is not None:
            assert 0 <= value <= 1
'''
        ),
        (
            "Biological sample support",
            '''
rows = read_table("biological_sample_inventory.tsv")

print_rows(rows, [
    "annotation", "RA_samples", "PsA_samples",
    "original_genes", "retained_genes"
])

for row in rows:
    assert numeric(
        row, "retained_genes"
    ) <= numeric(row, "original_genes")
'''
        )
    ],
    """
    Expression effect direction can be consistent even when
    statistical significance changes between model implementations
    and multiple-testing scopes.

    TMEM196 remains a low-count exploratory finding rather than
    a validated biomarker. Independent biological samples,
    replication and orthogonal measurement are required.
    """
)


# =====================================================
# 05 — FUNCTIONAL ENRICHMENT
# =====================================================

add(
    "05_functional_enrichment",
    "functional_enrichment",
    "How much pathway redundancy is present, and how does "
    "methodological support vary across pathway databases?",
    """
    Recompute pathway redundancy fractions and inspect native
    versus pooled FDR support for selected representative terms.
    """,
    [
        (
            "Pathway redundancy reconstruction",
            '''
rows = read_table("pathway_redundancy_summary.tsv")

total_native = 0
total_representatives = 0
total_redundant = 0

for row in rows:
    native = numeric(row, "native_discoveries")
    representative = numeric(row, "representatives")
    redundant = numeric(row, "redundant")

    assert native == representative + redundant

    total_native += native
    total_representatives += representative
    total_redundant += redundant

    print(
        row["annotation"], row["database"],
        "| native:", int(native),
        "| representatives:", int(representative),
        "| redundancy %:",
        round(100 * redundant / native, 3) if native else 0
    )

assert total_native == total_representatives + total_redundant

print("\\nTotal native discoveries:", int(total_native))
print("Total representatives:", int(total_representatives))
print("Total redundant terms:", int(total_redundant))
'''
        ),
        (
            "Method-specific pathway discovery fractions",
            '''
rows = read_table("pathway_method_evidence_summary.tsv")

for row in rows:
    available = numeric(row, "evaluable")
    discoveries = numeric(row, "discoveries")

    assert discoveries <= available

    print(
        row["annotation"],
        row["database"],
        row["method"],
        "| evaluable:", int(available),
        "| discovery fraction:",
        round(discoveries / available, 5) if available else "NA"
    )
'''
        ),
        (
            "Selected representative pathways",
            '''
rows = read_table("selected_representative_pathways.tsv")

ranked = sorted(
    rows,
    key=lambda r: (
        number(r["native_FDR"])
        if number(r["native_FDR"]) is not None else 1
    )
)

print_rows(ranked, [
    "annotation", "database", "term_name",
    "NES", "native_FDR", "pooled_FDR"
], limit=25)
'''
        )
    ],
    """
    Redundancy reduction improves interpretability of overlapping
    gene sets. Representative pathways are not independent
    biological mechanisms, and enrichment evidence is conditional
    on the selected gene universe, ranking and reference database.

    Native and pooled FDR results answer different multiplicity
    questions and must remain separately identified.
    """
)


# =====================================================
# 06 — STATISTICAL GENETICS
# =====================================================

add(
    "06_statistical_genetics",
    "statistical_genetics",
    "How does the MHC region influence genome-wide significant "
    "record counts and probability distributions?",
    """
    Reconstruct autosomal record totals and compare published
    MHC sensitivity scenarios.

    Variant records are not independent loci. Source-wide
    statistics differ in scope from historical filtered analyses.
    """,
    [
        (
            "Autosomal record accounting",
            '''
rows = read_table("GWAS_chromosome_coverage.tsv")

chromosomes = {
    int(numeric(r, "chromosome")) for r in rows
}

assert chromosomes == set(range(1, 23))

total = sum(
    numeric(r, "autosomal_records") for r in rows
)

assert total == 13297690

print("Autosomes:", len(chromosomes))
print("Total records:", int(total))

for row in rows:
    count = numeric(row, "autosomal_records")

    print(
        "Chromosome", row["chromosome"],
        "| records:", int(count),
        "| share %:", round(100 * count / total, 4)
    )
'''
        ),
        (
            "MHC-excluded sensitivity",
            '''
rows = read_table("GWAS_MHC_sensitivity_summary.tsv")

full = max(
    rows, key=lambda r: numeric(r, "coordinate_eligible")
)

full_n = numeric(full, "coordinate_eligible")
full_sig = numeric(
    full, "reported_genomewide_significant"
)

for row in rows:
    retained = numeric(row, "coordinate_eligible")
    significant = numeric(
        row, "reported_genomewide_significant"
    )

    removed = full_n - retained
    significant_removed = full_sig - significant

    print(
        row["scenario"],
        "| excluded records:", int(removed),
        "| excluded share %:",
        round(100 * removed / full_n, 5),
        "| excluded significant records:",
        int(significant_removed),
        "| significant share removed %:",
        round(100 * significant_removed / full_sig, 5),
        "| lambda:", row["lambda_reported"]
    )
'''
        ),
        (
            "Reported versus reconstructed probabilities",
            '''
rows = read_table(
    "GWAS_probability_reconstruction_summary.tsv"
)

print_rows(rows, list(rows[0]))

for row in rows:
    total = numeric(row, "jointly_comparable")

    for field in [
        "difference_above_0_1", "difference_above_1"
    ]:
        count = numeric(row, field)

        assert 0 <= count <= total

        print(
            field, "| fraction:",
            format(count / total, ".8g")
        )
'''
        )
    ],
    """
    MHC-region records account for a disproportionate fraction
    of genome-wide significant associations. This concentration
    cannot be interpreted as the number of independent causal loci.

    Extremely small probabilities require stable numerical
    representations. Differences between reported and reconstructed
    Wald probabilities can arise from statistical assumptions and
    source-level rounding.
    """
)


# =====================================================
# 07 — CROSS-TRANSCRIPTOMIC INTEGRATION
# =====================================================

add(
    "07_cross_transcriptomic_integration",
    "cross_transcriptomic_integration",
    "Is agreement across studies stronger at pathway level "
    "than at individual gene level?",
    """
    Compare published Spearman correlations across gene-level
    and pathway-level summaries for each annotated population.
    """,
    [
        (
            "Gene and pathway concordance",
            '''
genes = read_table("cross_study_gene_concordance.tsv")
pathways = read_table("cross_study_pathway_concordance.tsv")

gene_map = {
    r["annotation"]: numeric(r, "spearman_rho")
    for r in genes
}

for row in pathways:
    population = row["annotation"]
    gene_rho = gene_map[population]
    pathway_rho = numeric(row, "spearman_rho")

    assert -1 <= gene_rho <= 1
    assert -1 <= pathway_rho <= 1

    print(
        population, row["database"],
        "| gene rho:", round(gene_rho, 6),
        "| pathway rho:", round(pathway_rho, 6),
        "| descriptive difference:",
        round(pathway_rho - gene_rho, 6)
    )
'''
        ),
        (
            "Candidate evidence coverage",
            '''
rows = read_table("cross_study_candidate_summary.tsv")

print_rows(rows, [
    "annotation",
    "cross_study_multi_evidence_pathways",
    "unique_candidate_genes",
    "direct_gene_level_concordance_candidates",
    "stringent_candidate_gene_records"
])
'''
        )
    ],
    """
    Pathway-level concordance can exceed gene-level concordance,
    but the comparison is descriptive. Different study contrasts,
    feature families and pathway construction procedures prevent
    interpretation as independent replication.
    """
)


# =====================================================
# 08 — REGULATORY GENOMICS
# =====================================================

add(
    "08_regulatory_genomics",
    "regulatory_genomics",
    "How much regulatory and genetic context supports "
    "the exploratory candidate records?",
    """
    Calculate context-layer coverage from aggregate candidate
    inventories and verify regulatory robustness accounting.
    """,
    [
        (
            "Multi-omics context coverage",
            '''
rows = read_table("primary_multiomics_summary.tsv")

fields = [
    "coordinates_available",
    "regulatory_direction_support",
    "RA_genetic_context",
    "PsA_genetic_context",
    "cCRE_variant_context",
    "promoter_context",
    "all_context_layers_present"
]

for row in rows:
    n = numeric(row, "candidate_records")

    assert n > 0

    print("\\nPopulation:", row["annotation"])
    print("Candidate records:", int(n))

    for field in fields:
        value = numeric(row, field)

        assert 0 <= value <= n

        print(
            field, "| count:", int(value),
            "| coverage %:", round(100 * value / n, 4)
        )
'''
        ),
        (
            "Direction robustness versus FDR evidence",
            '''
rows = read_table("primary_regulatory_summary.tsv")

for row in rows:
    tested = numeric(row, "regulators_tested")
    robust = numeric(row, "direction_robust_signatures")
    supported = numeric(
        row, "FDR_supported_robust_signatures"
    )

    assert 0 <= supported <= robust <= tested

    print(
        row["annotation"],
        "| tested:", int(tested),
        "| direction robust:", int(robust),
        "| FDR-supported robust:", int(supported)
    )
'''
        )
    ],
    """
    Regulatory direction consistency and genomic proximity
    provide contextual evidence rather than proof of a causal
    mechanism. Missing regulatory or genetic context cannot be
    treated automatically as evidence against a candidate.
    """
)


# =====================================================
# 09 — CANDIDATE PRIORITISATION
# =====================================================

add(
    "09_candidate_prioritisation",
    "candidate_prioritisation",
    "Which candidate rankings survive perturbation of the "
    "composite evidence weighting policy?",
    """
    Reconstruct realised score contributions and Jaccard overlap
    across ablation scenarios. Inspect candidates consistently
    retained within the top-ranked set.
    """,
    [
        (
            "Nominal versus realised score composition",
            '''
rows = read_table("realised_score_contribution.tsv")

total = sum(
    numeric(r, "mean_weighted_contribution")
    for r in rows
)

assert total > 0

for row in rows:
    realised = numeric(
        row, "mean_weighted_contribution"
    ) / total

    assert close(
        realised,
        numeric(row, "realised_contribution_fraction"),
        1e-6
    )

    print(
        row["component"],
        "| nominal %:",
        round(100 * numeric(row, "nominal_weight"), 4),
        "| realised %:", round(100 * realised, 4)
    )
'''
        ),
        (
            "Independent ablation overlap reconstruction",
            '''
rows = read_table("active_ablation_sensitivity_summary.tsv")

for row in rows:
    balanced = numeric(row, "balanced_top_set")
    ablated = numeric(row, "ablated_top_set")
    shared = numeric(row, "shared_top_candidates")

    assert 0 <= shared <= min(balanced, ablated)

    union = balanced + ablated - shared
    jaccard = shared / union if union else 0

    assert close(
        jaccard, numeric(row, "top25_Jaccard"), 1e-6
    )

    print(
        row["scenario"],
        "| shared:", int(shared),
        "| Jaccard:", round(jaccard, 6),
        "| rank rho:", row["spearman_rank_correlation"]
    )
'''
        ),
        (
            "Candidates retained across ablations",
            '''
rows = read_table("all_ablation_robust_top25_candidates.tsv")

print_rows(rows, [
    "gene_symbol", "gene_id", "scenarios_evaluated",
    "top25_scenarios", "best_rank", "worst_rank",
    "median_rank"
])

robust = [
    row for row in rows
    if numeric(row, "top25_scenarios") ==
       numeric(row, "scenarios_evaluated")
]

print("\\nConsistently retained candidates:")

for row in robust:
    print(row["gene_symbol"], row["gene_id"])
'''
        )
    ],
    """
    Composite candidate rankings depend on the availability,
    weighting and correlation of evidence components.

    Realised score contributions are mathematical properties of
    the scoring system, not measures of biological importance.
    Persistent high ranking does not establish therapeutic
    suitability or causal disease involvement.
    """
)


# =====================================================
# 10 — STATISTICAL VALIDATION
# =====================================================

add(
    "10_statistical_validation",
    "statistical_validation",
    "Which statistical checks support the published results, "
    "and which numerical limitations remain?",
    """
    Inspect method execution status, probability diagnostics,
    unavailable DESeq2 tests and published validation records.
    """,
    [
        (
            "Statistical execution status",
            '''
rows = read_table("execution_status.tsv")

statuses = {}

for row in rows:
    status = row["status"]
    statuses[status] = statuses.get(status, 0) + 1

print("Execution status counts:")

for status, count in sorted(statuses.items()):
    print(status, count)

print("\\nProbability diagnostics:")

for row in rows:
    invalid = number(row["invalid_probabilities"])

    if invalid is not None and invalid > 0:
        print(
            row["annotation"], row["method"],
            row["threshold"],
            "| invalid probabilities:", int(invalid),
            "| status:", row["status"]
        )
'''
        ),
        (
            "Unavailable DESeq2 tests",
            '''
rows = read_table("DESeq2_unavailable_test_summary.tsv")

for row in rows:
    unavailable = numeric(row, "unavailable_original")
    restored = numeric(row, "restored_without_Cooks_filter")
    still = numeric(row, "still_unavailable")

    assert unavailable == restored + still

    print_rows([row], list(row))
'''
        ),
        (
            "Validation record inventory",
            '''
for table in [
    "final_bulk_validation.tsv",
    "candidate_ablation_validation.tsv"
]:
    print("\\n", table)
    rows = read_table(table)

    print_rows(rows, ["check", "status"])

print("\\nValidation evidence is read from published records.")
print("A recorded check is not an independent new model fit.")
'''
        )
    ],
    """
    Statistical validation distinguishes reproducible numerical
    results from unavailable or invalid inference.

    Historical reproduction evidence and current summary
    reconstruction do not establish a complete independently
    installed raw-data-to-results workflow.

    The project has not undergone independent biological
    replication or peer review.
    """
)


# =====================================================
# NOTEBOOK CONSTRUCTION AND EXECUTION
# =====================================================

def markdown(source, index):
    return {
        "cell_type": "markdown",
        "id": f"md-{index:03d}",
        "metadata": {},
        "source": textwrap.dedent(source).strip() + "\n"
    }

def execute_cell(source, namespace, index, count):
    source = textwrap.dedent(source).strip() + "\n"

    output = io.StringIO()

    with contextlib.redirect_stdout(output):
        exec(
            compile(source, f"notebook-cell-{index}", "exec"),
            namespace
        )

    text = output.getvalue()

    return {
        "cell_type": "code",
        "id": f"code-{index:03d}",
        "metadata": {},
        "execution_count": count,
        "source": source,
        "outputs": [
            {
                "output_type": "stream",
                "name": "stdout",
                "text": text
            }
        ] if text else []
    }

def make_notebook(spec):
    module = MODULES[spec["module"]]

    namespace = {
        "__name__": "__main__"
    }

    cells = []
    count = 0

    def md(source):
        cells.append(markdown(source, len(cells)))

    def code(source):
        nonlocal count
        count += 1

        cells.append(
            execute_cell(
                source, namespace, len(cells), count
            )
        )

    md(
        "# " + module["title"] + "\n\n"
        "**Immune Genomics Atlas | Mrinalini Gupta**\n\n"
        "## Research question\n\n" +
        spec["question"] + "\n\n"
        "## Methods and analytical scope\n\n" +
        textwrap.dedent(spec["methods"]).strip()
    )

    code(
        "MODULE = " + repr(spec["module"]) + "\n" +
        textwrap.dedent(COMMON)
    )

    for heading, source in spec["cells"]:
        md("## " + heading)
        code(source)

    md(
        "## Scientific interpretation\n\n" +
        textwrap.dedent(spec["interpretation"]).strip()
    )

    figures = module["figures"]

    if figures:
        md("## Original scientific figures\n\n"
           "The following images are the original published "
           "scientific outputs. They are referenced rather "
           "than duplicated inside the notebook.\n\n" +
           "\n".join(
               "- [" + f["name"].replace("_", " ") +
               "](../" + f["path"] + ")"
               for f in figures
           ))

    md(
        "## Source tables\n\n" +
        "\n".join(
            "- [" + t["name"] +
            "](../" + t["path"] + ")"
            for t in module["tables"]
        )
    )

    md(
        "## References and reproducibility\n\n"
        "- [Full scientific module](../" +
        module["documentation"] + ")\n"
        "- [Data sources](../results/DATA_SOURCES.md)\n"
        "- [Statistical method references]"
        "(../results/METHOD_REFERENCES.md)\n"
        "- [Reproducibility status]"
        "(../reproducibility/REPRODUCTION_STATUS.md)\n\n"
        "The stored outputs were generated by executing "
        "the notebook's Python cells using the repository's "
        "standard-library execution builder. No Jupyter "
        "kernel or fresh biological model fit was used."
    )

    return {
        "cells": cells,
        "metadata": {
            "kernelspec": {
                "display_name": "Python 3",
                "language": "python",
                "name": "python3"
            },
            "language_info": {
                "name": "python",
                "file_extension": ".py",
                "mimetype": "text/x-python",
                "pygments_lexer": "ipython3"
            }
        },
        "nbformat": 4,
        "nbformat_minor": 5
    }

def verify_sources():
    items = [INVENTORY["overview"]]

    for module in INVENTORY["modules"]:
        items.extend(module["tables"])
        items.extend(module["figures"])

    for item in items:
        value = hashlib.sha256(
            (ROOT / item["path"]).read_bytes()
        ).hexdigest()

        assert value == item["sha256"], item["path"]

    print("PASS: Original scientific source hashes verified")

def build(check=False):
    verify_sources()

    manifest = []

    for spec in SPECS:
        name = spec["filename"] + ".ipynb"

        notebook = make_notebook(spec)

        content = (
            json.dumps(
                notebook,
                indent=2,
                ensure_ascii=False,
                allow_nan=False
            ) + "\n"
        ).encode()

        path = ROOT / "notebooks" / name

        if check:
            assert path.read_bytes() == content, name
        else:
            path.write_bytes(content)

        code_cells = [
            c for c in notebook["cells"]
            if c["cell_type"] == "code"
        ]

        manifest.append({
            "notebook": name,
            "module": spec["module"],
            "code_cells": len(code_cells),
            "executed_cells": sum(
                c["execution_count"] is not None
                for c in code_cells
            ),
            "source_tables": len(
                MODULES[spec["module"]]["tables"]
            ),
            "sha256": hashlib.sha256(content).hexdigest(),
            "execution": "python_standard_library"
        })

        print(
            "PASS:", name,
            "| executed code cells:", len(code_cells)
        )

    destination = ROOT / "notebooks/execution_manifest.tsv"

    output = io.StringIO()

    writer = csv.DictWriter(
        output,
        fieldnames=list(manifest[0]),
        delimiter="\t",
        lineterminator="\n"
    )

    writer.writeheader()
    writer.writerows(manifest)

    content = output.getvalue()

    if check:
        assert destination.read_text() == content
    else:
        destination.write_text(content)

    print("\nNotebooks:", len(manifest))
    print(
        "Executed code cells:",
        sum(r["executed_cells"] for r in manifest)
    )

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()

    build(check=args.check)
