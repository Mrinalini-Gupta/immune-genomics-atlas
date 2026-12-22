import hashlib
import json
import re
import subprocess
import sys

from pathlib import Path
from datetime import datetime, timezone

import numpy as np
import pandas as pd


ROOT = Path.cwd().resolve()
SCRATCH = ROOT / "scratch"
RUN = Path(sys.argv[1]).resolve()

POP = SCRATCH / "real-synovial-population-evaluation-yysbRZKN"

ABUND = SCRATCH / "real-synovial-descriptive-abundance-V1ISCzMW"

CLIN = SCRATCH / "real-synovial-clinical-metadata-qXX02UVO"

HEAD = "d5ea58003751d3cc5bc9e145f0b1cdbd21d5f122"

protected = {}


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def sha(path):
    h = hashlib.sha256()

    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(4194304), b""):
            h.update(block)

    return h.hexdigest()


def read(path):
    return json.loads(Path(path).read_text())


def write(path, obj):
    Path(path).write_text(
        json.dumps(
            obj, indent=2, sort_keys=True,
            allow_nan=False
        ) + "\n"
    )


def table(path):
    return pd.read_csv(
        path, sep="\t",
        keep_default_na=False
    )


def save(frame, name):
    frame.to_csv(
        RUN / name, sep="\t", index=False
    )


def git(*args):
    return subprocess.check_output(
        ["git", *args], text=True
    ).strip()


def guard():
    require(
        git("branch", "--show-current") == "main"
        and git("rev-parse", "HEAD") == HEAD
        and git("rev-parse", "origin/main") == HEAD
        and not git("status", "--porcelain"),
        "Repository state changed"
    )


def protect(path):
    require(
        path.is_file()
        and path.resolve() == path
        and path.is_relative_to(SCRATCH),
        f"Invalid protected source: {path}"
    )

    protected[path] = sha(path)
    return path


def verified(folder, evidence, name):
    path = protect(folder / name)

    require(
        protected[path]
            == evidence["output_checksums"][name],
        f"Input fingerprint differs: {name}"
    )

    return path


guard()

require(
    RUN.is_relative_to(SCRATCH)
    and not (RUN / "validation.json").exists(),
    "Invalid output checkpoint"
)


print("\n===== 1. VERIFY UPSTREAM STATISTICAL EVIDENCE =====")

pe = read(protect(POP / "validation.json"))
ae = read(protect(ABUND / "validation.json"))

require(
    pe["status"]
        == "real_synovial_analytical_population_review_ready"
    and ae["status"]
        == "real_synovial_descriptive_abundance_review_ready"
    and pe["published_commit"] == HEAD
    and ae["published_commit"] == HEAD
    and pe["samples_processed"] == 14
    and pe["analytical_arms"] == 8
    and ae["descriptive_effect_records"] == 93
    and not ae["human_data_inference_approved"]
    and not pe["clinical_donor_independence_verified"],
    "Unexpected statistical checkpoint"
)

inventory = table(verified(
    POP, pe, "sample_inventory.tsv"
))

composition = table(verified(
    POP, pe, "sample_population_composition.tsv"
))

feasibility = table(verified(
    POP, pe, "pseudobulk_population_feasibility.tsv"
))

robustness = table(verified(
    ABUND, ae, "cross_arm_abundance_robustness.tsv"
))

old_gate = read(verified(
    ABUND, ae, "statistical_design_gate.json"
))

require(
    len(inventory) == 14
    and inventory["sample_accession"].is_unique
    and len(composition) == 1302
    and len(feasibility) == 85
    and len(robustness) == 11
    and not old_gate["formal_abundance_modelling_approved"],
    "Statistical inventory differs"
)

print("PASS: Existing abundance and feasibility evidence.")


print("\n===== 2. RECOVER ORIGINAL METADATA EVIDENCE =====")

crosswalk_path = protect(
    CLIN / "verified_sample_file_crosswalk.tsv"
)

donor_path = protect(
    CLIN / "donor_independence_evidence.json"
)

clinical_path = protect(
    CLIN / "provisional_clinical_metadata.tsv"
)

outstanding_path = protect(
    CLIN / "outstanding_metadata_review.tsv"
)

crosswalk = table(crosswalk_path)
donor_evidence = read(donor_path)
clinical = table(clinical_path)

clinical_manifest = CLIN / "validation.json"
historical_checksums = None

if clinical_manifest.is_file():

    clinical_record = read(protect(clinical_manifest))

    historical_checksums = clinical_record.get(
        "output_checksums"
    )

historical_checks = 0

if isinstance(historical_checksums, dict):

    for path in [
        crosswalk_path, donor_path,
        clinical_path, outstanding_path
    ]:

        expected = historical_checksums.get(path.name)

        if expected is not None:

            require(
                protected[path] == expected,
                f"Historical metadata changed: {path.name}"
            )

            historical_checks += 1

print("Original crosswalk columns:")
print(crosswalk.columns.tolist())

print("Clinical metadata columns:")
print(clinical.columns.tolist())

print("Earlier donor evidence fields:")
print(list(donor_evidence.keys()))

print("Historical file checksums verified:",
      historical_checks)


print("\n===== 3. ESTABLISH DEPOSITED PATIENT LABELS =====")

# Public study accession labels.
# These are not personal identities or inferred genetic IDs.

records = []

for i in range(5):
    records.append({
        "sample_accession": f"GSM{6044087+i}",
        "expected_disease_group": "PsA",
        "expected_series": "GSE200815",
        "published_patient_label": f"PSA patient {i+1}"
    })

for i in range(4):
    records.append({
        "sample_accession": f"GSM{6044092+i}",
        "expected_disease_group": "RA",
        "expected_series": "GSE200815",
        "published_patient_label": f"RA patient {i+1}"
    })

for i in range(5):
    records.append({
        "sample_accession": f"GSM{7868582+i}",
        "expected_disease_group": "HC",
        "expected_series": "GSE246416",
        "published_patient_label": f"HC donor {i+1}"
    })

public = pd.DataFrame(records)

samples = inventory.merge(
    public,
    on="sample_accession",
    validate="one_to_one"
)

require(
    len(samples) == 14
    and samples["disease_group"].tolist()
        == samples["expected_disease_group"].tolist()
    and samples["series"].tolist()
        == samples["expected_series"].tolist()
    and samples["published_patient_label"].is_unique,
    "Public sample inventory differs"
)

# Find the accession field without guessing
# the historical crosswalk column name.

expected_accessions = set(
    samples["sample_accession"]
)

accession_fields = [
    field for field in crosswalk.columns
    if set(crosswalk[field].astype(str))
        == expected_accessions
]

require(
    len(accession_fields) >= 1,
    "No matching accession field in historical crosswalk"
)

accession_field = accession_fields[0]

require(
    len(crosswalk) == 14
    and crosswalk[accession_field].is_unique,
    "Historical accession mapping is not one-to-one"
)

samples["historical_crosswalk_match"] = True

samples["study_reported_distinct_patient_support"] = (
    samples["disease_group"].isin(["RA", "PsA"])
)

samples["clinical_donor_identity_independently_verified"] = False

samples["formal_inference_approved"] = False

save(samples, "sample_replication_review.tsv")

print(samples[[
    "sample_accession",
    "disease_group",
    "series",
    "published_patient_label",
    "historical_crosswalk_match"
]].to_string(index=False))


print("\n===== 4. RECORD TECHNICAL ACCESSION EVIDENCE =====")

# Distinct BioSample or SRA accessions are supporting
# provenance, not proof of independent patients.

technical = []

for prefix in ["SAMN", "SRS", "SRX", "SRR"]:

    pattern = re.compile(
        rf"{prefix}[0-9]+"
    )

    matches = {}

    for field in crosswalk.columns:

        values = crosswalk[field].astype(str)

        if values.map(
            lambda value: bool(pattern.fullmatch(value))
        ).all():

            matches[field] = values.nunique()

    technical.append({
        "accession_type": prefix,
        "matching_columns": ";".join(matches),
        "unique_accession_counts": ";".join(
            str(v) for v in matches.values()
        ),
        "biological_independence_proven": False
    })

save(
    pd.DataFrame(technical),
    "technical_accession_inventory.tsv"
)

print(pd.DataFrame(technical).to_string(index=False))


print("\n===== 5. FREEZE PUBLIC DOCUMENTARY EVIDENCE =====")

# Manually curated evidence from the published paper
# and public GEO records reviewed in ChatGPT.
# These are not freshly downloaded source snapshots.

literature = {
    "review_date": "2026-12-22",
    "sources": [
        {
            "source": "Floudas et al. 2022",
            "doi": "10.1136/annrheumdis-2021-221761",
            "url": "https://pubmed.ncbi.nlm.nih.gov/35701153/",
            "finding":
                "The study reports four RA and five PsA patients."
        },
        {
            "source": "GSE200815",
            "url":
                "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE200815",
            "finding":
                "Nine patient-labelled samples, with biopsies pooled within patient."
        },
        {
            "source": "GSE246416",
            "url":
                "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246416",
            "finding":
                "Five HC donor accessions are listed, while the design description mentions four analysed HC samples."
        },
        {
            "source": "Hanlon et al. 2024",
            "doi": "10.1126/sciadv.adj1252",
            "url":
                "https://pmc.ncbi.nlm.nih.gov/articles/PMC11423874/",
            "finding":
                "Provides the context for the HC and RA macrophage analysis."
        }
    ],
    "RA_PsA_distinct_patient_documentary_support": True,
    "HC_inventory_discrepancy_unresolved": True,
    "independent_patient_verification_completed": False,
    "clinical_covariates_verified": False,
    "raw_genetic_identity_matching_performed": False,
    "reidentification_performed": False,
    "source_snapshots_downloaded_by_this_script": False
}

write(
    RUN / "public_documentary_evidence.json",
    literature
)


print("\n===== 6. REVIEW OVERALL DESIGN ESTIMABILITY =====")

primary = samples[
    samples["disease_group"].isin(["RA", "PsA"])
].copy()

require(
    len(primary) == 9
    and primary["disease_group"].value_counts().to_dict()
        == {"PsA": 5, "RA": 4}
    and primary["series"].nunique() == 1,
    "Primary contrast inventory differs"
)

design = np.column_stack([
    np.ones(len(primary)),
    (primary["disease_group"] == "RA").astype(int)
])

rank = int(np.linalg.matrix_rank(design))

require(rank == 2, "Primary design rank differs")

design_frame = pd.DataFrame({
    "sample_accession": primary["sample_accession"],
    "disease_group": primary["disease_group"],
    "intercept": 1,
    "RA_indicator": (
        primary["disease_group"] == "RA"
    ).astype(int)
})

save(
    design_frame,
    "RA_PsA_candidate_design_matrix.tsv"
)

print(design_frame.to_string(index=False))

print("Nominal design rank:", rank)
print("Nominal residual degrees of freedom:",
      len(primary)-rank)


print("\n===== 7. REVIEW POPULATION-SPECIFIC DESIGNS =====")

def boolean_column(series):

    values = series.astype(str).str.lower()

    require(
        values.isin(["true", "false"]).all(),
        "Invalid Boolean inventory"
    )

    return values == "true"


composition["eligible"] = boolean_column(
    composition["pseudobulk_minimum_review_pass"]
)

design_rows = []
membership_rows = []

for record in feasibility.itertuples():

    group = composition[
        (composition["arm"] == record.arm)
        & (composition["annotation"] == record.annotation)
        & composition["disease_group"].isin(["RA", "PsA"])
    ].copy()

    require(
        len(group) == 9,
        "Incomplete sample-population design"
    )

    eligible = group[group["eligible"]]

    n_ra = int(
        (eligible["disease_group"] == "RA").sum()
    )

    n_psa = int(
        (eligible["disease_group"] == "PsA").sum()
    )

    require(
        n_ra == record.RA_eligible_samples
        and n_psa == record.PsA_eligible_samples,
        "Historical eligibility differs"
    )

    n = len(eligible)

    if n:

        x = np.column_stack([
            np.ones(n),
            (eligible["disease_group"] == "RA").astype(int)
        ])

        local_rank = int(np.linalg.matrix_rank(x))

    else:
        local_rank = 0

    passes = (
        n_ra >= 3
        and n_psa >= 3
        and local_rank == 2
    )

    design_rows.append({
        "arm": record.arm,
        "annotation": record.annotation,
        "eligible_RA_samples": n_ra,
        "eligible_PsA_samples": n_psa,
        "eligible_samples": n,
        "design_columns": 2,
        "design_rank": local_rank,
        "nominal_residual_df": n-local_rank,
        "minimum_sample_review_pass": passes,
        "disease_coefficient_structurally_estimable":
            local_rank == 2,
        "candidate_primary_analysis": (
            record.arm == "B2"
            and record.annotation in {
                "Fibroblast", "Endothelial", "Myeloid"
            }
        ),
        "formal_inference_approved": False
    })

    for row in group.itertuples():

        membership_rows.append({
            "arm": record.arm,
            "annotation": record.annotation,
            "sample_accession": row.sample_accession,
            "disease_group": row.disease_group,
            "profiles": row.profiles,
            "expression_counts": row.expression_counts,
            "candidate_pseudobulk_eligible":
                bool(row.eligible)
        })

designs = pd.DataFrame(design_rows)

require(
    len(designs) == 85
    and int(designs["minimum_sample_review_pass"].sum())
        == 28
    and int(designs["candidate_primary_analysis"].sum())
        == 3,
    "Population-specific design inventory differs"
)

save(
    designs,
    "population_specific_design_review.tsv"
)

save(
    pd.DataFrame(membership_rows),
    "candidate_pseudobulk_design_memberships.tsv"
)

print(designs[
    designs["minimum_sample_review_pass"]
][[
    "arm",
    "annotation",
    "eligible_RA_samples",
    "eligible_PsA_samples",
    "design_rank",
    "nominal_residual_df"
]].to_string(index=False))


print("\n===== 8. DOCUMENT EXPLORATORY ANALYSIS PLAN =====")

plan = {
    "status": "candidate_plan_pending_approval",
    "analysis_nature": "exploratory_secondary_analysis",
    "biological_unit": "deposited_patient_associated_sample",
    "primary_candidate_contrast": "RA_minus_PsA",
    "candidate_primary_arm": "B2",
    "sensitivity_arms": [
        "A1", "A2", "A3", "B1", "B3", "B4"
    ],
    "primary_expression_candidates": [
        "Fibroblast", "Endothelial", "Myeloid"
    ],
    "secondary_population": "T_NK_lymphocyte",
    "abundance_testing_family":
        "eligible_broad_lineages_defined_before_formal_testing",
    "abundance_model": "pending_small_sample_model_review",
    "primary_expression_method": "edgeR_robust_QL",
    "expression_sensitivity_methods": [
        "DESeq2", "limma_voom"
    ],
    "expression_input": "raw_integer_pseudobulk_counts",
    "candidate_gene_filter": "edgeR_filterByExpr",
    "candidate_normalisation": "TMM",
    "multiple_testing": "BH_within_defined_testing_families",
    "HC_analysis": "descriptive_only",
    "clinical_adjustment": "pending_verified_covariates",
    "same_dataset_independent_validation": False,
    "causal_interpretation": False
}

write(
    RUN / "candidate_statistical_analysis_plan.json",
    plan
)


print("\n===== 9. FREEZE UPDATED DESIGN GATE =====")

gate = {
    "status": "documentary_replication_support_review_required",
    "RA_PsA_distinct_patient_documentary_support": True,
    "RA_PsA_accession_crosswalk_reconciled": True,
    "RA_PsA_nominal_patient_samples": 9,
    "RA_PsA_structurally_estimable": True,
    "HC_series_adjusted_contrasts_estimable": False,
    "HC_inventory_discrepancy_resolved": False,
    "clinical_donor_independence_verified": False,
    "clinical_covariates_verified": False,
    "population_specific_designs_reviewed": 85,
    "candidate_designs_passing_screen": 28,

    "raw_pseudobulk_construction_permitted":
        True,

    "formal_abundance_modelling_approved":
        False,

    "differential_expression_modelling_approved":
        False,

    "human_data_inference_approved":
        False,

    "outstanding_review": [
        "Accept or reject the published one-sample-per-patient assumption",
        "Review available clinical metadata without guessing missing covariates",
        "Approve exploratory population and contrast definitions",
        "Finalise abundance model and multiple-testing families",
        "Review raw-count pseudobulk quality"
    ]
}

write(RUN / "statistical_design_gate.json", gate)

print(json.dumps(gate, indent=2))


print("\n===== 10. FINAL RESEARCH INTEGRITY =====")

for path, expected in protected.items():
    require(
        sha(path) == expected,
        f"Protected source changed: {path}"
    )

guard()

write(
    RUN / "protected_input_checksums.json",
    {
        str(path.relative_to(ROOT)): digest
        for path, digest in protected.items()
    }
)

report = {
    "status":
        "real_synovial_statistical_design_review_ready",
    "audit_utc": datetime.now(timezone.utc).isoformat(),
    "published_commit": HEAD,
    "milestone": 5,
    "samples_reviewed": 14,
    "RA_PsA_patient_labelled_samples": 9,
    "public_documentary_sources": 4,
    "historical_clinical_checksums_verified":
        historical_checks,
    "accession_crosswalk_reconciled": True,
    "population_specific_designs": 85,
    "candidate_designs_passing_screen": 28,
    "candidate_primary_expression_designs": 3,
    "clinical_donor_independence_verified": False,
    "human_data_inference_approved": False,
    "formal_statistical_tests_performed": False,
    "raw_pseudobulk_counts_constructed": False,
    "protected_input_files": len(protected),
    "repository_unchanged": True,
    "git_commit_performed": False,
    "github_push_performed": False,
    "output_checksums": {
        str(path.relative_to(RUN)): sha(path)
        for path in sorted(RUN.rglob("*"))
        if path.is_file()
        and path.name not in {
            "execution.log", "validation.json"
        }
    }
}

write(RUN / "validation.json", report)

print("\n===== FINAL STATISTICAL DESIGN SUMMARY =====")

print(json.dumps({
    k: v for k, v in report.items()
    if k != "output_checksums"
}, indent=2))

print("\nCheckpoint:", RUN)

print("================================================")
print("STATISTICAL DESIGN REVIEW COMPLETED")
print("PUBLIC PATIENT-LEVEL EVIDENCE DOCUMENTED")
print("85 POPULATION-SPECIFIC DESIGNS REVIEWED")
print("NO FORMAL INFERENCE PERFORMED")
print("READY FOR RAW-COUNT PSEUDOBULK CONSTRUCTION")
print("================================================")

