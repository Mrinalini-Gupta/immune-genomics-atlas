import hashlib
import json
import subprocess
import sys
import time

from pathlib import Path
from datetime import datetime, timezone

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


ROOT = Path.cwd().resolve()
SCRATCH = ROOT / "scratch"
RUN = Path(sys.argv[1]).resolve()

ANN = SCRATCH / "real-synovial-biological-annotation-5VANZhLk"
NORM = SCRATCH / "real-synovial-atlas-normalisation-96Wqqw7Q"
SUB = SCRATCH / "real-synovial-subtype-interpretation-DbD4AlxE"

HEAD = "d5ea58003751d3cc5bc9e145f0b1cdbd21d5f122"

N3 = 190846
N4 = 127173

UNKNOWN = "Unresolved"
ABSENT = "Not_in_population"

MIN_PROFILES = 20
MIN_COUNTS = 10000

started = time.monotonic()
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


def write(path, value):
    Path(path).write_text(
        json.dumps(
            value, indent=2, sort_keys=True,
            allow_nan=False
        ) + "\n"
    )


def table(path):
    return pd.read_csv(
        path, sep="\t",
        keep_default_na=False
    )


def save(frame, name):
    frame.to_csv(RUN / name, sep="\t", index=False)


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


def checkpoint(folder, status):
    path = folder / "validation.json"

    report = read(path)

    require(
        report["status"] == status
        and report["published_commit"] == HEAD
        and not report.get(
            "human_data_inference_approved", False
        ),
        f"Unexpected checkpoint: {folder}"
    )

    protected[path] = sha(path)
    return report


def verified(folder, report, name):
    path = folder / name
    expected = report["output_checksums"][name]

    require(
        path.is_file()
        and path.resolve() == path
        and path.is_relative_to(folder)
        and sha(path) == expected,
        f"Protected input differs: {path}"
    )

    protected[path] = expected
    return path


guard()

require(
    RUN.is_relative_to(SCRATCH)
    and not (RUN / "validation.json").exists(),
    "Invalid output checkpoint"
)


print("\n===== 1. VERIFY ALL SOURCE POPULATIONS =====")

ae = checkpoint(
    ANN,
    "real_synovial_provisional_annotation_review_ready"
)

ne = checkpoint(
    NORM,
    "real_synovial_exploratory_atlas_review_ready"
)

se = checkpoint(
    SUB,
    "real_synovial_provisional_subtype_review_ready"
)

require(
    ae["S3_profiles"] == N3
    and ae["S4_profiles"] == N4
    and se["S4_profiles"] == N4
    and se["profiles_with_provisional_state_support"] == 22036
    and se["profiles_in_cross_lineage_review_communities"] == 19533
    and se["original_lineages_preserved"]
    and se["original_subclusters_preserved"],
    "Source population inventory differs"
)

ann = table(verified(
    ANN, ae,
    "individual_profile_annotation_evidence.tsv"
))

meta = table(verified(
    NORM, ne,
    "atlas_cell_metadata.tsv"
))

sub = table(verified(
    SUB, se,
    "individual_profile_subtype_evidence.tsv"
))

required_ann = {
    "atlas_row",
    "droplet_key",
    "sample_accession",
    "disease_group",
    "S4_no_retention",
    "broad_cluster_annotation",
    "strict_marker_supported_annotation",
    "profile_evidence_status"
}

required_meta = {
    "droplet_key",
    "sample_accession",
    "disease_group",
    "series",
    "total_expression_counts",
    "S4_no_retention"
}

required_sub = {
    "S4_atlas_row",
    "droplet_key",
    "sample_accession",
    "lineage",
    "subcluster_id",
    "review_tier",
    "provisional_profile_state",
    "joint_strict_lineage_state_support"
}

require(
    required_ann.issubset(ann.columns)
    and required_meta.issubset(meta.columns)
    and required_sub.issubset(sub.columns),
    "Required source columns unavailable"
)

require(
    len(ann) == len(meta) == N3
    and len(sub) == N4
    and ann["droplet_key"].is_unique
    and meta["droplet_key"].is_unique
    and sub["droplet_key"].is_unique,
    "Source profile identities differ"
)

ann = ann.sort_values(
    "atlas_row"
).reset_index(drop=True)

require(
    ann["atlas_row"].tolist()
        == list(range(1, N3+1)),
    "Original atlas row inventory differs"
)

meta = meta.set_index(
    "droplet_key"
).loc[
    ann["droplet_key"]
].reset_index()

for field in [
    "sample_accession",
    "disease_group",
    "S4_no_retention"
]:
    np.testing.assert_array_equal(
        ann[field].to_numpy(),
        meta[field].to_numpy()
    )

s4_flag = ann[
    "S4_no_retention"
].astype(int).to_numpy()

require(
    np.all(np.isin(s4_flag, [0, 1]))
    and s4_flag.sum() == N4,
    "S4 membership differs"
)

s4 = s4_flag == 1

sub = sub.sort_values(
    "S4_atlas_row"
).reset_index(drop=True)

require(
    sub["S4_atlas_row"].tolist()
        == list(range(1, N4+1))
    and sub["droplet_key"].tolist()
        == ann.loc[s4, "droplet_key"].tolist()
    and sub["lineage"].tolist()
        == ann.loc[s4, "broad_cluster_annotation"].tolist()
    and sub["sample_accession"].tolist()
        == ann.loc[s4, "sample_accession"].tolist(),
    "S4 subtype identity mapping differs"
)

counts = pd.to_numeric(
    meta["total_expression_counts"],
    errors="raise"
).to_numpy(dtype=np.int64)

require(
    np.all(counts > 0)
    and counts.sum() == 394153971
    and counts[s4].sum() == 318630951,
    "Verified expression count totals differ"
)

print("PASS: All 190,846 S3 profiles.")
print("PASS: All 127,173 S4 profiles.")
print("PASS: Exact sample and subtype correspondence.")
print("PASS: Original expression count totals conserved.")


print("\n===== 2. DEFINE ALTERNATIVE ANNOTATION POLICIES =====")

core_fields = [
    field for field in ann.columns
    if field.endswith("_positive")
]

require(
    len(core_fields) == 10,
    "Unexpected original marker panel inventory"
)

core_labels = np.array([
    field.removesuffix("_positive")
    for field in core_fields
])

positive = ann[
    core_fields
].astype(int).to_numpy()

require(
    np.all(np.isin(positive, [0, 1])),
    "Invalid original marker indicators"
)

n_positive = positive.sum(axis=1)

# Marker-only sensitivity:
# Assign a label only when exactly one of the
# ten broad lineage panels is positive.

unique = np.full(
    N3, UNKNOWN, dtype=object
)

one = n_positive == 1

unique[one] = core_labels[
    positive[one].argmax(axis=1)
]

broad = ann[
    "broad_cluster_annotation"
].astype(str).to_numpy()

strict = ann[
    "strict_marker_supported_annotation"
].astype(str).to_numpy()

strict_resolved = strict != UNKNOWN

require(
    strict_resolved.sum() == 116448
    and strict_resolved[s4].sum() == 73378,
    "Original strict annotation totals differ"
)

require(
    np.all(one[strict_resolved])
    and np.array_equal(
        strict[strict_resolved],
        unique[strict_resolved]
    )
    and np.array_equal(
        strict[strict_resolved],
        broad[strict_resolved]
    ),
    "Strict marker concordance rule differs"
)

cross = (
    sub["review_tier"].to_numpy()
    == "cross_lineage_review_required"
)

require(
    cross.sum() == 19533,
    "Cross-lineage review population differs"
)

masked = broad[s4].copy()

masked[cross] = UNKNOWN

subtype = sub[
    "provisional_profile_state"
].astype(str).to_numpy().astype(object)

subtype[
    subtype == "Unresolved_at_subtype_level"
] = UNKNOWN

supported = subtype != UNKNOWN

require(
    supported.sum() == 22036
    and (
        sub.loc[
            supported,
            "joint_strict_lineage_state_support"
        ].astype(int) == 1
    ).all()
    and (
        sub.loc[supported, "review_tier"]
        == "provisional_state_supported"
    ).all(),
    "Direct subtype support inventory differs"
)

all_s3 = np.ones(N3, dtype=bool)

arms = {
    "A1": (all_s3, broad),
    "A2": (all_s3, strict),
    "A3": (all_s3, unique),
    "B1": (s4, broad[s4]),
    "B2": (s4, strict[s4]),
    "B3": (s4, unique[s4]),
    "B4": (s4, masked),
    "B5": (s4, subtype)
}

descriptions = {
    "A1": "S3_inherited_broad_lineage",
    "A2": "S3_strict_marker_concordance",
    "A3": "S3_unique_positive_marker_panel",
    "B1": "S4_inherited_broad_lineage",
    "B2": "S4_strict_marker_concordance",
    "B3": "S4_unique_positive_marker_panel",
    "B4": "S4_cross_lineage_communities_masked",
    "B5": "S4_direct_provisional_subtype"
}

broad_categories = sorted(
    set(core_labels.tolist() + [UNKNOWN])
)

subtype_categories = sorted(
    set(subtype.tolist())
)

for arm, (mask, labels) in arms.items():
    require(
        int(mask.sum()) == len(labels),
        f"Population size differs: {arm}"
    )

    permitted = (
        subtype_categories
        if arm == "B5"
        else broad_categories
    )

    require(
        set(labels).issubset(permitted),
        f"Unexpected population labels: {arm}"
    )

write(
    RUN / "configuration.json",
    {
        "source_program_sha256": sha(Path(__file__)),
        "analytical_arms": descriptions,
        "unresolved_retained_in_denominator": True,
        "unique_marker_rule": "exactly_one_positive_core_panel",
        "cross_lineage_masking": "entire_flagged_community_to_unresolved",
        "minimum_pseudobulk_profiles": MIN_PROFILES,
        "minimum_pseudobulk_expression_counts": MIN_COUNTS,
        "minimum_samples_per_group_review": 3,
        "inference_performed": False,
        "population_approval": False
    }
)

print("PASS: All eight sensitivity representations defined.")


print("\n===== 3. PRESERVE PROFILE-LEVEL MEMBERSHIPS =====")

profiles = pd.DataFrame({
    "atlas_row": ann["atlas_row"],
    "droplet_key": ann["droplet_key"],
    "sample_accession": ann["sample_accession"],
    "disease_group": ann["disease_group"],
    "series": meta["series"],
    "S4_no_retention": s4_flag,
    "total_expression_counts": counts,
    "positive_lineage_panels": n_positive,
    "original_annotation_status":
        ann["profile_evidence_status"]
})

profiles["S4_subcluster_id"] = ABSENT
profiles["S4_subtype_review_tier"] = ABSENT

profiles.loc[
    s4, "S4_subcluster_id"
] = sub["subcluster_id"].to_numpy()

profiles.loc[
    s4, "S4_subtype_review_tier"
] = sub["review_tier"].to_numpy()

for arm, (mask, labels) in arms.items():

    values = np.full(
        N3, ABSENT, dtype=object
    )

    values[mask] = labels

    profiles[arm] = values

profiles.to_csv(
    RUN / "analytical_population_memberships.tsv.gz",
    sep="\t",
    index=False,
    compression="gzip"
)

require(
    (profiles["B4"] != ABSENT).sum() == N4
    and (profiles["B5"] == UNKNOWN).sum() == 105137,
    "Sensitivity membership reconciliation failed"
)


print("\n===== 4. SAMPLE-LEVEL COMPOSITION AND FEASIBILITY =====")

sample_inventory = profiles[[
    "sample_accession",
    "disease_group",
    "series"
]].drop_duplicates()

require(
    len(sample_inventory) == 14
    and sample_inventory["sample_accession"].is_unique
    and set(sample_inventory["disease_group"])
        == {"RA", "PsA", "HC"},
    "Sample inventory differs"
)

sample_inventory = sample_inventory.sort_values(
    "sample_accession"
).reset_index(drop=True)

save(sample_inventory, "sample_inventory.tsv")

composition_rows = []
arm_rows = []

for arm, (mask, labels) in arms.items():

    local = profiles.loc[
        mask,
        [
            "sample_accession",
            "total_expression_counts"
        ]
    ].copy()

    local["annotation"] = labels

    categories = (
        subtype_categories
        if arm == "B5"
        else broad_categories
    )

    arm_rows.append({
        "arm": arm,
        "description": descriptions[arm],
        "profiles": len(local),
        "expression_counts": int(
            local["total_expression_counts"].sum()
        ),
        "resolved_profiles": int(
            (labels != UNKNOWN).sum()
        ),
        "unresolved_profiles": int(
            (labels == UNKNOWN).sum()
        ),
        "resolved_fraction": float(
            (labels != UNKNOWN).mean()
        ),
        "samples": local["sample_accession"].nunique()
    })

    for sample in sample_inventory.itertuples():

        group = local[
            local["sample_accession"]
            == sample.sample_accession
        ]

        denominator = len(group)

        require(
            denominator > 0,
            f"Empty sample population: {arm}"
        )

        total_counts = int(
            group["total_expression_counts"].sum()
        )

        aggregate = group.groupby(
            "annotation"
        ).agg(
            profiles=("annotation", "size"),
            expression_counts=(
                "total_expression_counts", "sum"
            )
        ).reindex(
            categories, fill_value=0
        )

        require(
            aggregate["profiles"].sum()
                == denominator
            and aggregate["expression_counts"].sum()
                == total_counts,
            "Sample composition conservation failed"
        )

        for label, row in aggregate.iterrows():

            n = int(row["profiles"])
            c = int(row["expression_counts"])

            composition_rows.append({
                "arm": arm,
                "sample_accession":
                    sample.sample_accession,
                "disease_group": sample.disease_group,
                "series": sample.series,
                "annotation": label,
                "profiles": n,
                "sample_population_profiles":
                    denominator,
                "within_sample_fraction":
                    n/denominator,
                "expression_counts": c,
                "sample_population_expression_counts":
                    total_counts,
                "pseudobulk_nonzero": bool(
                    n > 0 and c > 0
                ),
                "pseudobulk_minimum_review_pass": bool(
                    label != UNKNOWN
                    and n >= MIN_PROFILES
                    and c >= MIN_COUNTS
                )
            })

composition = pd.DataFrame(composition_rows)
arm_summary = pd.DataFrame(arm_rows)

save(
    composition,
    "sample_population_composition.tsv"
)

save(
    arm_summary,
    "analytical_arm_summary.tsv"
)

totals = composition.groupby(
    ["arm", "sample_accession"]
)["within_sample_fraction"].sum()

np.testing.assert_allclose(
    totals.to_numpy(),
    np.ones(len(totals)),
    atol=1e-12
)

print(arm_summary.to_string(index=False))


print("\n===== 5. QUANTIFY ANNOTATION SENSITIVITY =====")

pairs = [
    ("A1", "A2"),
    ("A1", "A3"),
    ("A2", "A3"),
    ("B1", "B2"),
    ("B1", "B3"),
    ("B1", "B4"),
    ("B2", "B3"),
    ("A1", "B1"),
    ("A2", "B2"),
    ("A3", "B3")
]

difference_rows = []

for arm_a, arm_b in pairs:

    left = composition[
        composition["arm"] == arm_a
    ]

    right = composition[
        composition["arm"] == arm_b
    ]

    paired = left.merge(
        right,
        on=["sample_accession", "annotation"],
        suffixes=("_A", "_B"),
        validate="one_to_one"
    )

    require(
        len(paired) == 14*len(broad_categories),
        "Incomplete composition comparison"
    )

    for r in paired.itertuples():

        difference_rows.append({
            "arm_A": arm_a,
            "arm_B": arm_b,
            "sample_accession": r.sample_accession,
            "annotation": r.annotation,
            "fraction_A": r.within_sample_fraction_A,
            "fraction_B": r.within_sample_fraction_B,
            "difference_B_minus_A":
                r.within_sample_fraction_B
                - r.within_sample_fraction_A
        })

differences = pd.DataFrame(difference_rows)

save(
    differences,
    "paired_sample_composition_differences.tsv"
)

variation = differences.assign(
    absolute_difference=(
        differences["difference_B_minus_A"].abs()
    )
).groupby(
    ["arm_A", "arm_B", "sample_accession"],
    as_index=False
)["absolute_difference"].sum()

variation["total_variation_distance"] = (
    variation["absolute_difference"]/2
)

require(
    variation["total_variation_distance"].between(
        0, 1+1e-12
    ).all(),
    "Invalid composition distance"
)

save(
    variation,
    "sample_composition_total_variation.tsv"
)

sensitivity = variation.groupby(
    ["arm_A", "arm_B"],
    as_index=False
).agg(
    mean_sample_total_variation=(
        "total_variation_distance", "mean"
    ),
    maximum_sample_total_variation=(
        "total_variation_distance", "max"
    )
)

save(
    sensitivity,
    "equal_sample_composition_sensitivity.tsv"
)

print(sensitivity.to_string(index=False))


print("\n===== 6. DESCRIPTIVE GROUP INVENTORY =====")

# Samples receive equal weight.
# No hypothesis tests or confidence intervals.

group_summary = composition.groupby(
    ["arm", "annotation", "disease_group"],
    as_index=False
).agg(
    samples=("sample_accession", "nunique"),
    pooled_profiles=("profiles", "sum"),
    mean_sample_fraction=(
        "within_sample_fraction", "mean"
    ),
    median_sample_fraction=(
        "within_sample_fraction", "median"
    ),
    samples_with_nonzero_profiles=(
        "pseudobulk_nonzero", "sum"
    ),
    samples_passing_pseudobulk_review=(
        "pseudobulk_minimum_review_pass", "sum"
    )
)

save(
    group_summary,
    "descriptive_group_population_inventory.tsv"
)


print("\n===== 7. PSEUDOBULK FEASIBILITY BY POPULATION =====")

eligibility_rows = []

for (arm, label), group in composition.groupby(
    ["arm", "annotation"]
):

    if label == UNKNOWN:
        continue

    row = {
        "arm": arm,
        "annotation": label
    }

    for disease in ["RA", "PsA", "HC"]:

        local = group[
            group["disease_group"] == disease
        ]

        row[disease + "_samples"] = len(local)

        row[disease + "_nonzero_samples"] = int(
            local["pseudobulk_nonzero"].sum()
        )

        row[disease + "_eligible_samples"] = int(
            local[
                "pseudobulk_minimum_review_pass"
            ].sum()
        )

        row[disease + "_profiles"] = int(
            local["profiles"].sum()
        )

    row["RA_vs_PsA_minimum_sample_review"] = bool(
        row["RA_eligible_samples"] >= 3
        and row["PsA_eligible_samples"] >= 3
    )

    row["donor_independence_verified"] = False
    row["inferential_analysis_approved"] = False

    eligibility_rows.append(row)

eligibility = pd.DataFrame(eligibility_rows)

save(
    eligibility,
    "pseudobulk_population_feasibility.tsv"
)

print(
    eligibility[
        eligibility["RA_vs_PsA_minimum_sample_review"]
    ][[
        "arm",
        "annotation",
        "RA_eligible_samples",
        "PsA_eligible_samples",
        "HC_eligible_samples"
    ]].to_string(index=False)
)


print("\n===== 8. REVIEW DESIGN ESTIMABILITY =====")

# Confirm structural confounding using the
# deposited sample and series metadata.

disease = sample_inventory["disease_group"]
series = sample_inventory["series"]

require(
    disease.value_counts().to_dict()
        == {"PsA": 5, "HC": 5, "RA": 4}
    and series.nunique() == 2,
    "Unexpected cohort design"
)

design = np.column_stack([
    np.ones(14),
    (disease == "RA").astype(int),
    (disease == "PsA").astype(int),
    (series == sorted(series.unique())[1]).astype(int)
])

combined_rank = int(
    np.linalg.matrix_rank(design)
)

primary = disease.isin(["RA", "PsA"])

primary_design = np.column_stack([
    np.ones(int(primary.sum())),
    (disease[primary] == "RA").astype(int)
])

primary_rank = int(
    np.linalg.matrix_rank(primary_design)
)

require(
    combined_rank == 3
    and primary_rank == 2
    and primary.sum() == 9
    and series[primary].nunique() == 1,
    "Unexpected design estimability"
)

design_review = {
    "combined_samples": 14,
    "combined_design_columns": 4,
    "combined_design_rank": combined_rank,
    "combined_full_rank": False,
    "RA_PsA_samples": 9,
    "RA_PsA_design_columns": 2,
    "RA_PsA_design_rank": primary_rank,
    "RA_PsA_nominal_residual_df":
        int(primary.sum())-primary_rank,
    "RA_PsA_disease_coefficient_estimable": True,
    "HC_contrasts_adjusted_for_series_estimable": False,
    "donor_independence_verified": False,
    "clinical_covariates_verified": False,
    "inferential_analysis_approved": False
}

write(
    RUN / "design_estimability_review.json",
    design_review
)

print(json.dumps(design_review, indent=2))


print("\n===== 9. GENERATE COMPARATIVE FIGURES =====")

unknown = composition[
    composition["annotation"] == UNKNOWN
].pivot(
    index="sample_accession",
    columns="arm",
    values="within_sample_fraction"
).reindex(columns=list(arms))

fig, ax = plt.subplots(figsize=(10, 8))

image = ax.imshow(
    unknown.to_numpy(),
    aspect="auto",
    cmap="viridis",
    vmin=0,
    vmax=1
)

ax.set_xticks(
    range(len(unknown.columns)),
    unknown.columns
)

ax.set_yticks(
    range(len(unknown.index)),
    unknown.index
)

ax.set_xlabel("Analytical population")
ax.set_title("Annotation uncertainty across samples")

fig.colorbar(
    image, ax=ax,
    label="Unresolved profile fraction"
)

fig.tight_layout()

fig.savefig(
    RUN/"figures"/"sample_annotation_uncertainty.png",
    dpi=200
)

plt.close(fig)

fig, ax = plt.subplots(figsize=(10, 6))

ax.bar(
    arm_summary["arm"],
    arm_summary["resolved_fraction"]
)

ax.set_ylim(0, 1)
ax.set_ylabel("Resolved profile fraction")
ax.set_xlabel("Analytical population")
ax.set_title("Sensitivity of annotation coverage")

fig.tight_layout()

fig.savefig(
    RUN/"figures"/"annotation_coverage_by_arm.png",
    dpi=200
)

plt.close(fig)


print("\n===== 10. FINAL RESEARCH INTEGRITY =====")

require(
    len(arm_summary) == 8
    and len(variation) == 140
    and (arm_summary["samples"] == 14).all(),
    "Incomplete analytical comparison"
)

for path, expected in protected.items():

    require(
        sha(path) == expected,
        f"Protected input changed: {path}"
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
        "real_synovial_analytical_population_review_ready",

    "audit_utc":
        datetime.now(timezone.utc).isoformat(),

    "published_commit": HEAD,
    "milestone": 5,
    "analytical_arms": 8,
    "samples_processed": 14,
    "S3_profiles": N3,
    "S4_profiles": N4,

    "S3_strict_resolved_profiles": 116448,
    "S4_strict_resolved_profiles": 73378,

    "S3_unique_marker_resolved_profiles":
        int(one.sum()),

    "S4_unique_marker_resolved_profiles":
        int(one[s4].sum()),

    "S4_direct_subtype_supported_profiles": 22036,

    "S4_cross_lineage_masked_profiles": 19533,

    "sample_composition_records":
        len(composition),

    "paired_composition_difference_records":
        len(differences),

    "sample_total_variation_records":
        len(variation),

    "pseudobulk_feasibility_records":
        len(eligibility),

    "arm_annotation_pairs_passing_RA_PsA_sample_review":
        int(
            eligibility[
                "RA_vs_PsA_minimum_sample_review"
            ].sum()
        ),

    "combined_design_rank": combined_rank,
    "RA_PsA_design_rank": primary_rank,
    "scientific_figures_generated": 2,
    "protected_input_files": len(protected),

    "unresolved_profiles_retained_in_all_denominators": True,
    "original_atlases_preserved": True,
    "original_annotations_preserved": True,
    "automatic_lineage_reassignment_performed": False,

    "pseudobulk_counts_constructed": False,
    "differential_abundance_performed": False,
    "differential_expression_performed": False,
    "final_biological_cell_set_approved": False,
    "clinical_donor_independence_verified": False,
    "human_data_inference_approved": False,
    "human_data_uploaded_to_github": False,

    "repository_unchanged": True,
    "git_commit_performed": False,
    "github_push_performed": False,

    "elapsed_seconds":
        round(time.monotonic()-started, 3),

    "output_checksums": {
        str(path.relative_to(RUN)): sha(path)
        for path in sorted(RUN.rglob("*"))
        if path.is_file()
        and path.name not in {
            "execution.log", "validation.json"
        }
        and "matplotlib_cache" not in
            path.relative_to(RUN).parts
    }
}

write(
    RUN/"validation.json",
    report
)

print("\n===== FINAL ANALYTICAL POPULATION SUMMARY =====")

print(json.dumps({
    k: v for k, v in report.items()
    if k != "output_checksums"
}, indent=2))

print("\nCheckpoint:", RUN)
print("ANALYTICAL POPULATION EVALUATION COMPLETED")
print("ALL EIGHT SENSITIVITY REPRESENTATIONS PRESERVED")
print("UNRESOLVED PROFILES RETAINED")
print("NO DISEASE-LEVEL INFERENCE PERFORMED")
print("READY FOR STATISTICAL DESIGN REVIEW")

