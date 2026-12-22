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

SOURCE, RUN = [
    Path(p).resolve() for p in sys.argv[1:3]
]

HEAD = "d5ea58003751d3cc5bc9e145f0b1cdbd21d5f122"

ARMS = [
    "A1", "A2", "A3",
    "B1", "B2", "B3", "B4", "B5"
]

BROAD_ARMS = ARMS[:-1]

PRIMARY_LINEAGES = [
    "Fibroblast",
    "Endothelial",
    "Myeloid"
]

UNKNOWN = "Unresolved"
ABSENT = "Not_in_population"

started = time.monotonic()
protected = {}


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def sha(path):
    h = hashlib.sha256()

    with Path(path).open("rb") as stream:
        for block in iter(
            lambda: stream.read(4194304), b""
        ):
            h.update(block)

    return h.hexdigest()


def read(path):
    return json.loads(Path(path).read_text())


def write(path, value):
    Path(path).write_text(
        json.dumps(
            value,
            indent=2,
            sort_keys=True,
            allow_nan=False
        ) + "\n"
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


guard()

require(
    RUN.is_relative_to(ROOT / "scratch")
    and not (RUN / "validation.json").exists(),
    "Invalid output checkpoint"
)


print("\n===== 1. VERIFY UPSTREAM ANALYTICAL POPULATIONS =====")

manifest_path = SOURCE / "validation.json"

evidence = read(manifest_path)

require(
    evidence["status"]
        == "real_synovial_analytical_population_review_ready"
    and evidence["published_commit"] == HEAD
    and evidence["analytical_arms"] == 8
    and evidence["samples_processed"] == 14
    and evidence["S3_profiles"] == 190846
    and evidence["S4_profiles"] == 127173
    and evidence["sample_composition_records"] == 1302
    and evidence["unresolved_profiles_retained_in_all_denominators"]
    and not evidence["human_data_inference_approved"]
    and not evidence["clinical_donor_independence_verified"],
    "Unexpected analytical checkpoint"
)

protected[manifest_path] = sha(manifest_path)


def verified(name):

    path = SOURCE / name

    expected = evidence["output_checksums"][name]

    require(
        path.is_file()
        and path.resolve() == path
        and path.is_relative_to(SOURCE)
        and sha(path) == expected,
        f"Source checksum differs: {name}"
    )

    protected[path] = expected
    return path


composition = pd.read_csv(
    verified("sample_population_composition.tsv"),
    sep="\t",
    keep_default_na=False
)

profiles = pd.read_csv(
    verified("analytical_population_memberships.tsv.gz"),
    sep="\t",
    keep_default_na=False
)

inventory = pd.read_csv(
    verified("sample_inventory.tsv"),
    sep="\t",
    keep_default_na=False
)

design = read(
    verified("design_estimability_review.json")
)

feasibility = pd.read_csv(
    verified("pseudobulk_population_feasibility.tsv"),
    sep="\t"
)

require(
    len(composition) == 1302
    and len(profiles) == 190846
    and profiles["droplet_key"].is_unique
    and len(inventory) == 14
    and inventory["sample_accession"].is_unique
    and set(composition["arm"]) == set(ARMS),
    "Source population dimensions differ"
)

require(
    inventory["disease_group"].value_counts().to_dict()
        == {"PsA": 5, "HC": 5, "RA": 4}
    and design["RA_PsA_design_rank"] == 2
    and design["combined_design_rank"] == 3
    and not design["donor_independence_verified"]
    and not design["inferential_analysis_approved"],
    "Current statistical design differs"
)

print("PASS: All source files verified.")
print("PASS: Inferential analysis remains blocked.")


print("\n===== 2. INDEPENDENTLY RECONCILE SAMPLE COUNTS =====")

require(
    not composition.duplicated(
        ["arm", "sample_accession", "annotation"]
    ).any(),
    "Duplicate composition records"
)

for arm in ARMS:

    expected_n = 190846 if arm.startswith("A") else 127173

    local = profiles.loc[
        profiles[arm] != ABSENT,
        ["sample_accession", arm, "total_expression_counts"]
    ].copy()

    local = local.rename(columns={arm: "annotation"})

    require(
        len(local) == expected_n,
        f"Population membership differs: {arm}"
    )

    reconstructed = local.groupby(
        ["sample_accession", "annotation"]
    ).agg(
        reconstructed_profiles=("annotation", "size"),
        reconstructed_counts=("total_expression_counts", "sum")
    )

    original = composition[
        composition["arm"] == arm
    ].copy()

    original = original.set_index(
        ["sample_accession", "annotation"]
    )

    require(
        reconstructed.index.isin(original.index).all(),
        f"Missing observed annotation: {arm}"
    )

    reconstructed = reconstructed.reindex(
        original.index, fill_value=0
    )

    np.testing.assert_array_equal(
        reconstructed["reconstructed_profiles"],
        original["profiles"]
    )

    np.testing.assert_array_equal(
        reconstructed["reconstructed_counts"],
        original["expression_counts"]
    )

    denominator = original.groupby(
        level="sample_accession"
    )["profiles"].transform("sum")

    np.testing.assert_array_equal(
        denominator,
        original["sample_population_profiles"]
    )

    np.testing.assert_allclose(
        original["profiles"] / denominator,
        original["within_sample_fraction"],
        rtol=0,
        atol=1e-12
    )

    print(
        f"PASS: {arm} | "
        f"{len(local)} profiles | "
        f"{len(original)} composition records"
    )

for _, frame in composition.groupby(
    ["arm", "sample_accession"]
):

    require(
        abs(frame["within_sample_fraction"].sum()-1) < 1e-12,
        "Sample composition does not sum to one"
    )

del profiles

sample_map = inventory.set_index(
    "sample_accession"
)["disease_group"]

require(
    composition["sample_accession"].map(sample_map).tolist()
        == composition["disease_group"].tolist(),
    "Sample disease labels differ"
)

print("PASS: All 1,302 composition records reconstructed.")


print("\n===== 3. FREEZE DESCRIPTIVE ANALYSIS SETTINGS =====")

config = {
    "source_program_sha256": sha(Path(__file__)),
    "source_checkpoint": str(SOURCE),
    "analytical_arms": ARMS,
    "primary_descriptive_contrast": "RA_minus_PsA",
    "sample_weighting": "equal",
    "descriptive_effect": "mean_proportion_difference",
    "effect_unit": "percentage_points",
    "leave_one_sample_out": True,
    "unresolved_retained_in_denominator": True,
    "zero_abundance_samples_retained": True,
    "direction_tolerance_percentage_points": 1e-8,
    "review_effect_threshold_percentage_points": 1.0,
    "primary_candidate_lineages": PRIMARY_LINEAGES,
    "HC_role": "descriptive_inventory_only",
    "donor_independence_verified": False,
    "inferential_analysis_approved": False
}

write(RUN / "configuration.json", config)


def difference(ra, psa):

    require(
        len(ra) > 0 and len(psa) > 0,
        "Empty descriptive comparison group"
    )

    return float(
        100 * (np.mean(ra)-np.mean(psa))
    )


def direction(value):

    if value > 1e-8:
        return 1

    if value < -1e-8:
        return -1

    return 0


# Numerical fixture with known effect size.

require(
    abs(
        difference(
            np.array([.2, .4]),
            np.array([.1, .1])
        ) - 20
    ) < 1e-10,
    "Effect-size fixture failed"
)

require(
    direction(0) == 0
    and direction(2) == 1
    and direction(-2) == -1,
    "Direction fixture failed"
)

print("PASS: Numerical effect-size fixtures.")


print("\n===== 4. CALCULATE SAMPLE-LEVEL ABUNDANCE EFFECTS =====")

effects = []
leave_one_out = []

for (arm, label), group in composition.groupby(
    ["arm", "annotation"], sort=True
):

    ra = group[
        group["disease_group"] == "RA"
    ].copy()

    psa = group[
        group["disease_group"] == "PsA"
    ].copy()

    hc = group[
        group["disease_group"] == "HC"
    ].copy()

    require(
        len(ra) == 4
        and len(psa) == 5
        and len(hc) == 5,
        "Incomplete group composition"
    )

    r = ra["within_sample_fraction"].to_numpy(dtype=float)
    p = psa["within_sample_fraction"].to_numpy(dtype=float)
    h = hc["within_sample_fraction"].to_numpy(dtype=float)

    require(
        np.all(np.isfinite(np.r_[r, p, h]))
        and np.all(np.r_[r, p, h] >= 0)
        and np.all(np.r_[r, p, h] <= 1),
        "Invalid abundance fractions"
    )

    delta = difference(r, p)

    loo_values = []

    primary = pd.concat(
        [ra, psa], ignore_index=True
    )

    for sample in primary["sample_accession"]:

        retained = primary[
            primary["sample_accession"] != sample
        ]

        rr = retained.loc[
            retained["disease_group"] == "RA",
            "within_sample_fraction"
        ].to_numpy(dtype=float)

        pp = retained.loc[
            retained["disease_group"] == "PsA",
            "within_sample_fraction"
        ].to_numpy(dtype=float)

        loo_delta = difference(rr, pp)

        loo_values.append(loo_delta)

        omitted_group = primary.loc[
            primary["sample_accession"] == sample,
            "disease_group"
        ].iloc[0]

        leave_one_out.append({
            "arm": arm,
            "annotation": label,
            "omitted_sample": sample,
            "omitted_sample_group": omitted_group,
            "remaining_RA_samples": len(rr),
            "remaining_PsA_samples": len(pp),
            "full_difference_pp": delta,
            "leave_one_out_difference_pp": loo_delta,
            "change_from_full_effect_pp": loo_delta-delta,
            "direction_preserved":
                direction(delta) == direction(loo_delta)
        })

    loo_values = np.asarray(loo_values)

    effects.append({
        "arm": arm,
        "annotation": label,

        "RA_samples": len(r),
        "PsA_samples": len(p),
        "HC_samples": len(h),

        "RA_mean_fraction": float(r.mean()),
        "PsA_mean_fraction": float(p.mean()),
        "HC_mean_fraction_descriptive": float(h.mean()),

        "RA_median_fraction": float(np.median(r)),
        "PsA_median_fraction": float(np.median(p)),

        "RA_nonzero_samples": int((r > 0).sum()),
        "PsA_nonzero_samples": int((p > 0).sum()),

        "RA_minus_PsA_difference_pp": delta,

        "direction": (
            "RA_higher" if direction(delta) == 1
            else "PsA_higher" if direction(delta) == -1
            else "equal"
        ),

        "absolute_difference_pp": abs(delta),

        "leave_one_out_minimum_pp":
            float(loo_values.min()),

        "leave_one_out_maximum_pp":
            float(loo_values.max()),

        "leave_one_out_range_pp":
            float(np.ptp(loo_values)),

        "maximum_omission_change_pp":
            float(np.max(np.abs(loo_values-delta))),

        "leave_one_out_direction_preserved":
            bool(
                direction(delta) != 0
                and all(
                    direction(x) == direction(delta)
                    for x in loo_values
                )
            ),

        "descriptive_effect_above_1pp":
            bool(abs(delta) >= 1.0),

        "inferential_analysis_approved": False
    })

effects = pd.DataFrame(effects)
loo = pd.DataFrame(leave_one_out)

require(
    len(effects) == 93
    and len(loo) == 837,
    "Unexpected abundance comparison inventory"
)

# Compositional differences must sum to zero
# when unresolved profiles are retained.

arm_effect_sums = effects.groupby(
    "arm"
)["RA_minus_PsA_difference_pp"].sum()

np.testing.assert_allclose(
    arm_effect_sums,
    0,
    rtol=0,
    atol=1e-10
)

omission_sums = loo.groupby(
    ["arm", "omitted_sample"]
)["leave_one_out_difference_pp"].sum()

np.testing.assert_allclose(
    omission_sums,
    0,
    rtol=0,
    atol=1e-10
)

save(effects, "descriptive_abundance_effects.tsv")
save(loo, "leave_one_sample_out_effects.tsv")

print("PASS: All 93 arm-category effects.")
print("PASS: All 837 leave-one-out effects.")
print("PASS: Compositional effect conservation.")


print("\n===== 5. COMPARE ANNOTATION-POLICY SENSITIVITY =====")

broad = effects[
    effects["arm"].isin(BROAD_ARMS)
]

robustness_rows = []

for label, frame in broad.groupby("annotation"):

    frame = frame.set_index(
        "arm"
    ).loc[BROAD_ARMS].reset_index()

    values = frame[
        "RA_minus_PsA_difference_pp"
    ].to_numpy()

    signs = np.array([
        direction(x) for x in values
    ])

    direction_agreement = bool(
        np.all(signs == 1)
        or np.all(signs == -1)
    )

    all_loo_stable = bool(
        frame[
            "leave_one_out_direction_preserved"
        ].all()
    )

    robustness_rows.append({
        "annotation": label,
        "analytical_arms": len(frame),

        "arms_RA_higher":
            int((signs == 1).sum()),

        "arms_PsA_higher":
            int((signs == -1).sum()),

        "arms_equal":
            int((signs == 0).sum()),

        "minimum_effect_pp": float(values.min()),
        "maximum_effect_pp": float(values.max()),
        "median_effect_pp": float(np.median(values)),
        "effect_range_pp": float(np.ptp(values)),

        "minimum_absolute_effect_pp":
            float(np.min(np.abs(values))),

        "direction_consistent_across_all_arms":
            direction_agreement,

        "all_arms_leave_one_out_direction_stable":
            all_loo_stable,

        "descriptive_robustness_review_pass": bool(
            direction_agreement
            and all_loo_stable
            and np.min(np.abs(values)) >= 1.0
        ),

        "primary_transcriptomic_candidate":
            label in PRIMARY_LINEAGES,

        "validated_disease_association": False
    })

robustness = pd.DataFrame(robustness_rows)

require(
    len(robustness) == 11,
    "Incomplete broad-lineage robustness review"
)

save(
    robustness,
    "cross_arm_abundance_robustness.tsv"
)

print(robustness.to_string(index=False))


print("\n===== 6. REVIEW PRIMARY LINEAGE CANDIDATES =====")

primary = effects[
    effects["arm"].isin(BROAD_ARMS)
    & effects["annotation"].isin(PRIMARY_LINEAGES)
].copy()

primary = primary.merge(
    feasibility[[
        "arm",
        "annotation",
        "RA_eligible_samples",
        "PsA_eligible_samples",
        "RA_vs_PsA_minimum_sample_review"
    ]],
    on=["arm", "annotation"],
    how="left",
    validate="one_to_one"
)

require(
    len(primary) == 21
    and primary[
        "RA_vs_PsA_minimum_sample_review"
    ].eq(True).all(),
    "Primary candidate feasibility differs"
)

save(
    primary,
    "primary_lineage_abundance_review.tsv"
)

print(primary[[
    "arm",
    "annotation",
    "RA_minus_PsA_difference_pp",
    "leave_one_out_minimum_pp",
    "leave_one_out_maximum_pp",
    "leave_one_out_direction_preserved"
]].to_string(index=False))

save(
    effects[effects["arm"] == "B5"],
    "provisional_subtype_abundance_review.tsv"
)


print("\n===== 7. GENERATE SCIENTIFIC FIGURES =====")

# Figure 1: annotation sensitivity of effect sizes.

matrix = broad.pivot(
    index="annotation",
    columns="arm",
    values="RA_minus_PsA_difference_pp"
).reindex(columns=BROAD_ARMS)

maximum = max(
    1.0,
    float(np.abs(matrix.to_numpy()).max())
)

fig, ax = plt.subplots(figsize=(11, 8))

image = ax.imshow(
    matrix.to_numpy(),
    cmap="RdBu_r",
    aspect="auto",
    vmin=-maximum,
    vmax=maximum
)

ax.set_xticks(
    range(len(matrix.columns)),
    matrix.columns
)

ax.set_yticks(
    range(len(matrix.index)),
    matrix.index
)

for i in range(len(matrix.index)):
    for j in range(len(matrix.columns)):

        value = matrix.iloc[i, j]

        ax.text(
            j, i, f"{value:.1f}",
            ha="center",
            va="center",
            fontsize=8,
            color=(
                "white"
                if abs(value) > maximum*.55
                else "black"
            )
        )

ax.set_title(
    "Descriptive RA minus PsA abundance differences"
)

fig.colorbar(
    image, ax=ax,
    label="Percentage-point difference"
)

fig.tight_layout()

fig.savefig(
    RUN/"figures"/"abundance_effect_sensitivity.png",
    dpi=200
)

plt.close(fig)


# Figure 2: leave-one-out ranges.
# These ranges are NOT confidence intervals.

fig, axes = plt.subplots(
    len(PRIMARY_LINEAGES),
    1,
    figsize=(11, 12),
    sharex=True
)

for ax, lineage in zip(axes, PRIMARY_LINEAGES):

    frame = primary[
        primary["annotation"] == lineage
    ].set_index("arm").loc[BROAD_ARMS]

    y = np.arange(len(frame))

    ax.hlines(
        y,
        frame["leave_one_out_minimum_pp"],
        frame["leave_one_out_maximum_pp"],
        linewidth=2
    )

    ax.scatter(
        frame["RA_minus_PsA_difference_pp"],
        y,
        marker="o",
        zorder=3,
        label="Full-sample difference"
    )

    ax.axvline(
        0, linestyle="--", color="grey"
    )

    ax.set_yticks(y, frame.index)
    ax.invert_yaxis()
    ax.set_title(lineage)

axes[-1].set_xlabel(
    "RA minus PsA difference (percentage points)"
)

fig.suptitle(
    "Leave-one-sample-out sensitivity ranges\n"
    "Descriptive ranges, not confidence intervals"
)

fig.tight_layout()

fig.savefig(
    RUN/"figures"/"primary_lineage_omission_sensitivity.png",
    dpi=200
)

plt.close(fig)


# Figure 3: original sample-level observations.

fig, axes = plt.subplots(
    1, 3,
    figsize=(13, 5),
    sharey=False
)

for ax, lineage in zip(axes, PRIMARY_LINEAGES):

    frame = composition[
        (composition["arm"] == "B2")
        & (composition["annotation"] == lineage)
    ]

    for j, disease in enumerate(["RA", "PsA", "HC"]):

        group = frame[
            frame["disease_group"] == disease
        ].sort_values("sample_accession")

        values = 100 * group[
            "within_sample_fraction"
        ].to_numpy()

        jitter = np.linspace(
            -.08, .08, len(group)
        )

        ax.scatter(
            j+jitter,
            values,
            s=40,
            alpha=.8
        )

        ax.hlines(
            values.mean(),
            j-.19, j+.19,
            linewidth=2,
            color="black"
        )

    ax.set_xticks(
        [0, 1, 2],
        ["RA", "PsA", "HC"]
    )

    ax.set_ylabel(
        "Within-sample abundance (%)"
    )

    ax.set_title(lineage)

fig.suptitle(
    "B2 strict S4 representation: sample-level observations"
)

fig.tight_layout()

fig.savefig(
    RUN/"figures"/"strict_S4_sample_abundances.png",
    dpi=200
)

plt.close(fig)


print("\n===== 8. FREEZE STATISTICAL DESIGN GATE =====")

gate = {
    "status": "descriptive_analysis_only",
    "RA_PsA_samples": 9,
    "nominal_residual_degrees_of_freedom": 7,
    "RA_PsA_structurally_estimable": True,
    "HC_series_adjusted_contrasts_estimable": False,

    "clinical_donor_independence_verified": False,
    "clinical_covariates_verified": False,
    "biological_annotation_validated": False,
    "final_biological_population_approved": False,

    "formal_abundance_modelling_approved": False,
    "differential_expression_modelling_approved": False,

    "p_values_calculated": False,
    "confidence_intervals_calculated": False,
    "multiple_testing_performed": False,
    "cell_level_pseudoreplication_used": False,

    "blocking_requirements": [
        "Verify biological donor independence",
        "Verify relevant sample and clinical metadata",
        "Document population and contrast approval",
        "Prespecify formal statistical analysis"
    ]
}

write(RUN/"statistical_design_gate.json", gate)


print("\n===== 9. FINAL RESEARCH INTEGRITY =====")

for path, expected in protected.items():

    require(
        sha(path) == expected,
        f"Protected source changed: {path}"
    )

guard()

write(
    RUN/"protected_input_checksums.json",
    {
        str(path.relative_to(ROOT)): digest
        for path, digest in protected.items()
    }
)

report = {
    "status": "real_synovial_descriptive_abundance_review_ready",
    "audit_utc": datetime.now(timezone.utc).isoformat(),
    "published_commit": HEAD,
    "milestone": 5,

    "analytical_arms": 8,
    "samples_processed": 14,
    "RA_PsA_comparison_samples": 9,

    "source_composition_records_reconciled": 1302,
    "descriptive_effect_records": len(effects),
    "leave_one_out_records": len(loo),
    "broad_annotation_robustness_records": len(robustness),
    "primary_lineage_review_records": len(primary),

    "broad_categories_with_consistent_direction": int(
        robustness[
            "direction_consistent_across_all_arms"
        ].sum()
    ),

    "broad_categories_passing_descriptive_robustness_review": int(
        robustness[
            "descriptive_robustness_review_pass"
        ].sum()
    ),

    "scientific_figures_generated": 3,
    "protected_input_files": len(protected),

    "unresolved_profiles_retained_in_denominator": True,
    "zero_abundance_samples_retained": True,
    "sample_equal_weighting_performed": True,
    "descriptive_abundance_analysis_performed": True,

    "formal_differential_abundance_performed": False,
    "differential_expression_performed": False,
    "clinical_donor_independence_verified": False,
    "human_data_inference_approved": False,
    "human_data_uploaded_to_github": False,

    "repository_unchanged": True,
    "git_commit_performed": False,
    "github_push_performed": False,

    "elapsed_seconds": round(
        time.monotonic()-started, 3
    ),

    "output_checksums": {
        str(path.relative_to(RUN)): sha(path)
        for path in sorted(RUN.rglob("*"))
        if path.is_file()
        and path.name not in {
            "execution.log", "validation.json"
        }
        and "matplotlib_cache"
            not in path.relative_to(RUN).parts
    }
}

write(RUN/"validation.json", report)

print("\n===== FINAL DESCRIPTIVE ABUNDANCE SUMMARY =====")

print(json.dumps({
    key: value
    for key, value in report.items()
    if key != "output_checksums"
}, indent=2))

print("\nCheckpoint:", RUN)

print("================================================")
print("DESCRIPTIVE ABUNDANCE ANALYSIS COMPLETED")
print("ALL EIGHT ANALYTICAL REPRESENTATIONS REVIEWED")
print("ALL SAMPLE OMISSION SENSITIVITIES CALCULATED")
print("NO P-VALUES OR CONFIDENCE INTERVALS GENERATED")
print("FORMAL INFERENCE REMAINS BLOCKED")
print("================================================")

