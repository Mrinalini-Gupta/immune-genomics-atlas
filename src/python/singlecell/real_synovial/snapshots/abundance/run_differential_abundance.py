import hashlib
import json
import subprocess
import sys
import time

from pathlib import Path
from datetime import datetime, timezone
from itertools import combinations
from math import comb

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


ROOT = Path.cwd().resolve()
SCRATCH = ROOT / "scratch"
RUN = Path(sys.argv[1]).resolve()

POP = SCRATCH / "real-synovial-population-evaluation-yysbRZKN"
ABUND = SCRATCH / "real-synovial-descriptive-abundance-V1ISCzMW"
DES = SCRATCH / "real-synovial-statistical-design-efQu5mBo"

HEAD = "d5ea58003751d3cc5bc9e145f0b1cdbd21d5f122"

ARMS = ["A1", "A2", "A3", "B1", "B2", "B3", "B4"]

PRIMARY_ARM = "B2"

LINEAGES = [
    "Fibroblast",
    "Endothelial",
    "Myeloid",
    "T_NK_lymphocyte",
    "Mural",
    "Plasma_cell"
]

ALPHA = .05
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


def write(path, obj):
    Path(path).write_text(
        json.dumps(
            obj,
            indent=2,
            sort_keys=True,
            allow_nan=False
        ) + "\n"
    )


def table(path):
    return pd.read_csv(
        path, sep="\t", keep_default_na=False
    )


def save(frame, name):
    frame.to_csv(
        RUN / name,
        sep="\t",
        index=False
    )


def git(*args):
    return subprocess.check_output(
        ["git", *args],
        text=True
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

    evidence = read(path)

    require(
        evidence["status"] == status
        and evidence["published_commit"] == HEAD,
        f"Unexpected checkpoint: {folder}"
    )

    protected[path] = sha(path)

    return evidence


def verified(folder, evidence, name):

    path = folder / name

    require(
        path.is_file()
        and path.resolve() == path
        and path.is_relative_to(folder)
        and sha(path) == evidence["output_checksums"][name],
        f"Source checksum differs: {path}"
    )

    protected[path] = sha(path)

    return path


guard()

require(
    RUN.is_relative_to(SCRATCH)
    and not (RUN / "validation.json").exists(),
    "Invalid or completed output checkpoint"
)


print("\n===== 1. VERIFY UPSTREAM STATISTICAL CHECKPOINTS =====")

pe = checkpoint(
    POP,
    "real_synovial_analytical_population_review_ready"
)

ae = checkpoint(
    ABUND,
    "real_synovial_descriptive_abundance_review_ready"
)

de = checkpoint(
    DES,
    "real_synovial_statistical_design_review_ready"
)

gate = read(verified(
    DES, de, "statistical_design_gate.json"
))

documentary = read(verified(
    DES, de, "public_documentary_evidence.json"
))

require(
    pe["analytical_arms"] == 8
    and ae["descriptive_effect_records"] == 93
    and ae["leave_one_out_records"] == 837
    and de["RA_PsA_patient_labelled_samples"] == 9
    and gate["RA_PsA_distinct_patient_documentary_support"]
    and gate["RA_PsA_accession_crosswalk_reconciled"]
    and gate["RA_PsA_structurally_estimable"]
    and not gate["HC_series_adjusted_contrasts_estimable"]
    and not gate["formal_abundance_modelling_approved"]
    and not gate["human_data_inference_approved"],
    "Unexpected source design or approval state"
)

# Reverify the historical metadata and source
# files protected by the completed design review.

historical = read(verified(
    DES, de, "protected_input_checksums.json"
))

for relative, expected in historical.items():

    path = ROOT / relative

    require(
        path.is_file()
        and path.resolve() == path
        and path.is_relative_to(SCRATCH)
        and sha(path) == expected,
        f"Historical evidence differs: {relative}"
    )

    protected[path] = expected

composition = table(verified(
    POP, pe, "sample_population_composition.tsv"
))

inventory = table(verified(
    POP, pe, "sample_inventory.tsv"
))

old_effects = table(verified(
    ABUND, ae, "descriptive_abundance_effects.tsv"
))

old_loo = table(verified(
    ABUND, ae, "leave_one_sample_out_effects.tsv"
))

replication = table(verified(
    DES, de, "sample_replication_review.tsv"
))

require(
    len(composition) == 1302
    and len(old_effects) == 93
    and len(old_loo) == 837
    and len(inventory) == 14
    and inventory["sample_accession"].is_unique
    and len(replication) == 14,
    "Source statistical inventory differs"
)

require(
    not composition.duplicated(
        ["arm", "sample_accession", "annotation"]
    ).any(),
    "Duplicate composition records"
)

print("PASS: All upstream statistical evidence verified.")
print("PASS: Historical clinical metadata unchanged.")


print("\n===== 2. ESTABLISH SAMPLE-LEVEL DESIGN =====")

primary = inventory[
    inventory["disease_group"].isin(["RA", "PsA"])
].sort_values("sample_accession").reset_index(drop=True)

require(
    len(primary) == 9
    and primary["sample_accession"].is_unique
    and primary["disease_group"].value_counts().to_dict()
        == {"RA": 4, "PsA": 5}
    and primary["series"].nunique() == 1,
    "Primary contrast sample inventory differs"
)

samples = primary["sample_accession"].tolist()

ra_mask = primary["disease_group"].to_numpy() == "RA"

n_ra = int(ra_mask.sum())
n_psa = int((~ra_mask).sum())

X = np.column_stack([
    np.ones(len(primary)),
    ra_mask.astype(int)
])

require(
    np.linalg.matrix_rank(X) == 2,
    "Primary design is rank deficient"
)

save(primary, "RA_PsA_sample_inventory.tsv")

print(primary.to_string(index=False))

print("RA samples:", n_ra)
print("PsA samples:", n_psa)
print("Nominal residual df:", len(primary)-2)


print("\n===== 3. FREEZE ANALYTICAL PLAN =====")

config = {
    "source_program_sha256": sha(Path(__file__)),
    "analysis_type": "exploratory_secondary_analysis",
    "primary_arm": PRIMARY_ARM,
    "sensitivity_arms": [
        arm for arm in ARMS
        if arm != PRIMARY_ARM
    ],
    "contrast": "RA_minus_PsA",
    "sample_accessions": samples,
    "biological_unit":
        "deposited_patient_associated_sample",
    "RA_samples": 4,
    "PsA_samples": 5,
    "lineage_testing_family": LINEAGES,
    "number_of_primary_tests": 6,
    "number_of_sensitivity_tests": 36,
    "test":
        "two_sided_exact_sample_label_permutation",
    "permutation_statistic":
        "absolute_mean_proportion_difference",
    "possible_allocations": comb(9, 4),
    "effect_unit": "percentage_points",
    "multiple_testing":
        "BH_within_each_six_lineage_arm",
    "alpha": ALPHA,
    "unresolved_retained_in_denominator": True,
    "zero_abundance_samples_retained": True,
    "HC_included_in_formal_testing": False,
    "clinical_adjustment": False,
    "confidence_intervals": False,
    "clinical_donor_independence_certified": False,
    "exchangeability_assumed_not_demonstrated": True,
    "prior_descriptive_results_already_examined": True,
    "causal_interpretation": False
}

write(RUN / "configuration.json", config)


print("\n===== 4. EXPLICIT EXPLORATORY ANALYSIS APPROVAL =====")

print("""
This analysis is observational and exploratory.

The published study supports four RA and five PsA
patients, but independent clinical donor certification
has not been completed.

Approval means accepting the following assumptions:

1. The nine deposited RA/PsA samples are treated as
   distinct patient-associated biological units.

2. The permutation test is interpreted conditionally
   on exchangeability under its null hypothesis.

3. Clinical covariates are unavailable or unverified;
   the comparison will therefore remain unadjusted.

4. B2 is the exploratory primary representation.

5. The six original broad lineages form the primary
   multiple-testing family.

6. Other representations are sensitivity analyses,
   not independent validation cohorts.

7. Healthy controls remain excluded from formal
   disease comparisons because of series confounding.

8. No causal or confirmed clinical conclusions will
   be drawn from these results.

9. This approval applies ONLY to Code 18M.3.
   Differential expression requires separate review.
""")

PHRASE = "APPROVE EXPLORATORY RA PSA ABUNDANCE"

print("To approve, enter exactly:")
print(PHRASE)

try:

    with open("/dev/tty", "r") as terminal:

        print("\nApproval: ", end="", flush=True)
        entered = terminal.readline().strip()

except OSError:

    entered = ""

if entered != PHRASE:

    write(
        RUN / "approval_review.json",
        {
            "status": "approval_not_granted",
            "formal_tests_performed": False,
            "human_data_inference_approved": False
        }
    )

    print("STOP: Approval not granted.")
    print("NO REAL-DATA P-VALUES CALCULATED")
    sys.exit(2)

approval = {
    "status":
        "operator_approved_conditional_exploratory_abundance",

    "approval_utc":
        datetime.now(timezone.utc).isoformat(),

    "approval_phrase": entered,

    "configuration_sha256":
        sha(RUN / "configuration.json"),

    "published_patient_replication_assumption_accepted":
        True,

    "clinical_donor_independence_certified":
        False,

    "exchangeability_assumption_accepted":
        True,

    "clinical_confounding_limitations_accepted":
        True,

    "exploratory_abundance_testing_approved":
        True,

    "differential_expression_approved":
        False,

    "publication_approved":
        False
}

write(
    RUN / "approval_review.json",
    approval
)

print("PASS: Scoped exploratory approval recorded.")


print("\n===== 5. VALIDATE EXACT STATISTICAL FUNCTIONS =====")

def allocations(n, k):

    rows = list(combinations(range(n), k))

    masks = np.zeros(
        (len(rows), n),
        dtype=bool
    )

    for i, row in enumerate(rows):

        masks[i, list(row)] = True

    require(
        len(masks) == comb(n, k)
        and np.all(masks.sum(axis=1) == k),
        "Invalid permutation inventory"
    )

    return masks


def exact_test(values, observed_mask):

    values = np.asarray(values, dtype=float)

    n = len(values)
    k = int(observed_mask.sum())

    require(
        0 < k < n
        and np.all(np.isfinite(values))
        and np.all(values >= 0)
        and np.all(values <= 1),
        "Invalid test input"
    )

    masks = allocations(n, k)

    observed = float(
        100 * (
            values[observed_mask].mean()
            - values[~observed_mask].mean()
        )
    )

    ra_means = (
        masks.astype(float) @ values
    ) / k

    psa_means = (
        (~masks).astype(float) @ values
    ) / (n-k)

    statistics = 100 * (
        ra_means - psa_means
    )

    tolerance = 1e-10

    extreme = int(
        (
            np.abs(statistics)
            >= abs(observed)-tolerance
        ).sum()
    )

    observed_allocation = np.flatnonzero(
        (masks == observed_mask).all(axis=1)
    )

    require(
        len(observed_allocation) == 1
        and abs(
            statistics[observed_allocation[0]]
            - observed
        ) < tolerance,
        "Observed permutation statistic differs"
    )

    p = extreme / len(statistics)

    require(
        0 < p <= 1,
        "Invalid exact permutation p-value"
    )

    return observed, p, extreme, statistics


def bh(pvalues):

    p = np.asarray(pvalues, dtype=float)

    require(
        np.all(np.isfinite(p))
        and np.all((p >= 0) & (p <= 1)),
        "Invalid multiple-testing inputs"
    )

    order = np.argsort(
        p, kind="stable"
    )

    ranked = p[order]

    adjusted = ranked * len(p) / np.arange(
        1, len(p)+1
    )

    adjusted = np.minimum.accumulate(
        adjusted[::-1]
    )[::-1]

    result = np.empty_like(p)

    result[order] = np.minimum(
        adjusted, 1.0
    )

    return result


# Exact enumeration fixture with four observations.

toy_values = np.array([0., 0., 1., 1.])

toy_mask = np.array(
    [False, False, True, True]
)

effect, p, extreme, stats = exact_test(
    toy_values,
    toy_mask
)

require(
    effect == 100
    and len(stats) == 6
    and extreme == 2
    and abs(p-1/3) < 1e-12,
    "Exact permutation fixture failed"
)

# Constant observations must return p=1.

_, p, _, _ = exact_test(
    np.full(4, .2),
    toy_mask
)

require(
    p == 1,
    "Constant-value fixture failed"
)

np.testing.assert_allclose(
    bh([.01, .04, .03, .002]),
    [.02, .04, .04, .008],
    rtol=0,
    atol=1e-12
)

require(
    len(allocations(9, 4)) == 126,
    "Full permutation inventory differs"
)

print("PASS: Exact permutation numerical fixtures.")
print("PASS: Benjamini-Hochberg numerical fixture.")
print("PASS: All 126 label allocations verified.")


print("\n===== 6. EXECUTE ALL 42 ABUNDANCE TESTS =====")

results = []
permutation_rows = []
omission_rows = []

masks = allocations(9, 4)

allocation_table = pd.DataFrame(
    masks.astype(int),
    columns=samples
)

allocation_table.insert(
    0,
    "allocation_id",
    np.arange(1, len(masks)+1)
)

save(
    allocation_table,
    "exact_permutation_allocations.tsv"
)

for arm in ARMS:

    print(f"\n--- REPRESENTATION {arm} ---")

    local = composition[
        (composition["arm"] == arm)
        & composition["sample_accession"].isin(samples)
    ]

    totals = local.groupby(
        "sample_accession"
    )["within_sample_fraction"].sum()

    np.testing.assert_allclose(
        totals.to_numpy(),
        1,
        rtol=0,
        atol=1e-12
    )

    for lineage in LINEAGES:

        frame = local[
            local["annotation"] == lineage
        ].set_index(
            "sample_accession"
        ).loc[samples].reset_index()

        require(
            len(frame) == 9
            and frame["sample_accession"].tolist()
                == samples
            and frame["disease_group"].tolist()
                == primary["disease_group"].tolist(),
            "Sample order differs"
        )

        values = frame[
            "within_sample_fraction"
        ].to_numpy(dtype=float)

        delta, pvalue, extreme, statistics = exact_test(
            values,
            ra_mask
        )

        previous = old_effects[
            (old_effects["arm"] == arm)
            & (old_effects["annotation"] == lineage)
        ]

        require(
            len(previous) == 1
            and abs(
                delta
                - float(
                    previous[
                        "RA_minus_PsA_difference_pp"
                    ].iloc[0]
                )
            ) < 1e-10,
            "Previously calculated effect differs"
        )

        loo = []

        for i, sample in enumerate(samples):

            keep = np.arange(9) != i

            r = values[keep & ra_mask]
            p = values[keep & ~ra_mask]

            omitted_effect = float(
                100*(r.mean()-p.mean())
            )

            previous_omission = old_loo[
                (old_loo["arm"] == arm)
                & (old_loo["annotation"] == lineage)
                & (old_loo["omitted_sample"] == sample)
            ]

            require(
                len(previous_omission) == 1
                and abs(
                    omitted_effect
                    - float(
                        previous_omission[
                            "leave_one_out_difference_pp"
                        ].iloc[0]
                    )
                ) < 1e-10,
                "Previous omission result differs"
            )

            loo.append(omitted_effect)

            omission_rows.append({
                "arm": arm,
                "annotation": lineage,
                "omitted_sample": sample,
                "effect_pp": omitted_effect
            })

        loo = np.asarray(loo)

        direction_stable = bool(
            (
                delta > 1e-8
                and np.all(loo > 1e-8)
            )
            or (
                delta < -1e-8
                and np.all(loo < -1e-8)
            )
        )

        results.append({
            "arm": arm,
            "annotation": lineage,

            "primary_analysis":
                arm == PRIMARY_ARM,

            "RA_samples": n_ra,
            "PsA_samples": n_psa,

            "RA_mean_abundance_pct":
                float(100*values[ra_mask].mean()),

            "PsA_mean_abundance_pct":
                float(100*values[~ra_mask].mean()),

            "RA_minus_PsA_difference_pp":
                delta,

            "absolute_effect_pp":
                abs(delta),

            "exact_permutation_pvalue":
                pvalue,

            "extreme_allocations":
                extreme,

            "total_allocations":
                len(statistics),

            "leave_one_out_min_pp":
                float(loo.min()),

            "leave_one_out_max_pp":
                float(loo.max()),

            "leave_one_out_direction_stable":
                direction_stable,

            "clinical_adjustment_performed":
                False,

            "validated_disease_association":
                False
        })

        for j, statistic in enumerate(statistics):

            permutation_rows.append({
                "arm": arm,
                "annotation": lineage,
                "allocation_id": j+1,
                "permuted_effect_pp": float(statistic)
            })

        print(
            f"{lineage:20s} | "
            f"Effect {delta:+8.3f} pp | "
            f"Exact p = {pvalue:.6f}"
        )

results = pd.DataFrame(results)
permutations = pd.DataFrame(permutation_rows)
omissions = pd.DataFrame(omission_rows)

require(
    len(results) == 42
    and len(permutations) == 42*126
    and len(omissions) == 42*9,
    "Incomplete statistical result inventory"
)

save(
    permutations,
    "complete_permutation_distributions.tsv"
)

save(
    omissions,
    "leave_one_sample_out_sensitivity.tsv"
)


print("\n===== 7. MULTIPLE-TESTING CORRECTION =====")

results["BH_FDR"] = np.nan

for arm, frame in results.groupby("arm"):

    require(
        len(frame) == 6,
        "Incorrect testing family size"
    )

    results.loc[
        frame.index,
        "BH_FDR"
    ] = bh(
        frame["exact_permutation_pvalue"]
    )

require(
    results["BH_FDR"].notna().all()
    and (
        results["BH_FDR"]
        >= results["exact_permutation_pvalue"]-1e-12
    ).all(),
    "Invalid adjusted p-values"
)

results["FDR_below_0_05"] = (
    results["BH_FDR"] < ALPHA
)

save(
    results,
    "all_differential_abundance_results.tsv"
)

primary_results = results[
    results["arm"] == PRIMARY_ARM
].sort_values(
    ["BH_FDR", "exact_permutation_pvalue"]
).copy()

save(
    primary_results,
    "primary_B2_abundance_results.tsv"
)

print(
    primary_results[[
        "annotation",
        "RA_mean_abundance_pct",
        "PsA_mean_abundance_pct",
        "RA_minus_PsA_difference_pp",
        "exact_permutation_pvalue",
        "BH_FDR",
        "FDR_below_0_05"
    ]].to_string(index=False)
)


print("\n===== 8. CROSS-REPRESENTATION SENSITIVITY =====")

summary_rows = []

for lineage, frame in results.groupby("annotation"):

    require(
        len(frame) == 7,
        "Incomplete annotation sensitivity"
    )

    effects = frame[
        "RA_minus_PsA_difference_pp"
    ].to_numpy()

    primary_row = frame[
        frame["arm"] == PRIMARY_ARM
    ].iloc[0]

    consistent = bool(
        np.all(effects > 1e-8)
        or np.all(effects < -1e-8)
    )

    summary_rows.append({
        "annotation": lineage,

        "primary_effect_pp": float(
            primary_row["RA_minus_PsA_difference_pp"]
        ),

        "primary_pvalue": float(
            primary_row["exact_permutation_pvalue"]
        ),

        "primary_BH_FDR":
            float(primary_row["BH_FDR"]),

        "primary_FDR_below_0_05":
            bool(primary_row["FDR_below_0_05"]),

        "minimum_effect_pp": float(effects.min()),

        "maximum_effect_pp": float(effects.max()),

        "direction_consistent_across_arms":
            consistent,

        "arms_with_FDR_below_0_05":
            int(frame["FDR_below_0_05"].sum()),

        "all_arms_omission_direction_stable":
            bool(
                frame[
                    "leave_one_out_direction_stable"
                ].all()
            ),

        "independent_validation_performed":
            False
    })

sensitivity = pd.DataFrame(summary_rows)

save(
    sensitivity,
    "cross_arm_statistical_sensitivity.tsv"
)

print(sensitivity.to_string(index=False))


print("\n===== 9. GENERATE SCIENTIFIC FIGURES =====")

# FIGURE 1: Primary sample-level observations.

fig, axes = plt.subplots(
    2, 3,
    figsize=(14, 9)
)

for ax, lineage in zip(
    axes.ravel(), LINEAGES
):

    local = composition[
        (composition["arm"] == PRIMARY_ARM)
        & (composition["annotation"] == lineage)
        & composition["disease_group"].isin(
            ["RA", "PsA"]
        )
    ]

    for j, disease in enumerate(["RA", "PsA"]):

        frame = local[
            local["disease_group"] == disease
        ].sort_values("sample_accession")

        values = (
            100*frame["within_sample_fraction"]
            .to_numpy()
        )

        jitter = np.linspace(
            -.08, .08, len(values)
        )

        ax.scatter(
            j+jitter,
            values,
            s=45,
            alpha=.85
        )

        ax.hlines(
            values.mean(),
            j-.18, j+.18,
            color="black",
            linewidth=2
        )

    result = primary_results[
        primary_results["annotation"] == lineage
    ].iloc[0]

    ax.set_xticks([0, 1], ["RA", "PsA"])

    ax.set_ylabel(
        "Within-sample abundance (%)"
    )

    ax.set_title(
        f"{lineage}\n"
        f"BH FDR = {result['BH_FDR']:.3f}"
    )

fig.suptitle(
    "Strict S4: exploratory differential abundance"
)

fig.tight_layout()

fig.savefig(
    RUN/"figures"/"primary_abundance_tests.png",
    dpi=200
)

plt.close(fig)


# FIGURE 2: Effect-size sensitivity across arms.

matrix = results.pivot(
    index="annotation",
    columns="arm",
    values="RA_minus_PsA_difference_pp"
).reindex(
    index=LINEAGES,
    columns=ARMS
)

vmax = max(
    1.,
    float(np.abs(matrix.to_numpy()).max())
)

fig, ax = plt.subplots(
    figsize=(11, 7)
)

im = ax.imshow(
    matrix.to_numpy(),
    aspect="auto",
    cmap="RdBu_r",
    vmin=-vmax,
    vmax=vmax
)

ax.set_xticks(
    range(len(ARMS)), ARMS
)

ax.set_yticks(
    range(len(LINEAGES)), LINEAGES
)

for i in range(len(LINEAGES)):

    for j in range(len(ARMS)):

        value = matrix.iloc[i, j]

        ax.text(
            j, i,
            f"{value:+.1f}",
            ha="center",
            va="center",
            color=(
                "white"
                if abs(value) > vmax*.5
                else "black"
            )
        )

fig.colorbar(
    im,
    ax=ax,
    label="RA minus PsA (percentage points)"
)

ax.set_title(
    "Annotation-policy sensitivity of abundance effects"
)

fig.tight_layout()

fig.savefig(
    RUN/"figures"/"abundance_effect_comparison.png",
    dpi=200
)

plt.close(fig)


# FIGURE 3: Primary exact permutation distributions.

fig, axes = plt.subplots(
    2, 3,
    figsize=(14, 9)
)

for ax, lineage in zip(
    axes.ravel(), LINEAGES
):

    local = permutations[
        (permutations["arm"] == PRIMARY_ARM)
        & (permutations["annotation"] == lineage)
    ]

    observed = float(
        primary_results.loc[
            primary_results["annotation"] == lineage,
            "RA_minus_PsA_difference_pp"
        ].iloc[0]
    )

    ax.hist(
        local["permuted_effect_pp"],
        bins=18,
        alpha=.8
    )

    ax.axvline(
        observed,
        color="black",
        linewidth=2,
        label="Observed"
    )

    ax.axvline(
        -observed,
        color="grey",
        linestyle="--"
    )

    ax.set_title(lineage)

    ax.set_xlabel(
        "Permuted abundance difference (pp)"
    )

    ax.set_ylabel("Allocations")

    ax.legend(fontsize=8)

fig.suptitle(
    "Exact permutation reference distributions"
)

fig.tight_layout()

fig.savefig(
    RUN/"figures"/"primary_permutation_distributions.png",
    dpi=200
)

plt.close(fig)

print("PASS: Three statistical figures generated.")


print("\n===== 10. FINAL STATISTICAL AND RESEARCH AUDIT =====")

require(
    len(primary_results) == 6
    and len(results) == 42
    and len(sensitivity) == 6
    and len(permutations) == 5292
    and len(omissions) == 378,
    "Final statistical inventory differs"
)

for path, expected in protected.items():

    require(
        sha(path) == expected,
        f"Protected input changed: {path}"
    )

guard()

write(
    RUN/"protected_input_checksums.json",
    {
        str(path.relative_to(ROOT)): digest
        for path, digest in protected.items()
    }
)

updated_gate = {
    "status":
        "conditional_exploratory_abundance_completed",

    "documentary_patient_assumption_accepted":
        True,

    "clinical_donor_independence_certified":
        False,

    "exchangeability_assumed":
        True,

    "exchangeability_independently_verified":
        False,

    "clinical_covariates_verified":
        False,

    "exploratory_abundance_testing_completed":
        True,

    "confirmatory_inference_approved":
        False,

    "differential_expression_approved":
        False,

    "HC_formal_comparisons_performed":
        False,

    "publication_approved":
        False
}

write(
    RUN/"statistical_design_gate.json",
    updated_gate
)

report = {
    "status":
        "real_synovial_exploratory_abundance_review_ready",

    "audit_utc":
        datetime.now(timezone.utc).isoformat(),

    "published_commit": HEAD,

    "milestone": 5,

    "analytical_arms": 7,
    "primary_arm": PRIMARY_ARM,

    "RA_samples": 4,
    "PsA_samples": 5,

    "primary_tests": 6,
    "sensitivity_tests": 36,

    "total_abundance_tests": 42,

    "allocations_per_test": 126,

    "permutation_statistics": len(permutations),

    "leave_one_out_effects_verified": len(omissions),

    "primary_FDR_below_0_05": int(
        primary_results["FDR_below_0_05"].sum()
    ),

    "all_arm_FDR_below_0_05": int(
        results["FDR_below_0_05"].sum()
    ),

    "primary_FDR_below_0_05_lineages":
        primary_results.loc[
            primary_results["FDR_below_0_05"],
            "annotation"
        ].tolist(),

    "multiple_testing_families": 7,

    "exact_permutation_fixture_passed": True,

    "BH_fixture_passed": True,

    "explicit_exploratory_approval_recorded": True,

    "clinical_donor_independence_certified": False,

    "clinical_adjustment_performed": False,

    "cell_level_pseudoreplication_used": False,

    "HC_formal_comparisons_performed": False,

    "confirmatory_inference_performed": False,

    "differential_expression_performed": False,

    "differential_expression_approved": False,

    "validated_disease_associations_claimed": False,

    "scientific_figures_generated": 3,

    "protected_input_files": len(protected),

    "repository_unchanged": True,

    "human_data_uploaded_to_github": False,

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
        and "matplotlib_cache"
            not in path.relative_to(RUN).parts
    }
}

write(
    RUN/"validation.json",
    report
)

print("\n===== FINAL PRIMARY ABUNDANCE RESULTS =====")

print(primary_results[[
    "annotation",
    "RA_minus_PsA_difference_pp",
    "exact_permutation_pvalue",
    "BH_FDR",
    "FDR_below_0_05"
]].to_string(index=False))

print("\n===== FINAL STATISTICAL SUMMARY =====")

print(json.dumps({
    k: v for k, v in report.items()
    if k != "output_checksums"
}, indent=2))

print("\nCheckpoint:", RUN)

print("================================================")
print("COMPLETE CODE 18M.3 PASSED")
print("42 EXPLORATORY ABUNDANCE TESTS COMPLETED")
print("5,292 PERMUTATION STATISTICS VERIFIED")
print("MULTIPLE TESTING CORRECTION COMPLETED")
print("378 SAMPLE OMISSION EFFECTS VERIFIED")
print("NO CONFIRMATORY OR CAUSAL CLAIMS")
print("NO DIFFERENTIAL EXPRESSION APPROVAL GRANTED")
print("NO HUMAN DATA UPLOADED TO GITHUB")
print("================================================")

