
import json
import sys

from pathlib import Path

import numpy as np
import pandas as pd

from sklearn.metrics import (
    roc_auc_score,
    average_precision_score
)

QC = Path(sys.argv[1])
TRUTH = Path(sys.argv[2])
RUN = Path(sys.argv[3])


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def save_json(name, value):
    (RUN / name).write_text(
        json.dumps(value, indent=2, allow_nan=False) + "\n"
    )


cfg = json.loads(
    (RUN / "calibration_configuration.json").read_text()
)

print("\n===== DIAGNOSTIC A: LOAD FROZEN PREDICTIONS =====")

pred = pd.read_csv(
    QC / "qc_predictions.tsv",
    sep="\t",
    float_precision="round_trip"
)

truth = pd.read_csv(
    TRUTH,
    sep="\t",
    keep_default_na=False
)

require(
    len(pred) == len(truth) == 9540
    and pred["cell_id"].is_unique
    and truth["cell_id"].is_unique
    and set(pred["cell_id"]) == set(truth["cell_id"]),
    "Invalid prediction or truth identities"
)

data = pred.merge(
    truth[[
        "cell_id",
        "donor_id",
        "qc_class",
        "true_cell_type"
    ]],
    on="cell_id",
    validate="one_to_one",
    suffixes=("", "_truth")
)

require(
    len(data) == 9540
    and data["donor_id"].equals(data["donor_id_truth"]),
    "Prediction and truth donor mapping differs"
)

classes = {
    "clean_singlet": 8550,
    "low_depth": 270,
    "high_mitochondrial": 180,
    "heterotypic_doublet": 360,
    "homotypic_doublet": 180
}

require(
    data["qc_class"].value_counts().to_dict() == classes,
    "Unexpected class inventory"
)

for field in [
    "flag_basic_qc",
    "doublet_scored",
    "flag_doublet",
    "exclude",
    "retain"
]:
    require(
        data[field].dtype.kind == "b",
        f"Invalid Boolean field: {field}"
    )

scored = data["doublet_scored"].to_numpy()
basic = data["flag_basic_qc"].to_numpy()

score = data["doublet_score"].to_numpy(dtype=float)

labels = data["qc_class"].to_numpy()

clean = labels == "clean_singlet"
low_depth = labels == "low_depth"
high_mt = labels == "high_mitochondrial"
hetero = labels == "heterotypic_doublet"
homo = labels == "homotypic_doublet"

doublet = hetero | homo
abnormal = ~clean

require(
    np.array_equal(scored, ~basic)
    and int(scored.sum()) == 9111
    and int(basic.sum()) == 429,
    "Scored droplet accounting differs"
)

require(
    np.all(np.isfinite(score[scored]))
    and np.all((score[scored] >= 0) & (score[scored] <= 1))
    and np.all(np.isnan(score[~scored])),
    "Invalid Scrublet score inventory"
)

require(
    int(np.sum(doublet & scored)) == 540,
    "Unexpected scored doublet inventory"
)

baseline_call = scored & (
    score > cfg["baseline_threshold"]
)

baseline_excluded = basic | baseline_call

require(
    np.array_equal(
        baseline_call,
        data["flag_doublet"].to_numpy()
    )
    and np.array_equal(
        baseline_excluded,
        data["exclude"].to_numpy()
    ),
    "Baseline threshold decisions not reproduced"
)

require(
    int(baseline_excluded.sum()) == 587
    and int(np.sum(baseline_call & doublet)) == 149,
    "Baseline count mismatch"
)

print("PASS: All baseline decisions reproduced exactly.")


print("\n===== DIAGNOSTIC B: CLASS-SPECIFIC SCORE DISTRIBUTIONS =====")

quantiles = [
    0, 0.01, 0.05, 0.25, 0.5,
    0.75, 0.90, 0.95, 0.99, 1
]

distribution_rows = []

for name in classes:

    mask = (labels == name) & scored
    values = score[mask]

    row = {
        "qc_class": name,
        "original_droplets": classes[name],
        "scored_droplets": len(values),
        "unique_scores": len(np.unique(values))
    }

    for q in quantiles:
        row[f"quantile_{q}"] = (
            float(np.quantile(values, q))
            if len(values) else None
        )

    distribution_rows.append(row)

    print(json.dumps(row))

pd.DataFrame(distribution_rows).to_csv(
    RUN / "score_distribution_by_class.tsv",
    sep="\t", index=False
)


print("\n===== DIAGNOSTIC C: EVALUATE SCORE DISCRIMINATION =====")


def discrimination(actual, scores):

    require(
        np.all(np.isfinite(scores))
        and len(np.unique(actual)) == 2,
        "Invalid discrimination inputs"
    )

    return {
        "evaluated": len(actual),
        "positive_count": int(np.sum(actual)),
        "prevalence": float(np.mean(actual)),
        "auroc": float(roc_auc_score(actual, scores)),
        "average_precision": float(
            average_precision_score(actual, scores)
        )
    }


original_discrimination = discrimination(
    doublet[scored],
    score[scored]
)

require(
    np.isclose(
        original_discrimination["auroc"],
        0.8063901960530124,
        rtol=0, atol=1e-12
    ),
    "Original AUROC not reproduced"
)

score_diagnostics = []

for name, positive in [
    ("all_doublets", doublet),
    ("heterotypic_doublets", hetero),
    ("homotypic_doublets", homo)
]:

    selected = scored & (clean | positive)

    result = discrimination(
        positive[selected],
        score[selected]
    )

    result["comparison"] = name
    result["score"] = "scrublet"
    result["negative_reference"] = "clean_singlets"

    score_diagnostics.append(result)

    print(json.dumps(result))


print("\n===== DIAGNOSTIC D: COMPLEMENTARY QC FEATURES =====")

# These are exploratory discrimination assessments.
# Ground truth is not used to calculate feature scores.

thresholds = pd.read_csv(
    QC / "donor_qc_thresholds.tsv",
    sep="\t"
).set_index("donor_id")

require(
    thresholds.index.is_unique
    and len(thresholds) == 18,
    "Invalid donor thresholds"
)

donor_ids = data["donor_id"].astype(str)

for feature, center_column, mad_column in [
    (
        "total_counts",
        "count_log_median",
        "count_log_mad"
    ),
    (
        "detected_genes",
        "gene_log_median",
        "gene_log_mad"
    )
]:

    centers = donor_ids.map(
        thresholds[center_column]
    ).to_numpy(dtype=float)

    scales = 1.4826 * donor_ids.map(
        thresholds[mad_column]
    ).to_numpy(dtype=float)

    require(
        np.all(np.isfinite(centers))
        and np.all(np.isfinite(scales))
        and np.all(scales > 0),
        "Invalid donor robust scaling"
    )

    feature_score = (
        np.log1p(data[feature].to_numpy(dtype=float))
        - centers
    ) / scales

    for name, positive in [
        ("all_doublets", doublet),
        ("heterotypic_doublets", hetero),
        ("homotypic_doublets", homo)
    ]:

        selected = scored & (clean | positive)

        result = discrimination(
            positive[selected],
            feature_score[selected]
        )

        result["comparison"] = name
        result["score"] = "donor_scaled_" + feature
        result["negative_reference"] = "clean_singlets"

        score_diagnostics.append(result)

        print(json.dumps(result))

pd.DataFrame(score_diagnostics).to_csv(
    RUN / "score_discrimination_comparison.tsv",
    sep="\t", index=False
)


print("\n===== DIAGNOSTIC E: EXACT THRESHOLD SWEEP =====")


def safe_ratio(a, b):
    return float(a / b) if b else None


def evaluate_threshold(threshold):

    called = scored & (score > threshold)
    removed = basic | called

    tp = int(np.sum(called & doublet))
    fp = int(np.sum(called & ~doublet))
    fn = int(np.sum(scored & doublet & ~called))
    tn = int(np.sum(scored & ~doublet & ~called))

    removed_abnormal = int(np.sum(removed & abnormal))
    removed_clean = int(np.sum(removed & clean))

    return {
        "threshold": float(threshold),
        "predicted_doublets": int(called.sum()),
        "doublet_true_positive": tp,
        "doublet_false_positive": fp,
        "doublet_false_negative": fn,
        "doublet_true_negative": tn,
        "doublet_sensitivity": safe_ratio(tp, tp + fn),
        "doublet_specificity": safe_ratio(tn, tn + fp),
        "doublet_precision": safe_ratio(tp, tp + fp),
        "doublet_f1": safe_ratio(
            2 * tp, 2 * tp + fp + fn
        ),
        "heterotypic_removal": float(removed[hetero].mean()),
        "homotypic_removal": float(removed[homo].mean()),
        "low_depth_removal": float(removed[low_depth].mean()),
        "high_mitochondrial_removal":
            float(removed[high_mt].mean()),
        "clean_singlets_removed": removed_clean,
        "clean_singlets_retained": 8550 - removed_clean,
        "clean_singlet_retention":
            float(1 - removed_clean / 8550),
        "overall_abnormality_removal":
            float(removed_abnormal / 990),
        "overall_abnormality_precision": safe_ratio(
            removed_abnormal,
            int(removed.sum())
        ),
        "final_excluded": int(removed.sum()),
        "final_retained": int((~removed).sum()),
        "residual_doublets": int(np.sum(~removed & doublet)),
        "residual_doublet_fraction": safe_ratio(
            int(np.sum(~removed & doublet)),
            int((~removed).sum())
        )
    }


# Under a strict greater-than classification rule,
# each unique observed score defines a possible boundary.

threshold_grid = np.unique(
    np.concatenate([
        np.array([0.0, 0.20, 1.0]),
        score[scored]
    ])
)

rows = [
    evaluate_threshold(float(t))
    for t in threshold_grid
]

sweep = pd.DataFrame(rows)

sweep.to_csv(
    RUN / "scrublet_threshold_sweep.tsv",
    sep="\t", index=False
)

print("Unique observed scores:", len(np.unique(score[scored])))
print("Operating thresholds evaluated:", len(rows))


print("\n===== DIAGNOSTIC F: REVIEW SELECTED OPERATING POINTS =====")

review_thresholds = [
    0.025, 0.05, 0.075, 0.10,
    0.125, 0.15, 0.175, 0.20,
    0.225, 0.25, 0.30
]

review = pd.DataFrame([
    evaluate_threshold(t)
    for t in review_thresholds
])

review.to_csv(
    RUN / "selected_threshold_comparison.tsv",
    sep="\t", index=False
)

columns = [
    "threshold",
    "clean_singlet_retention",
    "doublet_sensitivity",
    "doublet_precision",
    "heterotypic_removal",
    "homotypic_removal",
    "overall_abnormality_removal",
    "residual_doublets"
]

print(
    review[columns].round(4).to_string(index=False)
)


print("\n===== DIAGNOSTIC G: CONSTRAINED THRESHOLD SELECTION =====")

feasible = [
    row for row in rows
    if row["clean_singlet_retention"]
        >= cfg["minimum_clean_singlet_retention"]
]

require(
    len(feasible) > 0,
    "No threshold satisfies clean retention constraint"
)

candidate = max(
    feasible,
    key=lambda r: (
        r["overall_abnormality_removal"],
        r["clean_singlet_retention"],
        r["threshold"]
    )
)

best_heterotypic = max(
    feasible,
    key=lambda r: (
        r["heterotypic_removal"],
        r["clean_singlet_retention"],
        r["threshold"]
    )
)

jointly_feasible = [
    r for r in feasible
    if r["heterotypic_removal"]
        >= cfg["heterotypic_removal_target"]
    and r["overall_abnormality_removal"]
        >= cfg["overall_abnormality_removal_target"]
]

baseline = evaluate_threshold(0.20)

print("\nBASELINE OPERATING POINT:")
print(json.dumps(baseline, indent=2))

print("\nDEVELOPMENT CANDIDATE:")
print(json.dumps(candidate, indent=2))

print("\nBEST FEASIBLE HETEROTYPIC RECOVERY:")
print(json.dumps(best_heterotypic, indent=2))

print(
    "\nThresholds satisfying all three "
    "retention/removal targets:",
    len(jointly_feasible)
)

print(
    "Original AUROC remains:",
    original_discrimination["auroc"]
)


print("\n===== DIAGNOSTIC H: DONOR-LEVEL CANDIDATE REVIEW =====")

candidate_call = scored & (
    score > candidate["threshold"]
)

candidate_removed = basic | candidate_call

donor_rows = []

for donor in sorted(set(donor_ids)):

    mask = donor_ids.to_numpy() == donor

    donor_clean = mask & clean
    donor_hetero = mask & hetero
    donor_homo = mask & homo
    donor_abnormal = mask & abnormal

    require(
        donor_clean.sum() == 475
        and donor_hetero.sum() == 20
        and donor_homo.sum() == 10,
        "Unexpected donor class counts"
    )

    row = {
        "donor_id": donor,
        "disease_group": str(
            data.loc[mask, "disease_group"].iloc[0]
        ),
        "baseline_clean_retention": float(
            (~baseline_excluded[donor_clean]).mean()
        ),
        "candidate_clean_retention": float(
            (~candidate_removed[donor_clean]).mean()
        ),
        "baseline_heterotypic_removal": float(
            baseline_excluded[donor_hetero].mean()
        ),
        "candidate_heterotypic_removal": float(
            candidate_removed[donor_hetero].mean()
        ),
        "candidate_homotypic_removal": float(
            candidate_removed[donor_homo].mean()
        ),
        "candidate_abnormality_removal": float(
            candidate_removed[donor_abnormal].mean()
        ),
        "candidate_retained": int(
            np.sum(mask & ~candidate_removed)
        )
    }

    donor_rows.append(row)

    print(json.dumps(row))

pd.DataFrame(donor_rows).to_csv(
    RUN / "candidate_donor_performance.tsv",
    sep="\t", index=False
)


print("\n===== DIAGNOSTIC I: CLEAN CELL-TYPE RETENTION =====")

type_rows = []

for cell_type in sorted(
    data.loc[clean, "true_cell_type"].unique()
):

    mask = clean & (
        data["true_cell_type"].to_numpy() == cell_type
    )

    type_rows.append({
        "cell_type": str(cell_type),
        "original_clean_singlets": int(mask.sum()),
        "baseline_retention": float(
            (~baseline_excluded[mask]).mean()
        ),
        "candidate_retention": float(
            (~candidate_removed[mask]).mean()
        )
    })

pd.DataFrame(type_rows).to_csv(
    RUN / "candidate_cell_type_retention.tsv",
    sep="\t", index=False
)


print("\n===== DIAGNOSTIC J: SAVE DEVELOPMENT CANDIDATE =====")

# Candidate predictions are separate from baseline.
# No replacement filtered H5AD is produced.

candidate_predictions = pd.DataFrame({
    "cell_id": data["cell_id"],
    "donor_id": data["donor_id"],
    "doublet_score": score,
    "doublet_scored": scored,
    "flag_basic_qc": basic,
    "candidate_flag_doublet": candidate_call,
    "candidate_exclude": candidate_removed,
    "candidate_retain": ~candidate_removed
})

candidate_predictions.to_csv(
    RUN / "development_candidate_predictions.tsv",
    sep="\t", index=False
)

report = {
    "status": "synthetic_doublet_calibration_completed",
    "synthetic_only": True,
    "development_dataset_only": True,
    "droplets": 9540,
    "donors": 18,
    "scored_droplets": 9111,
    "unique_scrublet_scores": len(np.unique(score[scored])),
    "thresholds_evaluated": len(rows),
    "thresholds_satisfying_clean_retention": len(feasible),
    "thresholds_satisfying_all_retention_removal_targets":
        len(jointly_feasible),
    "baseline": baseline,
    "development_candidate": candidate,
    "best_feasible_heterotypic_operating_point":
        best_heterotypic,
    "original_scrublet_discrimination":
        original_discrimination,
    "score_discrimination_comparison":
        score_diagnostics,
    "minimum_candidate_donor_clean_retention": min(
        r["candidate_clean_retention"]
        for r in donor_rows
    ),
    "minimum_candidate_cell_type_retention": min(
        r["candidate_retention"]
        for r in type_rows
    ),
    "candidate_retained_doublets": int(
        np.sum(doublet & ~candidate_removed)
    ),
    "candidate_meets_heterotypic_target": (
        candidate["heterotypic_removal"]
        >= cfg["heterotypic_removal_target"]
    ),
    "candidate_meets_overall_removal_target": (
        candidate["overall_abnormality_removal"]
        >= cfg["overall_abnormality_removal_target"]
    ),
    "original_auroc_meets_target": (
        original_discrimination["auroc"]
        >= cfg["scrublet_auroc_target"]
    ),
    "basic_qc_decisions_modified": False,
    "scrublet_scores_recomputed": False,
    "ground_truth_used_for_calibration": True,
    "independent_validation_completed": False,
    "candidate_approved_for_downstream_analysis": False,
    "replacement_filtered_matrix_created": False,
    "real_data_threshold_approved": False
}

save_json("calibration_results.json", report)

print("\n===== FINAL CALIBRATION RESULTS =====")
print(json.dumps(report, indent=2, allow_nan=False))

print("PASS: Development threshold calibration completed.")
