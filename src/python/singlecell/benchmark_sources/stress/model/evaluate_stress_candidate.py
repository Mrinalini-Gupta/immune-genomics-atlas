
import hashlib
import json
import sys

from pathlib import Path

import numpy as np
import pandas as pd

from sklearn.metrics import (
    roc_auc_score,
    average_precision_score
)

RUN = Path(sys.argv[1])
EXPECTED_HASH = sys.argv[2]

MODEL = RUN / "model"

def require(condition, message):
    if not condition:
        raise RuntimeError(message)

def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

path = MODEL / "independent_predictions.tsv"

require(
    digest(path) == EXPECTED_HASH,
    "Frozen predictions changed"
)

pred = pd.read_csv(
    path, sep="\t",
    float_precision="round_trip"
)

# Truth is opened only after predictions have been frozen.

truth = pd.read_csv(
    RUN / "challenge/challenge_ground_truth.tsv",
    sep="\t", keep_default_na=False
)

require(
    len(pred) == len(truth) == 9540
    and pred["cell_id"].is_unique
    and truth["cell_id"].is_unique
    and set(pred["cell_id"]) == set(truth["cell_id"]),
    "Independent truth inventory differs"
)

data = pred.merge(
    truth[[
        "cell_id", "donor_id",
        "true_cell_type", "qc_class"
    ]],
    on="cell_id",
    validate="one_to_one",
    suffixes=("", "_truth")
)

require(
    len(data) == 9540
    and data["donor_id"].equals(data["donor_id_truth"]),
    "Invalid donor-level truth mapping"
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
    "doublet_scored",
    "flag_doublet",
    "exclude",
    "flag_basic_qc",
    "flag_low_complexity",
    "flag_high_mitochondrial",
    "hybrid_flag_doublet",
    "hybrid_exclude",
    "hybrid_retain"
]:
    require(
        data[field].dtype.kind == "b",
        f"Invalid Boolean column: {field}"
    )

labels = data["qc_class"].to_numpy()

clean = labels == "clean_singlet"
low = labels == "low_depth"
mt = labels == "high_mitochondrial"
hetero = labels == "heterotypic_doublet"
homo = labels == "homotypic_doublet"

doublet = hetero | homo
abnormal = ~clean

scored = data["doublet_scored"].to_numpy()
basic = data["flag_basic_qc"].to_numpy()

require(
    np.array_equal(scored, ~basic),
    "Scoring inventory differs"
)

spec = json.loads(
    (MODEL / "frozen_candidate_specification.json").read_text()
)

def divide(a, b):
    return float(a / b) if b else None

def evaluate(score_column, call_column, exclude_column):

    score = data[score_column].to_numpy(dtype=float)
    calls = data[call_column].to_numpy()
    removed = data[exclude_column].to_numpy()

    require(
        np.all(np.isfinite(score[scored]))
        and np.all(np.isnan(score[~scored]))
        and np.array_equal(removed, basic | calls)
        and not np.any(calls & ~scored),
        "Invalid classification inventory"
    )

    tp = int(np.sum(calls & doublet))
    fp = int(np.sum(calls & ~doublet))
    fn = int(np.sum(scored & doublet & ~calls))
    tn = int(np.sum(scored & ~doublet & ~calls))

    require(
        tp + fp + fn + tn == int(scored.sum()),
        "Confusion matrix accounting failed"
    )

    class_results = {
        name: {
            "original": total,
            "excluded": int(np.sum(
                (labels == name) & removed
            )),
            "retained": int(np.sum(
                (labels == name) & ~removed
            ))
        }
        for name, total in classes.items()
    }

    require(
        sum(x["retained"] for x in class_results.values())
        == int((~removed).sum()),
        "Retention accounting failed"
    )

    result = {
        "scored_droplets": int(scored.sum()),
        "scored_true_doublets": int(np.sum(scored & doublet)),
        "unscored_true_doublets": int(np.sum(~scored & doublet)),
        "doublet_true_positive": tp,
        "doublet_false_positive": fp,
        "doublet_false_negative": fn,
        "doublet_true_negative": tn,
        "doublet_sensitivity_scored_only": divide(tp, tp + fn),
        "doublet_specificity_scored_only": divide(tn, tn + fp),
        "doublet_precision_scored_only": divide(tp, tp + fp),
        "doublet_f1_scored_only": divide(2 * tp, 2 * tp + fp + fn),
        "auroc": float(roc_auc_score(
            doublet[scored], score[scored]
        )),
        "average_precision": float(average_precision_score(
            doublet[scored], score[scored]
        )),
        "clean_singlet_retention": float(
            (~removed[clean]).mean()
        ),
        "heterotypic_removal": float(removed[hetero].mean()),
        "homotypic_removal": float(removed[homo].mean()),
        "whole_pipeline_doublet_removal": float(
            removed[doublet].mean()
        ),
        "low_depth_removal": float(removed[low].mean()),
        "high_mitochondrial_removal": float(removed[mt].mean()),
        "overall_abnormality_removal": float(
            removed[abnormal].mean()
        ),
        "final_retained": int((~removed).sum()),
        "final_excluded": int(removed.sum()),
        "residual_doublets": int(np.sum(~removed & doublet)),
        "residual_doublet_fraction": divide(
            int(np.sum(~removed & doublet)),
            int((~removed).sum())
        ),
        "class_performance": class_results
    }

    result["target_checks"] = {
        "clean_retention_at_least_95_percent":
            result["clean_singlet_retention"] >= 0.95,
        "heterotypic_removal_at_least_80_percent":
            result["heterotypic_removal"] >= 0.80,
        "overall_removal_at_least_80_percent":
            result["overall_abnormality_removal"] >= 0.80,
        "auroc_at_least_0_85":
            result["auroc"] >= 0.85
    }

    result["meets_all_four_model_targets"] = all(
        result["target_checks"].values()
    )

    return result

baseline = evaluate(
    "doublet_score",
    "flag_doublet",
    "exclude"
)

candidate = evaluate(
    "hybrid_score",
    "hybrid_flag_doublet",
    "hybrid_exclude"
)

require(
    np.array_equal(
        data["hybrid_flag_doublet"].to_numpy(),
        scored & (
            data["hybrid_score"].to_numpy(dtype=float)
            > spec["threshold"]
        )
    ),
    "Frozen operating threshold not reproduced"
)

removed = data["hybrid_exclude"].to_numpy()

require(
    np.array_equal(
        data["hybrid_retain"].to_numpy(),
        ~removed
    ),
    "Contradictory retention decisions"
)

print("\n===== INDEPENDENT BASELINE =====")
print(json.dumps(baseline, indent=2))

print("\n===== INDEPENDENT HYBRID PERFORMANCE =====")
print(json.dumps(candidate, indent=2))

print("\n===== DONOR AND CELL-TYPE RETENTION =====")

subgroup_results = {}

for column in [
    "donor_id",
    "disease_group",
    "true_cell_type"
]:

    rows = []

    for name in sorted(data.loc[clean, column].unique()):

        mask = clean & (
            data[column].to_numpy() == name
        )

        rows.append({
            "group": str(name),
            "original_clean_singlets": int(mask.sum()),
            "retained_clean_singlets": int(
                np.sum(mask & ~removed)
            ),
            "clean_retention": float(
                (~removed[mask]).mean()
            )
        })

    table = pd.DataFrame(rows)

    table.to_csv(
        MODEL / f"retention_by_{column}.tsv",
        sep="\t",
        index=False
    )

    subgroup_results[column] = {
        "groups": len(rows),
        "minimum_clean_retention": float(
            table["clean_retention"].min()
        ),
        "maximum_clean_retention": float(
            table["clean_retention"].max()
        )
    }

    print(column)
    print(table.round(4).to_string(index=False))

all_donors = (
    data.loc[~removed, "donor_id"].nunique() == 18
)

basic_qc_results = {
    "low_depth_detection_sensitivity": float(
        data.loc[low, "flag_low_complexity"].mean()
    ),
    "mitochondrial_detection_sensitivity": float(
        data.loc[mt, "flag_high_mitochondrial"].mean()
    )
}

basic_qc_results["meets_original_basic_qc_targets"] = (
    basic_qc_results["low_depth_detection_sensitivity"] >= 0.85
    and basic_qc_results["mitochondrial_detection_sensitivity"] >= 0.95
)

require(
    digest(path) == EXPECTED_HASH,
    "Predictions changed during evaluation"
)

report = {
    "status": "independent_synthetic_performance_evaluated",
    "synthetic_only": True,
    "validation_cohort_seed": 180421,
    "validation_challenge_seed": 180422,
    "same_simulation_family": True,
    "evaluated_droplets": len(data),
    "evaluated_donors": 18,
    "method": spec["selected_method"],
    "threshold": spec["threshold"],
    "baseline": baseline,
    "candidate": candidate,
    "basic_qc": basic_qc_results,
    "subgroup_retention": subgroup_results,
    "all_donors_retained": bool(all_donors),
    "prediction_sha256": EXPECTED_HASH,
    "threshold_modified": False,
    "model_reselected": False,
    "stress_test_completed": True,
    "stress_thinning_seed": 180423,
    "approved_for_downstream_analysis": False,
    "approved_for_real_data": False
}

(MODEL / "independent_evaluation.json").write_text(
    json.dumps(report, indent=2, allow_nan=False) + "\n"
)

print("\n===== INDEPENDENT VALIDATION RESULT =====")
print(json.dumps(report, indent=2))
