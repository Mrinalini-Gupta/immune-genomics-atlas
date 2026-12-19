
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
TRUTH = Path(sys.argv[2])
EXPECTED_HASH = sys.argv[3]

def require(condition, message):
    if not condition:
        raise RuntimeError(message)

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

pred_path = RUN / "qc_predictions.tsv"

require(
    digest(pred_path) == EXPECTED_HASH,
    "Prediction checksum changed"
)

pred = pd.read_csv(pred_path, sep="\t")

truth = pd.read_csv(
    TRUTH, sep="\t", keep_default_na=False
)

require(
    len(pred) == len(truth) == 9540
    and pred["cell_id"].is_unique
    and truth["cell_id"].is_unique
    and set(pred["cell_id"]) == set(truth["cell_id"]),
    "Prediction and truth identities differ"
)

joined = pred.merge(
    truth[[
        "cell_id", "donor_id",
        "true_cell_type", "qc_class"
    ]],
    on="cell_id",
    validate="one_to_one",
    suffixes=("", "_truth")
)

require(
    len(joined) == 9540
    and joined["donor_id"].equals(joined["donor_id_truth"]),
    "Invalid ground-truth join"
)

classes = {
    "clean_singlet": 8550,
    "low_depth": 270,
    "high_mitochondrial": 180,
    "heterotypic_doublet": 360,
    "homotypic_doublet": 180
}

require(
    joined["qc_class"].value_counts().to_dict() == classes,
    "Unexpected ground-truth class counts"
)

for column in [
    "flag_low_counts", "flag_low_genes",
    "flag_low_complexity", "flag_high_mitochondrial",
    "flag_basic_qc", "doublet_scored",
    "flag_doublet", "exclude", "retain"
]:
    require(
        joined[column].dtype.kind == "b",
        f"Invalid Boolean field: {column}"
    )

def divide(a, b):
    return float(a / b) if b else None

def metrics(actual, predicted):
    a = np.asarray(actual, dtype=bool)
    p = np.asarray(predicted, dtype=bool)

    require(a.shape == p.shape, "Metric shape mismatch")

    tp = int(np.sum(a & p))
    tn = int(np.sum(~a & ~p))
    fp = int(np.sum(~a & p))
    fn = int(np.sum(a & ~p))

    return {
        "evaluated": len(a),
        "true_positive": tp,
        "true_negative": tn,
        "false_positive": fp,
        "false_negative": fn,
        "sensitivity": divide(tp, tp + fn),
        "specificity": divide(tn, tn + fp),
        "precision": divide(tp, tp + fp),
        "negative_predictive_value": divide(tn, tn + fn),
        "f1": divide(2 * tp, 2 * tp + fp + fn),
        "accuracy": divide(tp + tn, len(a)),
        "false_positive_rate": divide(fp, fp + tn)
    }

is_doublet = joined["qc_class"].isin([
    "heterotypic_doublet", "homotypic_doublet"
]).to_numpy()

is_low_quality = joined["qc_class"].isin([
    "low_depth", "high_mitochondrial"
]).to_numpy()

is_abnormal = (
    joined["qc_class"] != "clean_singlet"
).to_numpy()

scored = joined["doublet_scored"].to_numpy()
excluded = joined["exclude"].to_numpy()
calls = joined["flag_doublet"].to_numpy()

require(
    np.array_equal(joined["retain"].to_numpy(), ~excluded),
    "Contradictory filtering decisions"
)

print("\n===== EVALUATION A: CONFUSION MATRICES =====")

performance = {
    "low_depth_detection": metrics(
        joined["qc_class"] == "low_depth",
        joined["flag_low_complexity"]
    ),
    "mitochondrial_detection": metrics(
        joined["qc_class"] == "high_mitochondrial",
        joined["flag_high_mitochondrial"]
    ),
    "basic_qc_low_quality_detection": metrics(
        is_low_quality,
        joined["flag_basic_qc"]
    ),
    "scrublet_scored_droplets_only": metrics(
        is_doublet[scored], calls[scored]
    ),
    "whole_pipeline_doublet_removal": metrics(
        is_doublet, excluded
    ),
    "whole_pipeline_abnormality_removal": metrics(
        is_abnormal, excluded
    )
}

for name, result in performance.items():
    print(name)
    print(json.dumps(result, indent=2))

print("\n===== EVALUATION B: DOUBLE SCORE DISCRIMINATION =====")

scores = joined.loc[scored, "doublet_score"].to_numpy(dtype=float)
labels = is_doublet[scored]

require(
    np.all(np.isfinite(scores))
    and len(np.unique(labels)) == 2,
    "Invalid doublet discrimination inputs"
)

auroc = float(roc_auc_score(labels, scores))
ap = float(average_precision_score(labels, scores))

print("Scrublet AUROC:", auroc)
print("Scrublet average precision:", ap)
print("Scored doublet prevalence:", float(labels.mean()))

print("\n===== EVALUATION C: CLASS-SPECIFIC RETENTION =====")

class_rows = []

for name, total in classes.items():

    mask = (joined["qc_class"] == name).to_numpy()

    scored_n = int(np.sum(mask & scored))
    called_n = int(np.sum(mask & calls))
    removed_n = int(np.sum(mask & excluded))

    row = {
        "qc_class": name,
        "original": total,
        "basic_qc_excluded": int(np.sum(
            mask & joined["flag_basic_qc"].to_numpy()
        )),
        "scrublet_scored": scored_n,
        "scrublet_flagged": called_n,
        "scrublet_flag_rate_among_scored": divide(
            called_n, scored_n
        ),
        "final_excluded": removed_n,
        "final_retained": total - removed_n,
        "final_exclusion_fraction": removed_n / total
    }

    class_rows.append(row)
    print(json.dumps(row))

class_table = pd.DataFrame(class_rows)

class_table.to_csv(
    RUN / "qc_class_performance.tsv",
    sep="\t", index=False
)

require(
    int(class_table["original"].sum()) == 9540
    and int(class_table["final_excluded"].sum()) == int(excluded.sum())
    and int(class_table["final_retained"].sum()) == int((~excluded).sum()),
    "Class accounting failed"
)

print("\n===== EVALUATION D: DONOR-LEVEL PERFORMANCE =====")

donor_rows = []

for donor, subset in joined.groupby("donor_id"):
    row = metrics(
        subset["qc_class"] != "clean_singlet",
        subset["exclude"]
    )

    row["donor_id"] = str(donor)
    row["disease_group"] = str(subset["disease_group"].iloc[0])
    row["retained"] = int(subset["retain"].sum())

    donor_rows.append(row)

    print(
        donor,
        "| Retained:", row["retained"],
        "| Sensitivity:", round(row["sensitivity"], 4),
        "| Specificity:", round(row["specificity"], 4)
    )

donor_table = pd.DataFrame(donor_rows)

require(len(donor_table) == 18, "Incomplete donor evaluation")

donor_table.to_csv(
    RUN / "donor_qc_performance.tsv",
    sep="\t", index=False
)

print("\n===== EVALUATION E: GROUP AND CELL-TYPE RETENTION =====")

group_rows = []

for group, subset in joined.groupby("disease_group"):
    clean = subset[subset["qc_class"] == "clean_singlet"]

    row = {
        "disease_group": str(group),
        "original_droplets": len(subset),
        "retained_droplets": int(subset["retain"].sum()),
        "clean_singlets": len(clean),
        "retained_clean_singlets": int(clean["retain"].sum()),
        "clean_singlet_retention": float(clean["retain"].mean())
    }

    group_rows.append(row)
    print(json.dumps(row))

pd.DataFrame(group_rows).to_csv(
    RUN / "disease_group_retention.tsv",
    sep="\t", index=False
)

clean_only = joined[joined["qc_class"] == "clean_singlet"]

type_rows = []

for cell_type, subset in clean_only.groupby("true_cell_type"):
    row = {
        "cell_type": str(cell_type),
        "clean_singlets": len(subset),
        "retained_clean_singlets": int(subset["retain"].sum()),
        "retention_fraction": float(subset["retain"].mean())
    }

    type_rows.append(row)
    print(json.dumps(row))

pd.DataFrame(type_rows).to_csv(
    RUN / "clean_cell_type_retention.tsv",
    sep="\t", index=False
)

joined.to_csv(
    RUN / "qc_predictions_with_truth.tsv",
    sep="\t", index=False
)

require(
    digest(pred_path) == EXPECTED_HASH,
    "Frozen predictions changed"
)

report = {
    "status": "synthetic_qc_performance_evaluated",
    "synthetic_only": True,
    "evaluated_droplets": 9540,
    "evaluated_donors": 18,
    "scored_droplets": int(scored.sum()),
    "scored_true_doublets": int(labels.sum()),
    "unscored_true_doublets": int(np.sum(is_doublet & ~scored)),
    "scrublet_auroc": auroc,
    "scrublet_average_precision": ap,
    "average_precision_prevalence_baseline": float(labels.mean()),
    "classification_metrics": performance,
    "class_performance": class_rows,
    "disease_group_retention": group_rows,
    "clean_cell_type_retention": type_rows,
    "clean_singlet_retention": float(clean_only["retain"].mean()),
    "donor_macro_mean_sensitivity": float(
        donor_table["sensitivity"].mean()
    ),
    "donor_macro_mean_specificity": float(
        donor_table["specificity"].mean()
    ),
    "prediction_sha256": EXPECTED_HASH,
    "frozen_predictions_preserved": True,
    "thresholds_tuned_after_truth_access": False,
    "performance_measured": True,
    "predefined_accuracy_acceptance_gate": False,
    "external_validation_performed": False,
    "real_data_accuracy_established": False
}

(RUN / "qc_evaluation.json").write_text(
    json.dumps(report, indent=2, allow_nan=False) + "\n"
)

print(json.dumps(report, indent=2))
print("PASS: Independent performance evaluation completed.")
