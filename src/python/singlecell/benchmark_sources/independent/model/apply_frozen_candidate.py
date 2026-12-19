
import hashlib
import json
import runpy
import sys

from pathlib import Path

import numpy as np
import pandas as pd

RUN = Path(sys.argv[1])
MODEL = RUN / "model"
QC = RUN / "qc"

spec = json.loads(
    (MODEL / "frozen_candidate_specification.json").read_text()
)

def require(condition, message):
    if not condition:
        raise RuntimeError(message)

def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

require(
    digest(MODEL / "develop_hybrid_doublet_score.py")
    == spec["score_source_sha256"],
    "Scoring source integrity failure"
)

# Import only the existing truth-free scoring function.

module = runpy.run_path(
    str(MODEL / "develop_hybrid_doublet_score.py"),
    run_name="frozen_scoring_module"
)

build_scores = module["build_scores"]

pred = pd.read_csv(
    QC / "qc_predictions.tsv",
    sep="\t",
    float_precision="round_trip"
)

thresholds = pd.read_csv(
    QC / "donor_qc_thresholds.tsv",
    sep="\t",
    float_precision="round_trip"
).set_index("donor_id")

require(
    len(pred) == 9540
    and pred["cell_id"].is_unique
    and thresholds.index.is_unique
    and len(thresholds) == 18,
    "Invalid independent prediction inventory"
)

for field in [
    "flag_basic_qc",
    "doublet_scored",
    "flag_doublet",
    "exclude",
    "flag_low_complexity",
    "flag_high_mitochondrial"
]:
    require(
        pred[field].dtype.kind == "b",
        f"Invalid Boolean field: {field}"
    )

scores = build_scores(
    pred,
    thresholds,
    spec["scoring_configuration"]
)

scored = pred["doublet_scored"].to_numpy()
basic = pred["flag_basic_qc"].to_numpy()

aligned = scores.set_index("cell_id").loc[
    pred.loc[scored, "cell_id"]
]

method = spec["selected_method"]
threshold = spec["threshold"]

full_score = np.full(len(pred), np.nan)
full_score[scored] = aligned[method].to_numpy()

calls = scored & (full_score > threshold)
excluded = basic | calls

pred["hybrid_score"] = full_score
pred["hybrid_flag_doublet"] = calls
pred["hybrid_exclude"] = excluded
pred["hybrid_retain"] = ~excluded

pred.to_csv(
    MODEL / "independent_predictions.tsv",
    sep="\t",
    index=False
)

report = {
    "status": "fixed_candidate_predictions_completed",
    "method": method,
    "threshold": threshold,
    "scrublet_weight": spec["scrublet_weight"],
    "scored_droplets": int(scored.sum()),
    "predicted_doublets": int(calls.sum()),
    "retained_droplets": int((~excluded).sum()),
    "ground_truth_loaded": False,
    "threshold_modified": False,
    "model_reselected": False
}

(MODEL / "prediction_results.json").write_text(
    json.dumps(report, indent=2, allow_nan=False) + "\n"
)

print(json.dumps(report, indent=2))
