"""Compare historical and freshly generated synthetic predictions."""

import hashlib
import json
import sys

from pathlib import Path

import numpy as np
import pandas as pd

OLD_DISC = Path(sys.argv[1])
OLD_ANN = Path(sys.argv[2])
REPLAY = Path(sys.argv[3])
OUT = Path(sys.argv[4])

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

arms = {
    "A_baseline_qc": 9001,
    "B_hybrid_qc": 8321,
    "C_clean_reference": 9000
}

results = {}

for arm, n in arms.items():

    print("\nCOMPARE:", arm)

    old_cluster = OLD_DISC / arm / "cluster_assignments.tsv"

    new_cluster = (
        REPLAY / "discovery" / arm / "cluster_assignments.tsv"
    )

    a = pd.read_csv(old_cluster, sep="\t", dtype=str)
    b = pd.read_csv(new_cluster, sep="\t", dtype=str)

    if not (
        len(a) == len(b) == n
        and a["cell_id"].is_unique
        and b["cell_id"].is_unique
    ):
        raise RuntimeError("Unexpected clustering inventory")

    a = a.set_index("cell_id").sort_index()
    b = b.set_index("cell_id").sort_index()

    pd.testing.assert_frame_equal(a, b)

    partitions = [
        name for name in a.columns
        if name.startswith("leiden_")
    ]

    if len(partitions) != 12:
        raise RuntimeError("Unexpected partition inventory")

    old_annotation = (
        OLD_ANN / arm / "frozen_annotation_predictions.tsv"
    )

    new_annotation = (
        REPLAY / "annotation" / arm /
        "frozen_annotation_predictions.tsv"
    )

    a = pd.read_csv(old_annotation, sep="\t")
    b = pd.read_csv(new_annotation, sep="\t")

    if not (
        len(a) == len(b) == n
        and a["cell_id"].is_unique
        and b["cell_id"].is_unique
    ):
        raise RuntimeError("Unexpected annotation inventory")

    a = a.set_index("cell_id").sort_index()
    b = b.set_index("cell_id").sort_index()

    pd.testing.assert_frame_equal(
        a, b,
        check_dtype=False,
        check_exact=False,
        rtol=0,
        atol=1e-8
    )

    for name in [
        "cluster_annotation",
        "cell_marker_annotation"
    ]:
        pd.testing.assert_series_equal(
            a[name], b[name],
            check_dtype=False
        )

    fields = [
        "Macrophage", "Monocyte", "T_cell",
        "B_cell", "Fibroblast", "Endothelial",
        "cell_marker_margin"
    ]

    maximum_difference = float(np.max(np.abs(
        a[fields].to_numpy() - b[fields].to_numpy()
    )))

    results[arm] = {
        "cells_compared": n,
        "leiden_partitions_compared": 12,
        "cluster_assignments_identical": True,
        "annotation_labels_identical": True,
        "marker_scores_reproduced": True,
        "maximum_marker_score_difference":
            maximum_difference,
        "cluster_table_byte_identical":
            sha(old_cluster) == sha(new_cluster),
        "annotation_table_byte_identical":
            sha(old_annotation) == sha(new_annotation)
    }

    print(json.dumps(results[arm], indent=2))

summary = {
    "cell_level_replay_verified": True,
    "cells_compared": sum(arms.values()),
    "partitions_compared": 36,
    "partition_cell_assignments_compared":
        sum(arms.values()) * 12,
    "annotation_label_comparisons":
        sum(arms.values()) * 2,
    "arm_results": results
}

OUT.write_text(
    json.dumps(summary, indent=2, allow_nan=False) + "\n"
)

print(json.dumps(summary, indent=2))
