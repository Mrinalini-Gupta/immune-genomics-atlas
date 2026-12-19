#!/usr/bin/env python3
"""Marker-based annotation of frozen synthetic cellular populations."""

import gc
import hashlib
import json
import subprocess
import sys

from pathlib import Path
from datetime import datetime, timezone

import anndata as ad
import numpy as np
import pandas as pd

from scipy import sparse

ROOT = Path.cwd().resolve()
RUN = Path(sys.argv[1]).resolve()

DISC = Path(sys.argv[2]).resolve()

HEAD = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()

ARMS = {
    "A_baseline_qc": 9001,
    "B_hybrid_qc": 8321,
    "C_clean_reference": 9000
}

TYPES = [
    "Macrophage",
    "Monocyte",
    "T_cell",
    "B_cell",
    "Fibroblast",
    "Endothelial"
]

MARGIN = 0.25
MIN_SUPPORT = 0.65
UNKNOWN = "Unclassified"

def require(ok, message):
    if not ok:
        raise RuntimeError(message)

def sha(path):
    h = hashlib.sha256()

    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(1048576), b""):
            h.update(block)

    return h.hexdigest()

def read(path):
    return json.loads(Path(path).read_text())

def write(path, value):
    Path(path).write_text(
        json.dumps(value, indent=2, allow_nan=False) + "\n"
    )

def git(*args):
    return subprocess.check_output(
        ["git", *args], cwd=ROOT, text=True
    ).strip()


def guard():

    require(
        git("rev-parse", "--show-toplevel") == str(ROOT)
        and git("rev-parse", "HEAD") == HEAD
        and not git("status", "--porcelain"),
        "Repository must remain clean at the initial commit"
    )

print("============================================================")
print("IMMUNEGENOMICS ATLAS")
print("CODE 18D.5A")
print("MARKER-BASED CELLULAR ANNOTATION")
print("NO INDIVIDUAL GROUND-TRUTH LABELS")
print("============================================================")

guard()

print("\n===== 1. VERIFY FROZEN DISCOVERY OUTPUTS =====")

manifest_path = DISC / "frozen_discovery_checksums.json"

require(
    sha(manifest_path)
    == read(DISC / "validation.json")["frozen_manifest_sha256"],
    "Frozen discovery manifest changed"
)

manifest = read(manifest_path)

require(len(manifest) == read(DISC / "validation.json")["frozen_artifacts"], "Unexpected discovery inventory")

def verify_discovery():

    for name, expected in manifest.items():

        path = DISC / name

        require(
            path.resolve() == path
            and path.is_relative_to(DISC)
            and sha(path) == expected,
            f"Discovery artifact changed: {name}"
        )

verify_discovery()

print("PASS: All discovery artifacts verified.")

print("\n===== 2. VERIFY LOCKED COMPUTATIONAL ENVIRONMENT =====")

prefix = Path(sys.prefix)

expected_packages = read(
    ROOT / "environments/singlecell-package-inventory.json"
)

def packages():

    records = [
        read(p)
        for p in (prefix / "conda-meta").glob("*.json")
    ]

    result = {
        r["name"]: {
            "version": r["version"],
            "build": r["build"],
            "platform": r["subdir"]
        }
        for r in records
    }

    require(
        len(records) == len(result),
        "Duplicate package records"
    )

    return result

require(
    packages() == expected_packages
    and len(expected_packages) == 171,
    "Locked environment differs"
)

def environments():

    return set(json.loads(
        subprocess.check_output(
            ["conda", "env", "list", "--json"],
            text=True
        )
    )["envs"])

env_before = environments()

require(bool(env_before), "Unexpected environment count")

histories = {
    Path(p) / "conda-meta/history":
        sha(Path(p) / "conda-meta/history")
    for p in env_before
}

print("PASS: All 171 package builds verified.")
print("PASS: Existing environment histories recorded.")

print("\n===== 3. DEFINE PREEXISTING SYNTHETIC MARKER PANELS =====")

panels = {
    name: [
        f"SYN_GENE_{gene:05d}"
        for gene in range(21 + 40*i, 61 + 40*i)
    ]
    for i, name in enumerate(TYPES)
}

all_markers = [
    gene
    for genes in panels.values()
    for gene in genes
]

require(
    len(all_markers) == len(set(all_markers)) == 240,
    "Marker inventory differs"
)

require(
    all(len(genes) == 40 for genes in panels.values()),
    "Incorrect marker-panel dimensions"
)

marker_rows = [
    {
        "cell_type": name,
        "gene_id": gene,
        "panel_origin": "predefined_synthetic_design"
    }
    for name, genes in panels.items()
    for gene in genes
]

pd.DataFrame(marker_rows).to_csv(
    RUN / "synthetic_marker_panels.tsv",
    sep="\t",
    index=False
)

configuration = {
    "synthetic_only": True,
    "marker_panels": panels,
    "markers_per_population": 40,
    "marker_populations": 6,
    "score": "mean_log1p_normalised_marker_expression",
    "cluster_aggregation": "equal_weight_represented_donors",
    "minimum_top_two_score_margin": MARGIN,
    "minimum_confident_cell_support": MIN_SUPPORT,
    "unclassified_label": UNKNOWN,
    "primary_annotation": "cluster_level",
    "secondary_annotation": "individual_cell",
    "forced_one_to_one_assignment": False,
    "individual_ground_truth_loaded": False,
    "clustering_evaluation_labels_used": False,
    "real_data_approved": False
}

write(RUN / "annotation_configuration.json", configuration)

print("PASS: Six predefined marker panels.")
print("PASS: 240 unique synthetic markers.")

def top_calls(matrix):

    require(
        matrix.ndim == 2
        and matrix.shape[1] == len(TYPES)
        and np.isfinite(matrix).all(),
        "Invalid marker-score matrix"
    )

    best = matrix.argmax(axis=1)

    sorted_scores = np.sort(matrix, axis=1)

    margins = (
        sorted_scores[:, -1] - sorted_scores[:, -2]
    )

    labels = np.asarray(TYPES, dtype=object)[best]

    calls = np.where(
        margins >= MARGIN,
        labels,
        UNKNOWN
    )

    return labels, margins, calls

results = {}
cluster_records = []

try:

    print("\n===== 4. ANNOTATE FROZEN CELLULAR POPULATIONS =====")

    for arm, expected_cells in ARMS.items():

        print("\n============================================")
        print("ANALYTICAL ARM:", arm)
        print("============================================")

        folder = RUN / arm
        folder.mkdir()

        a = ad.read_h5ad(
            DISC / arm / "discovery_processed.h5ad"
        )

        require(
            a.shape == (expected_cells, 3000)
            and a.obs_names.is_unique
            and a.var_names.is_unique
            and sparse.issparse(a.X)
            and a.obs["donor_id"].nunique() == 18
            and a.obs["primary_cluster"].nunique() == 6,
            "Unexpected discovery matrix"
        )

        require(
            "counts" in a.layers
            and sparse.issparse(a.layers["counts"])
            and a.layers["counts"].dtype.kind in "iu",
            "Original integer counts missing"
        )

        require(
            all(gene in a.var_names for gene in all_markers),
            "Expected synthetic marker genes missing"
        )

        require(
            np.isfinite(a.X.data).all()
            and np.all(a.X.data >= 0),
            "Invalid log-normalised expression"
        )

        require(
            not any(
                name in a.obs.columns
                for name in [
                    "true_cell_type",
                    "qc_class",
                    "true_doublet"
                ]
            ),
            "Ground-truth labels present in annotation matrix"
        )

        frozen = pd.read_csv(
            DISC / arm / "cluster_assignments.tsv",
            sep="\t",
            dtype=str,
            keep_default_na=False
        ).set_index("cell_id")

        require(
            frozen.index.is_unique
            and frozen.index.equals(a.obs_names)
            and np.array_equal(
                frozen["primary_cluster"].to_numpy(),
                a.obs["primary_cluster"].astype(str).to_numpy()
            ),
            "Frozen cluster assignments differ"
        )

        # Score all predefined markers using the complete
        # log-normalised matrix, not only PCA-selected HVGs.

        scores = np.column_stack([
            np.asarray(
                a.X[:, a.var_names.get_indexer(panels[name])]
                .mean(axis=1)
            ).ravel()
            for name in TYPES
        ]).astype(np.float64)

        top, margin, direct = top_calls(scores)

        frame = pd.DataFrame(
            scores,
            index=a.obs_names,
            columns=TYPES
        )

        frame.index.name = "cell_id"

        frame["donor_id"] = (
            a.obs["donor_id"].astype(str).to_numpy()
        )

        frame["primary_cluster"] = (
            a.obs["primary_cluster"].astype(str).to_numpy()
        )

        frame["cell_top_population"] = top
        frame["cell_marker_margin"] = margin
        frame["cell_marker_annotation"] = direct

        # Equal weighting across represented donors within
        # each cluster.

        donor_means = frame.groupby(
            ["primary_cluster", "donor_id"],
            observed=True
        )[TYPES].mean()

        balanced = donor_means.groupby(
            level=0
        ).mean()

        balanced.to_csv(
            folder / "donor_balanced_cluster_marker_scores.tsv",
            sep="\t"
        )

        frame.groupby(
            "primary_cluster", observed=True
        )[TYPES].mean().to_csv(
            folder / "pooled_cluster_marker_scores.tsv",
            sep="\t"
        )

        donor_means.to_csv(
            folder / "donor_cluster_marker_scores.tsv",
            sep="\t"
        )

        best, cluster_margins, proposed = top_calls(
            balanced[TYPES].to_numpy()
        )

        cluster_map = {}
        rows = []

        for i, cluster in enumerate(balanced.index):

            subset = frame[
                frame["primary_cluster"] == cluster
            ]

            candidate = str(best[i])

            support = float(
                (
                    subset["cell_marker_annotation"] == candidate
                ).mean()
            )

            confident = (
                proposed[i] != UNKNOWN
                and support >= MIN_SUPPORT
            )

            final_label = (
                candidate if confident else UNKNOWN
            )

            cluster_map[cluster] = final_label

            ordered = np.argsort(
                balanced.loc[cluster, TYPES].to_numpy()
            )

            runner_up = TYPES[int(ordered[-2])]

            row = {
                "arm": arm,
                "cluster": str(cluster),
                "cells": int(len(subset)),
                "donors": int(subset["donor_id"].nunique()),
                "top_population": candidate,
                "runner_up_population": runner_up,
                "top_marker_score": float(
                    balanced.loc[cluster, candidate]
                ),
                "runner_up_marker_score": float(
                    balanced.loc[cluster, runner_up]
                ),
                "marker_margin": float(cluster_margins[i]),
                "confident_cell_support": support,
                "cluster_annotation": final_label,
                "confidence_rule_passed": bool(confident)
            }

            rows.append(row)
            cluster_records.append(row)

        frame["cluster_annotation"] = (
            frame["primary_cluster"].map(cluster_map)
        )

        require(
            not frame["cluster_annotation"].isna().any(),
            "Missing cluster annotation"
        )

        frame["cell_cluster_annotation_agreement"] = (
            (frame["cell_marker_annotation"]
             == frame["cluster_annotation"])
            & (frame["cell_marker_annotation"] != UNKNOWN)
            & (frame["cluster_annotation"] != UNKNOWN)
        )

        frame["disease_group"] = (
            a.obs["disease_group"].astype(str).to_numpy()
        )

        frame["technical_batch"] = (
            a.obs["technical_batch"].astype(str).to_numpy()
        )

        frame.to_csv(
            folder / "frozen_annotation_predictions.tsv",
            sep="\t"
        )

        pd.DataFrame(rows).to_csv(
            folder / "cluster_annotation_summary.tsv",
            sep="\t",
            index=False
        )

        pd.crosstab(
            frame["cluster_annotation"],
            frame["cell_marker_annotation"]
        ).to_csv(
            folder / "cluster_vs_cell_annotation.tsv",
            sep="\t"
        )

        pd.crosstab(
            frame["donor_id"],
            frame["cluster_annotation"]
        ).to_csv(
            folder / "annotation_by_donor.tsv",
            sep="\t"
        )

        direct_unknown = int(
            (frame["cell_marker_annotation"] == UNKNOWN).sum()
        )

        cluster_unknown = int(
            (frame["cluster_annotation"] == UNKNOWN).sum()
        )

        result = {
            "cells": expected_cells,
            "clusters": len(rows),
            "confidently_annotated_clusters": sum(
                r["confidence_rule_passed"] for r in rows
            ),
            "distinct_assigned_populations": len(
                set(cluster_map.values()) - {UNKNOWN}
            ),
            "cluster_annotation_counts": {
                str(k): int(v)
                for k, v in frame[
                    "cluster_annotation"
                ].value_counts().items()
            },
            "direct_cell_unclassified": direct_unknown,
            "direct_cell_annotation_coverage":
                1 - direct_unknown / expected_cells,
            "cluster_annotation_unclassified": cluster_unknown,
            "cluster_annotation_coverage":
                1 - cluster_unknown / expected_cells,
            "confident_cell_cluster_agreement": float(
                frame["cell_cluster_annotation_agreement"].mean()
            ),
            "minimum_cluster_marker_margin": min(
                r["marker_margin"] for r in rows
            ),
            "minimum_confident_cell_support": min(
                r["confident_cell_support"] for r in rows
            ),
            "individual_ground_truth_loaded": False
        }

        write(folder / "annotation_results.json", result)

        results[arm] = result

        print(pd.DataFrame(rows)[[
            "cluster",
            "cells",
            "cluster_annotation",
            "marker_margin",
            "confident_cell_support"
        ]].to_string(index=False))

        print(json.dumps(result, indent=2))

        del a, frame, scores
        gc.collect()

    require(
        len(cluster_records) == 18,
        "Unexpected cluster annotation inventory"
    )

    pd.DataFrame(cluster_records).to_csv(
        RUN / "all_cluster_annotations.tsv",
        sep="\t",
        index=False
    )

    print("\n===== 5. VERIFY ORIGINAL STATE PRESERVED =====")

    verify_discovery()

    require(
        packages() == expected_packages
        and environments() == env_before,
        "Computational environment changed"
    )

    for path, expected in histories.items():
        require(
            sha(path) == expected,
            "Conda environment history changed"
        )

    guard()

    print("PASS: All frozen discovery artifacts preserved.")
    print("PASS: Existing computational environments preserved.")
    print("PASS: Published repository unchanged.")

    print("\n===== 6. FREEZE ANNOTATION PREDICTIONS =====")

    checksums = {
        str(path.relative_to(RUN)): sha(path)
        for path in sorted(RUN.rglob("*"))
        if path.is_file()
        and path.name != "execution.log"
    }

    write(
        RUN / "frozen_annotation_checksums.json",
        checksums
    )

    summary = {
        "status": "single_cell_annotation_predictions_frozen",
        "audit_utc": datetime.now(timezone.utc).isoformat(),
        "published_commit": HEAD,
        "synthetic_only": True,
        "analytical_arms": 3,
        "total_annotation_records": sum(ARMS.values()),
        "clusters_evaluated": 18,
        "marker_populations": 6,
        "predefined_marker_genes": 240,
        "minimum_marker_margin": MARGIN,
        "minimum_confident_cell_support": MIN_SUPPORT,
        "arm_results": results,
        "individual_ground_truth_loaded": False,
        "clustering_evaluation_labels_used": False,
        "annotation_accuracy_evaluated": False,
        "clustering_modified": False,
        "frozen_discovery_artifacts_preserved": read(DISC / "validation.json")["frozen_artifacts"],
        "frozen_annotation_artifacts": len(checksums),
        "frozen_manifest_sha256": sha(
            RUN / "frozen_annotation_checksums.json"
        ),
        "environment_histories_preserved": len(env_before),
        "real_data_approved": False,
        "repository_unchanged": True,
        "git_commit_performed": False,
        "github_push_performed": False
    }

    write(RUN / "validation.json", summary)

    print("\n===== FINAL ANNOTATION SUMMARY =====")
    print(json.dumps(summary, indent=2))

    print("\nAnnotation checkpoint:", RUN.relative_to(ROOT))

except Exception as error:

    write(
        RUN / "failure_report.json",
        {
            "status": "cellular_annotation_review_required",
            "error": str(error)
        }
    )

    print("Diagnostic checkpoint:", RUN.relative_to(ROOT))
    raise

print("\n============================================================")
print("MARKER-BASED CELLULAR ANNOTATION COMPLETED")
print("THREE ANALYTICAL ARMS PROCESSED")
print("18 CLUSTERS EVALUATED")
print("26,322 ANNOTATION RECORDS GENERATED")
print("DONOR-BALANCED MARKER SCORING COMPLETED")
print("ANNOTATION PREDICTIONS FROZEN")
print("INDIVIDUAL GROUND TRUTH NOT USED")
print("INDEPENDENT ANNOTATION EVALUATION REQUIRED")
print("NO TRACKED FILES MODIFIED")
print("NO COMMIT OR GITHUB PUSH PERFORMED")
print("============================================================")

