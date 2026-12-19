#!/usr/bin/env python3
"""Evaluate frozen synthetic single-cell clustering assignments."""

import hashlib
import itertools
import json
import subprocess
import sys

from pathlib import Path
from datetime import datetime, timezone

import numpy as np
import pandas as pd

from sklearn.metrics import (
    adjusted_rand_score,
    normalized_mutual_info_score,
    homogeneity_completeness_v_measure
)

ROOT = Path.cwd().resolve()
RUN = Path(sys.argv[1]).resolve()

DISC = Path(sys.argv[2]).resolve()
IND = Path(sys.argv[3]).resolve()

HEAD = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()

PRIMARY = "leiden_r0p5_s180431"

ARMS = {
    "A_baseline_qc": 9001,
    "B_hybrid_qc": 8321,
    "C_clean_reference": 9000
}

TYPES = {
    "Macrophage",
    "Monocyte",
    "T_cell",
    "B_cell",
    "Fibroblast",
    "Endothelial"
}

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

def table(path):
    df = pd.read_csv(
        path, sep="\t", dtype=str, keep_default_na=False
    ).set_index("cell_id")

    require(
        df.index.is_unique,
        f"Duplicate cell identifiers: {path.name}"
    )

    return df

def save_table(df, name, index=True):
    df.to_csv(
        RUN / name, sep="\t", index=index
    )

print("============================================================")
print("CODE 18D.4B")
print("FROZEN CELLULAR DISCOVERY EVALUATION")
print("NO CLUSTERING OR THRESHOLD OPTIMISATION")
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

require(len(manifest) == read(DISC / "validation.json")["frozen_artifacts"], "Unexpected artifact inventory")

def verify_discovery():
    for name, expected in manifest.items():
        path = DISC / name
        require(
            path.resolve() == path
            and path.is_relative_to(DISC)
            and sha(path) == expected,
            f"Frozen artifact changed: {name}"
        )

verify_discovery()

prior = read(DISC / "validation.json")

require(
    prior["status"] == "single_cell_discovery_predictions_frozen"
    and prior["analytical_arms"] == 3
    and prior["leiden_partitions_evaluated"] == 36
    and prior["all_raw_counts_preserved"]
    and not prior["ground_truth_loaded"],
    "Unexpected discovery state"
)

print("PASS: All frozen discovery artifacts verified.")

print("\n===== 2. VERIFY LOCKED ENVIRONMENT =====")

prefix = Path(sys.prefix)

records = [
    read(p)
    for p in (prefix / "conda-meta").glob("*.json")
]

installed = {
    r["name"]: {
        "version": r["version"],
        "build": r["build"],
        "platform": r["subdir"]
    }
    for r in records
}

require(
    len(records) == len(installed) == 171
    and installed == read(
        ROOT / "environments/singlecell-package-inventory.json"
    ),
    "Locked environment differs"
)

print("PASS: All 171 package builds verified.")

print("\n===== 3. LOAD SEPARATE SYNTHETIC GROUND TRUTH =====")

truth_anchors = {
    "clean/cell_ground_truth.tsv":
        "e61f954ad48d81d2be59003eaa821c941ad9492e03a2db8cac3149771156a68b",

    "challenge/challenge_ground_truth.tsv":
        "2d13cfb677c38b0025a268c9ef944ba0d93c7ec240db96f9f4206e085ee6be10"
}

def verify_truth():
    for name, expected in truth_anchors.items():
        require(
            sha(IND / name) == expected,
            f"Ground-truth checksum changed: {name}"
        )

verify_truth()

clean_truth = table(IND / "clean/cell_ground_truth.tsv")

challenge_truth = table(
    IND / "challenge/challenge_ground_truth.tsv"
)

require(
    len(clean_truth) == 9000
    and len(challenge_truth) == 9540
    and set(clean_truth["true_cell_type"]) == TYPES,
    "Unexpected ground-truth inventory"
)

expected_classes = {
    "clean_singlet": 8550,
    "low_depth": 270,
    "high_mitochondrial": 180,
    "heterotypic_doublet": 360,
    "homotypic_doublet": 180
}

require(
    challenge_truth["qc_class"].value_counts().to_dict()
    == expected_classes,
    "Challenge class inventory differs"
)

clean_truth["qc_class"] = "clean_singlet"
clean_truth["source_cell_id"] = clean_truth.index

print("PASS: Separate ground truth verified.")

def metrics(truth, labels):

    truth = np.asarray(truth)
    labels = np.asarray(labels)

    require(
        len(truth) == len(labels) and len(truth) > 0,
        "Invalid metric input"
    )

    ct = pd.crosstab(truth, labels)

    h, c, v = homogeneity_completeness_v_measure(
        truth, labels
    )

    return {
        "cells_evaluated": int(len(truth)),
        "ari": float(adjusted_rand_score(truth, labels)),
        "nmi": float(normalized_mutual_info_score(
            truth, labels, average_method="arithmetic"
        )),
        "homogeneity": float(h),
        "completeness": float(c),
        "v_measure": float(v),
        "purity": float(ct.max(axis=0).sum() / len(truth))
    }

print("\n===== 4. EVALUATE FROZEN PARTITIONS =====")

joined = {}
results = {}
partition_rows = []
cluster_rows = []
donor_rows = []

for arm, expected_size in ARMS.items():

    print("\n============================================")
    print("ANALYTICAL ARM:", arm)
    print("============================================")

    assignments = table(
        DISC / arm / "cluster_assignments.tsv"
    )

    truth = (
        clean_truth
        if arm == "C_clean_reference"
        else challenge_truth
    )

    require(
        len(assignments) == expected_size
        and assignments.index.isin(truth.index).all(),
        "Unexpected assignment inventory"
    )

    aligned = truth.loc[assignments.index]

    require(
        assignments["donor_id"].equals(aligned["donor_id"]),
        "Donor identity mismatch"
    )

    df = assignments.join(
        aligned[[
            "true_cell_type",
            "qc_class",
            "source_cell_id"
        ]],
        validate="one_to_one"
    )

    require(
        df["primary_cluster"].equals(df[PRIMARY]),
        "Primary clustering differs"
    )

    keys = [
        f"leiden_r{str(r).replace('.', 'p')}_s{s}"
        for r in [0.3, 0.5, 0.8, 1.0]
        for s in [180431, 180432, 180433]
    ]

    require(
        set(keys).issubset(df.columns),
        "Frozen partition missing"
    )

    clean = df[df["qc_class"] == "clean_singlet"]

    require(
        set(clean["true_cell_type"]) == TYPES,
        "Clean population inventory differs"
    )

    for key in keys:

        partition_rows.append({
            "arm": arm,
            "partition": key,
            "primary": key == PRIMARY,
            **metrics(clean["true_cell_type"], clean[key])
        })

    primary_metrics = metrics(
        clean["true_cell_type"],
        clean["primary_cluster"]
    )

    contingency = pd.crosstab(
        clean["true_cell_type"],
        clean["primary_cluster"]
    )

    save_table(
        contingency,
        f"{arm}_clean_type_contingency.tsv"
    )

    save_table(
        pd.crosstab(
            df["qc_class"], df["primary_cluster"]
        ),
        f"{arm}_qc_class_contingency.tsv"
    )

    save_table(
        pd.crosstab(
            df["donor_id"], df["primary_cluster"]
        ),
        f"{arm}_donor_contingency.tsv"
    )

    # Post-hoc cluster interpretation for evaluation only.
    # These dominant truth labels are not annotation predictions.

    for cluster, subset in df.groupby("primary_cluster"):

        clean_subset = subset[
            subset["qc_class"] == "clean_singlet"
        ]

        type_counts = clean_subset[
            "true_cell_type"
        ].value_counts()

        doublets = subset["qc_class"].isin([
            "heterotypic_doublet",
            "homotypic_doublet"
        ])

        cluster_rows.append({
            "arm": arm,
            "cluster": cluster,
            "droplets": len(subset),
            "clean_singlets": len(clean_subset),
            "dominant_true_type": (
                str(type_counts.index[0])
                if len(type_counts) else "undefined"
            ),
            "clean_cluster_purity": (
                float(type_counts.iloc[0] / len(clean_subset))
                if len(clean_subset) else None
            ),
            "doublets": int(doublets.sum()),
            "doublet_fraction": float(doublets.mean()),
            "low_depth_cells": int(
                (subset["qc_class"] == "low_depth").sum()
            ),
            "donors_represented": int(
                subset["donor_id"].nunique()
            ),
            "largest_donor_fraction": float(
                subset["donor_id"]
                .value_counts(normalize=True).max()
            )
        })

    for donor, subset in clean.groupby("donor_id"):

        donor_rows.append({
            "arm": arm,
            "donor_id": donor,
            **metrics(
                subset["true_cell_type"],
                subset["primary_cluster"]
            )
        })

    residual = int(df["qc_class"].isin([
        "heterotypic_doublet",
        "homotypic_doublet"
    ]).sum())

    results[arm] = {
        "total_droplets": len(df),
        "clean_singlets": len(clean),
        "primary_clean_metrics": primary_metrics,
        "residual_doublets": residual,
        "residual_doublet_fraction": residual / len(df),
        "donors": int(df["donor_id"].nunique()),
        "primary_clusters": int(df["primary_cluster"].nunique())
    }

    joined[arm] = df

    print(json.dumps(results[arm], indent=2))

require(
    len(partition_rows) == 36
    and len(cluster_rows) == 18
    and len(donor_rows) == 54,
    "Unexpected evaluation inventory"
)

save_table(
    pd.DataFrame(partition_rows),
    "all_partition_performance.tsv",
    index=False
)

save_table(
    pd.DataFrame(cluster_rows),
    "cluster_composition_and_purity.tsv",
    index=False
)

save_table(
    pd.DataFrame(donor_rows),
    "donor_level_clustering_performance.tsv",
    index=False
)

print("\n===== 5. MATCH THE SAME CLEAN CELLS ACROSS ARMS =====")

matched = {}

for arm, df in joined.items():

    subset = df[
        df["qc_class"] == "clean_singlet"
    ].copy()

    subset = subset.set_index("source_cell_id")

    require(
        subset.index.is_unique
        and not (subset.index == "").any(),
        "Invalid source cell crosswalk"
    )

    matched[arm] = subset

common = sorted(
    set.intersection(
        *[set(df.index) for df in matched.values()]
    )
)

require(len(common) > 0, "No shared clean cells")

reference = matched["C_clean_reference"].loc[common]

matched_results = {}

for arm, df in matched.items():

    same = df.loc[common]

    require(
        same["true_cell_type"].equals(
            reference["true_cell_type"]
        )
        and same["donor_id"].equals(
            reference["donor_id"]
        ),
        "Matched biological identities differ"
    )

    matched_results[arm] = metrics(
        same["true_cell_type"],
        same["primary_cluster"]
    )

pairwise = []

for first, second in itertools.combinations(ARMS, 2):

    a = matched[first].loc[common, "primary_cluster"]
    b = matched[second].loc[common, "primary_cluster"]

    pairwise.append({
        "first_arm": first,
        "second_arm": second,
        "shared_clean_cells": len(common),
        "partition_ari": float(adjusted_rand_score(a, b)),
        "partition_nmi": float(
            normalized_mutual_info_score(a, b)
        )
    })

save_table(
    pd.DataFrame(pairwise),
    "matched_cell_partition_agreement.tsv",
    index=False
)

print("Matched clean cells:", len(common))
print(json.dumps(matched_results, indent=2))
print(pd.DataFrame(pairwise).to_string(index=False))

print("\n===== 6. EVALUATE RESOLUTION SENSITIVITY =====")

partitions = pd.DataFrame(partition_rows)

resolution_summary = partitions.groupby([
    "arm", partitions["partition"].str.split("_").str[1]
])["ari"].agg(["min", "mean", "max"])

save_table(
    resolution_summary,
    "resolution_accuracy_summary.tsv"
)

print(resolution_summary.round(6).to_string())

print("\n===== 7. VERIFY ORIGINAL STATE PRESERVED =====")

verify_discovery()
verify_truth()
guard()

print("PASS: Frozen clustering outputs unchanged.")
print("PASS: Original ground truth unchanged.")
print("PASS: Published repository unchanged.")

checksums = {
    p.name: sha(p)
    for p in sorted(RUN.iterdir())
    if p.is_file() and p.suffix in {".py", ".tsv"}
}

summary = {
    "status": "single_cell_clustering_evaluation_review_ready",
    "audit_utc": datetime.now(timezone.utc).isoformat(),
    "published_commit": HEAD,
    "synthetic_only": True,
    "frozen_discovery_artifacts_verified": read(DISC / "validation.json")["frozen_artifacts"],
    "partitions_evaluated": 36,
    "primary_resolution": 0.5,
    "primary_seed": 180431,
    "primary_partition_changed": False,
    "ground_truth_used_only_for_evaluation": True,
    "cell_type_annotations_created": False,
    "arm_results": results,
    "shared_clean_cells": len(common),
    "matched_cell_metrics": matched_results,
    "matched_partition_agreement": pairwise,
    "real_data_approved": False,
    "hybrid_model_approved": False,
    "repository_unchanged": True,
    "git_commit_performed": False,
    "github_push_performed": False,
    "output_checksums": checksums
}

write(RUN / "validation.json", summary)

print("\n===== FINAL CLUSTERING EVALUATION =====")
print(json.dumps(summary, indent=2))

print("\nCheckpoint:", RUN.relative_to(ROOT))

print("============================================================")
print("FROZEN CLUSTERING EVALUATION COMPLETED")
print("36 PARTITIONS EVALUATED AGAINST SYNTHETIC TRUTH")
print("MATCHED-CELL ANALYSIS COMPLETED")
print("NO CLUSTERING PARAMETERS CHANGED")
print("CELL-TYPE ANNOTATION STILL REQUIRED")
print("NO COMMIT OR GITHUB PUSH PERFORMED")
print("============================================================")

