#!/usr/bin/env python3
"""Evaluate frozen synthetic cellular annotations."""

import hashlib
import itertools
import json
import subprocess
import sys

from pathlib import Path
from datetime import datetime, timezone

import numpy as np
import pandas as pd

from sklearn.metrics import precision_recall_fscore_support

ROOT = Path.cwd().resolve()
RUN = Path(sys.argv[1]).resolve()

HEAD = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()

ANN = Path(sys.argv[3]).resolve()
DISC = Path(sys.argv[2]).resolve()
IND = Path(sys.argv[4]).resolve()

ARMS = {
    "A_baseline_qc": 9001,
    "B_hybrid_qc": 8321,
    "C_clean_reference": 9000
}

TYPES = [
    "Macrophage", "Monocyte", "T_cell",
    "B_cell", "Fibroblast", "Endothelial"
]

METHODS = [
    "cluster_annotation",
    "cell_marker_annotation"
]

UNKNOWN = "Unclassified"

DOUBLETS = [
    "heterotypic_doublet",
    "homotypic_doublet"
]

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

def write(path, obj):
    Path(path).write_text(
        json.dumps(obj, indent=2, allow_nan=False) + "\n"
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
        path,
        sep="\t",
        dtype=str,
        keep_default_na=False
    ).set_index("cell_id")

    require(df.index.is_unique, "Duplicate cell identifiers")
    return df

def save_table(rows, filename):
    pd.DataFrame(rows).to_csv(
        RUN / filename, sep="\t", index=False
    )

print("============================================================")
print("CODE 18D.5B")
print("FROZEN CELLULAR ANNOTATION EVALUATION")
print("NO MODEL OR THRESHOLD RESELECTION")
print("============================================================")

guard()

print("\n===== 1. VERIFY FROZEN ARTIFACTS =====")

def verify_manifest(base, name, expected, count):

    path = base / name

    require(sha(path) == expected, "Manifest fingerprint differs")

    manifest = read(path)

    require(len(manifest) == count, "Artifact count differs")

    for relative, fingerprint in manifest.items():

        target = base / relative

        require(
            target.resolve() == target
            and target.is_relative_to(base)
            and target.is_file()
            and sha(target) == fingerprint,
            f"Frozen artifact differs: {relative}"
        )

    return manifest

def verify_inputs():

    verify_manifest(
        ANN,
        "frozen_annotation_checksums.json",
        read(ANN / "validation.json")["frozen_manifest_sha256"],
        read(ANN / "validation.json")["frozen_annotation_artifacts"]
    )

    verify_manifest(
        DISC,
        "frozen_discovery_checksums.json",
        read(DISC / "validation.json")["frozen_manifest_sha256"],
        read(DISC / "validation.json")["frozen_artifacts"]
    )

    truth_anchors = {
        "clean/cell_ground_truth.tsv":
            "e61f954ad48d81d2be59003eaa821c941ad9492e03a2db8cac3149771156a68b",

        "challenge/challenge_ground_truth.tsv":
            "2d13cfb677c38b0025a268c9ef944ba0d93c7ec240db96f9f4206e085ee6be10"
    }

    for name, expected in truth_anchors.items():
        require(sha(IND / name) == expected, "Truth differs")

verify_inputs()

prior = read(ANN / "validation.json")

require(
    prior["status"] == "single_cell_annotation_predictions_frozen"
    and not prior["individual_ground_truth_loaded"]
    and not prior["annotation_accuracy_evaluated"]
    and prior["clusters_evaluated"] == 18,
    "Invalid frozen annotation state"
)

config = read(ANN / "annotation_configuration.json")

require(
    config["minimum_top_two_score_margin"] == 0.25
    and config["minimum_confident_cell_support"] == 0.65
    and not config["forced_one_to_one_assignment"],
    "Annotation configuration changed"
)

print("PASS: Frozen annotation artifacts.")
print("PASS: Frozen discovery artifacts.")
print("PASS: Two ground-truth fingerprints.")

print("\n===== 2. VERIFY COMPUTATIONAL ENVIRONMENT =====")

def package_inventory():

    records = [
        read(p)
        for p in (Path(sys.prefix) / "conda-meta").glob("*.json")
    ]

    packages = {
        r["name"]: {
            "version": r["version"],
            "build": r["build"],
            "platform": r["subdir"]
        }
        for r in records
    }

    require(len(records) == len(packages), "Duplicate packages")
    return packages

expected_packages = read(
    ROOT / "environments/singlecell-package-inventory.json"
)

require(
    package_inventory() == expected_packages
    and len(expected_packages) == 171,
    "Locked environment differs"
)

def environments():
    return set(json.loads(subprocess.check_output(
        ["conda", "env", "list", "--json"],
        text=True
    ))["envs"])

env_before = environments()

require(bool(env_before), "Unexpected environment count")

histories = {
    Path(p) / "conda-meta/history":
        sha(Path(p) / "conda-meta/history")
    for p in env_before
}

print("PASS: 171 locked package builds.")
print("PASS: Existing environment histories recorded.")

print("\n===== 3. LOAD SEPARATE SYNTHETIC TRUTH =====")

clean_truth = table(IND / "clean/cell_ground_truth.tsv")
challenge_truth = table(IND / "challenge/challenge_ground_truth.tsv")

require(
    len(clean_truth) == 9000
    and len(challenge_truth) == 9540
    and set(clean_truth["true_cell_type"]) == set(TYPES),
    "Unexpected truth dimensions"
)

require(
    challenge_truth["qc_class"].value_counts().to_dict() == {
        "clean_singlet": 8550,
        "low_depth": 270,
        "high_mitochondrial": 180,
        "heterotypic_doublet": 360,
        "homotypic_doublet": 180
    },
    "Unexpected challenge classes"
)

clean_truth["qc_class"] = "clean_singlet"
clean_truth["source_cell_id"] = clean_truth.index

print("PASS: Ground truth loaded after prediction verification.")

def classification_metrics(df, method):

    n = len(df)

    if n == 0:
        return {
            "cells": 0,
            "classified": 0,
            "correct": 0,
            "unclassified": 0,
            "wrong_assigned": 0,
            "coverage": None,
            "accuracy": None,
            "selective_accuracy": None
        }

    truth = df["true_cell_type"]
    pred = df[method]

    require(
        set(truth).issubset(TYPES),
        "Non-singlet truth in accuracy calculation"
    )

    covered = pred != UNKNOWN
    correct = pred == truth

    return {
        "cells": n,
        "classified": int(covered.sum()),
        "correct": int(correct.sum()),
        "unclassified": int((~covered).sum()),
        "wrong_assigned": int((covered & ~correct).sum()),
        "coverage": float(covered.mean()),
        "accuracy": float(correct.mean()),
        "selective_accuracy": (
            float(correct[covered].mean())
            if covered.any() else None
        )
    }

def doublet_metrics(df, method):

    n = len(df)

    if n == 0:
        return {
            "doublets": 0,
            "assigned_to_population": 0,
            "unclassified": 0,
            "abstention_fraction": None,
            "assigned_to_either_parent": 0,
            "assigned_to_neither_parent": 0
        }

    pred = df[method]
    assigned = pred != UNKNOWN

    compatible = assigned & (
        (pred == df["parent_a_cell_type"])
        | (pred == df["parent_b_cell_type"])
    )

    return {
        "doublets": n,
        "assigned_to_population": int(assigned.sum()),
        "unclassified": int((~assigned).sum()),
        "abstention_fraction": float((~assigned).mean()),
        "assigned_to_either_parent": int(compatible.sum()),
        "assigned_to_neither_parent": int(
            (assigned & ~compatible).sum()
        )
    }

print("\n===== 4. EVALUATE ALL FROZEN ANNOTATIONS =====")

joined = {}
results = {}
population_rows = []
subgroup_rows = []
doublet_rows = []
donor_rows = []
margin_rows = []

for arm, expected_n in ARMS.items():

    print("\n============================================")
    print("ANALYTICAL ARM:", arm)
    print("============================================")

    pred = table(
        ANN / arm / "frozen_annotation_predictions.tsv"
    )

    clusters = table(
        DISC / arm / "cluster_assignments.tsv"
    )

    truth = (
        clean_truth
        if arm == "C_clean_reference"
        else challenge_truth
    )

    require(
        len(pred) == expected_n
        and pred.index.equals(clusters.index)
        and pred.index.isin(truth.index).all(),
        "Annotation cell inventory differs"
    )

    require(
        pred["primary_cluster"].equals(
            clusters["primary_cluster"]
        ),
        "Frozen clusters changed"
    )

    aligned = truth.loc[pred.index]

    require(
        pred["donor_id"].equals(aligned["donor_id"]),
        "Donor identities differ"
    )

    cols = [
        "true_cell_type", "qc_class", "source_cell_id"
    ]

    if arm != "C_clean_reference":
        cols += [
            "parent_a_cell_type",
            "parent_b_cell_type"
        ]

    df = pred.join(
        aligned[cols],
        validate="one_to_one"
    )

    for method in METHODS:
        require(
            set(df[method]).issubset(set(TYPES) | {UNKNOWN}),
            "Unexpected annotation label"
        )

    df["cell_marker_margin"] = pd.to_numeric(
        df["cell_marker_margin"], errors="raise"
    )

    require(
        np.isfinite(df["cell_marker_margin"]).all()
        and (df["cell_marker_margin"] >= 0).all(),
        "Invalid marker margins"
    )

    require(
        (
            df["cell_marker_annotation"] == UNKNOWN
        ).equals(
            df["cell_marker_margin"] < 0.25
        ),
        "Frozen abstention rule differs"
    )

    clean = df[df["qc_class"] == "clean_singlet"]

    singlets = df[
        ~df["qc_class"].isin(DOUBLETS)
    ]

    doublets = df[df["qc_class"].isin(DOUBLETS)]

    require(
        set(clean["true_cell_type"]) == set(TYPES),
        "Missing simulated cell population"
    )

    arm_result = {
        "droplets": len(df),
        "clean_singlets": len(clean),
        "all_singlets": len(singlets),
        "residual_doublets": len(doublets),
        "methods": {}
    }

    for method in METHODS:

        clean_metrics = classification_metrics(clean, method)

        precision, recall, f1, support = (
            precision_recall_fscore_support(
                clean["true_cell_type"],
                clean[method],
                labels=TYPES,
                average=None,
                zero_division=0
            )
        )

        clean_metrics.update({
            "balanced_accuracy": float(recall.mean()),
            "macro_precision": float(precision.mean()),
            "macro_f1": float(f1.mean()),
            "minimum_population_recall": float(recall.min())
        })

        for i, population in enumerate(TYPES):

            population_rows.append({
                "arm": arm,
                "method": method,
                "cell_type": population,
                "support": int(support[i]),
                "precision": float(precision[i]),
                "recall": float(recall[i]),
                "f1": float(f1[i])
            })

        confusion = pd.crosstab(
            clean["true_cell_type"],
            clean[method]
        ).reindex(
            index=TYPES,
            columns=TYPES + [UNKNOWN],
            fill_value=0
        )

        confusion.to_csv(
            RUN / f"{arm}_{method}_clean_confusion.tsv",
            sep="\t"
        )

        for qc_class in [
            "clean_singlet",
            "low_depth",
            "high_mitochondrial"
        ]:

            subset = df[df["qc_class"] == qc_class]

            subgroup_rows.append({
                "arm": arm,
                "method": method,
                "qc_class": qc_class,
                **classification_metrics(subset, method)
            })

        for qc_class in DOUBLETS:

            subset = df[df["qc_class"] == qc_class]

            doublet_rows.append({
                "arm": arm,
                "method": method,
                "qc_class": qc_class,
                **doublet_metrics(subset, method)
            })

        for donor, subset in clean.groupby("donor_id"):

            donor_rows.append({
                "arm": arm,
                "method": method,
                "donor_id": donor,
                **classification_metrics(subset, method)
            })

        arm_result["methods"][method] = {
            "clean_singlets": clean_metrics,
            "all_singlets": classification_metrics(
                singlets, method
            ),
            "doublets": doublet_metrics(doublets, method)
        }

    for qc_class, subset in df.groupby("qc_class"):

        margins = subset["cell_marker_margin"]

        margin_rows.append({
            "arm": arm,
            "qc_class": qc_class,
            "droplets": len(subset),
            "median_margin": float(margins.median()),
            "q10_margin": float(margins.quantile(0.10)),
            "q90_margin": float(margins.quantile(0.90)),
            "unclassified_fraction": float(
                (subset["cell_marker_annotation"] == UNKNOWN).mean()
            )
        })

    results[arm] = arm_result
    joined[arm] = df

    print(json.dumps(arm_result, indent=2))

print("\n===== 5. MATCH THE SAME CLEAN CELLS =====")

matched = {}

for arm, df in joined.items():

    clean = df[
        df["qc_class"] == "clean_singlet"
    ].set_index("source_cell_id")

    require(
        clean.index.is_unique
        and not (clean.index == "").any(),
        "Invalid source-cell crosswalk"
    )

    matched[arm] = clean

common = sorted(
    set.intersection(*(set(df.index) for df in matched.values()))
)

require(len(common) == 8124, "Matched-cell inventory differs")

reference = matched["C_clean_reference"].loc[common]

matched_results = {}
agreement_rows = []

for arm, df in matched.items():

    subset = df.loc[common]

    require(
        subset["true_cell_type"].equals(reference["true_cell_type"])
        and subset["donor_id"].equals(reference["donor_id"]),
        "Matched biological identities differ"
    )

    matched_results[arm] = {
        method: classification_metrics(subset, method)
        for method in METHODS
    }

for first, second in itertools.combinations(ARMS, 2):

    for method in METHODS:

        a = matched[first].loc[common, method]
        b = matched[second].loc[common, method]

        agreement_rows.append({
            "first_arm": first,
            "second_arm": second,
            "method": method,
            "shared_clean_cells": len(common),
            "exact_label_agreement": float((a == b).mean())
        })

print("Matched clean cells:", len(common))
print(json.dumps(matched_results, indent=2))

print("\n===== 6. SAVE AGGREGATE EVALUATION TABLES =====")

save_table(population_rows, "population_classification_metrics.tsv")
save_table(subgroup_rows, "qc_class_annotation_performance.tsv")
save_table(doublet_rows, "doublet_annotation_performance.tsv")
save_table(donor_rows, "donor_annotation_performance.tsv")
save_table(margin_rows, "marker_margin_by_qc_class.tsv")
save_table(agreement_rows, "matched_annotation_agreement.tsv")

require(
    len(population_rows) == 36
    and len(subgroup_rows) == 18
    and len(doublet_rows) == 12
    and len(donor_rows) == 108
    and len(agreement_rows) == 6,
    "Unexpected evaluation inventory"
)

print("PASS: Population-level performance.")
print("PASS: Donor-level performance.")
print("PASS: Doublet annotation audit.")
print("PASS: Matched-cell comparison.")

print("\n===== 7. PRIMARY PERFORMANCE SUMMARY =====")

for arm, result in results.items():

    for method in METHODS:

        m = result["methods"][method]["clean_singlets"]
        d = result["methods"][method]["doublets"]

        print(
            arm, method,
            "| Accuracy:", round(m["accuracy"], 6),
            "| Balanced accuracy:", round(m["balanced_accuracy"], 6),
            "| Macro F1:", round(m["macro_f1"], 6),
            "| Coverage:", round(m["coverage"], 6),
            "| Wrong assigned:", m["wrong_assigned"],
            "| Unclassified:", m["unclassified"],
            "| Residual doublets:", d["doublets"],
            "| Doublets unclassified:", d["unclassified"]
        )

print("\n===== 8. VERIFY ORIGINAL STATE PRESERVED =====")

verify_inputs()

require(
    package_inventory() == expected_packages
    and environments() == env_before,
    "Computational environment changed"
)

for path, expected in histories.items():
    require(sha(path) == expected, "Environment history changed")

guard()

print("PASS: All frozen artifacts preserved.")
print("PASS: Ground-truth sources unchanged.")
print("PASS: Existing environments preserved.")
print("PASS: Published repository unchanged.")

checksums = {
    p.name: sha(p)
    for p in sorted(RUN.iterdir())
    if p.is_file() and p.suffix in {".py", ".tsv"}
}

summary = {
    "status": "single_cell_annotation_evaluation_review_ready",
    "audit_utc": datetime.now(timezone.utc).isoformat(),
    "published_commit": HEAD,
    "synthetic_only": True,
    "analytical_arms": 3,
    "annotation_methods": 2,
    "annotation_records_evaluated": 26322,
    "shared_clean_cells": len(common),
    "arm_results": results,
    "matched_cell_results": matched_results,
    "matched_annotation_agreement": agreement_rows,
    "population_metric_records": len(population_rows),
    "donor_metric_records": len(donor_rows),
    "frozen_annotation_artifacts_verified": read(ANN / "validation.json")["frozen_annotation_artifacts"],
    "frozen_discovery_artifacts_verified": read(DISC / "validation.json")["frozen_artifacts"],
    "ground_truth_used_only_for_evaluation": True,
    "predefined_simulation_marker_panels_used": True,
    "annotation_thresholds_modified": False,
    "clustering_modified": False,
    "doublet_parent_compatibility_is_not_accuracy": True,
    "environment_histories_preserved": len(env_before),
    "real_data_approved": False,
    "hybrid_model_approved": False,
    "repository_unchanged": True,
    "git_commit_performed": False,
    "github_push_performed": False,
    "output_checksums": checksums
}

write(RUN / "validation.json", summary)

print("\n===== FINAL ANNOTATION EVALUATION =====")
print(json.dumps(summary, indent=2))

print("\n============================================================")
print("CELLULAR ANNOTATION EVALUATION COMPLETED")
print("CLUSTER AND INDIVIDUAL ANNOTATIONS EVALUATED")
print("POPULATION AND DONOR PERFORMANCE SAVED")
print("MATCHED-CELL COMPARISON COMPLETED")
print("RESIDUAL DOUBLET ANNOTATIONS AUDITED")
print("FROZEN PREDICTIONS PRESERVED")
print("NO MODEL OR THRESHOLD CHANGES")
print("READY FOR SCIENTIFIC REVIEW")
print("NO COMMIT OR GITHUB PUSH PERFORMED")
print("============================================================")

