#!/usr/bin/env python3
"""Reproduce the synthetic discovery and annotation benchmark."""

import argparse
import hashlib
import json
import math
import os
import subprocess
import sys
import time

from pathlib import Path

BASE = Path(__file__).resolve().parents[4]

SRC = BASE / "src/python/singlecell/discovery"
EVID = BASE / "benchmarks/singlecell/discovery"
CFG = BASE / "configs/singlecell-discovery"

MANIFEST = EVID / "release_source_manifest.json"

ROOT = Path(subprocess.check_output(
    ["git", "rev-parse", "--show-toplevel"],
    text=True
).strip()).resolve()

def require(ok, message):
    if not ok:
        raise RuntimeError(message)

def read(path):
    return json.loads(Path(path).read_text())

def write(path, value):
    Path(path).write_text(
        json.dumps(value, indent=2, allow_nan=False) + "\n"
    )

def sha(path):
    h = hashlib.sha256()

    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(1048576), b""):
            h.update(block)

    return h.hexdigest()

def git(*args):
    return subprocess.check_output(
        ["git", *args], cwd=ROOT, text=True
    ).strip()

def verify_sources():

    for name, expected in read(MANIFEST)["files"].items():

        path = BASE / name

        require(
            path.is_file()
            and path.is_relative_to(BASE)
            and path.resolve() == path
            and sha(path) == expected,
            f"Discovery source verification failed: {name}"
        )

    print("PASS: Discovery release manifest verified.")

def verify_environment():

    records = [
        read(p)
        for p in (
            Path(sys.prefix) / "conda-meta"
        ).glob("*.json")
    ]

    actual = {
        r["name"]: {
            "version": r["version"],
            "build": r["build"],
            "platform": r["subdir"]
        }
        for r in records
    }

    expected = read(
        ROOT / "environments/singlecell-package-inventory.json"
    )

    require(
        len(records) == len(actual) == len(expected) == 171
        and actual == expected,
        "Exact locked single-cell environment required"
    )

    print("PASS: All 171 package builds verified.")

def compare(expected, observed, location, counters):

    if isinstance(expected, dict):

        require(
            isinstance(observed, dict)
            and set(expected) == set(observed),
            f"Metric schema differs: {location}"
        )

        for key in expected:
            compare(
                expected[key], observed[key],
                f"{location}/{key}", counters
            )

    elif isinstance(expected, list):

        require(
            isinstance(observed, list)
            and len(expected) == len(observed),
            f"Metric list differs: {location}"
        )

        for i, (a, b) in enumerate(zip(expected, observed)):
            compare(a, b, f"{location}/{i}", counters)

    else:

        if isinstance(expected, float):

            require(
                isinstance(observed, (int, float))
                and not isinstance(observed, bool)
                and math.isclose(
                    expected, observed,
                    rel_tol=0, abs_tol=1e-8
                ),
                f"Metric differs: {location}: "
                f"{expected} versus {observed}"
            )

            counters["maximum_float_difference"] = max(
                counters["maximum_float_difference"],
                abs(expected - observed)
            )

        else:

            require(
                type(expected) is type(observed)
                and expected == observed,
                f"Historical value differs: {location}"
            )

        counters["scalar_values_compared"] += 1

def main():

    parser = argparse.ArgumentParser(description=__doc__)

    parser.add_argument("--output", type=Path)
    parser.add_argument("--verify-only", action="store_true")

    args = parser.parse_args()

    verify_sources()
    verify_environment()

    manifest_hash = sha(MANIFEST)

    if args.verify_only:
        return

    if args.output is None:
        parser.error("--output is required")

    head = git("rev-parse", "HEAD")

    require(
        not git("status", "--porcelain"),
        "Full replay requires a clean repository"
    )

    out = args.output.expanduser().resolve()

    require(
        not out.exists(),
        "Output directory must not already exist"
    )

    require(
        out.is_relative_to(ROOT / "scratch")
        and out != ROOT / "scratch",
        "Output must be inside repository scratch/"
    )

    if BASE != ROOT:

        require(
            not out.is_relative_to(BASE),
            "Output cannot be inside the release candidate"
        )

    subprocess.run([
        "git", "-C", str(ROOT),
        "check-ignore", "-q", "--no-index",
        str((out / "validation.json").relative_to(ROOT))
    ], check=True)

    out.mkdir(parents=True, exist_ok=False)

    cache = out / "cache"

    for name in ["numba", "matplotlib", "xdg"]:
        (cache / name).mkdir(parents=True)

    env = os.environ.copy()

    env.pop("PYTHONPATH", None)
    env.pop("PYTHONHOME", None)

    for key in [
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
        "NUMEXPR_NUM_THREADS",
        "NUMBA_NUM_THREADS",
        "BLIS_NUM_THREADS"
    ]:
        env[key] = "2"

    env.update({
        "MPLBACKEND": "Agg",
        "NUMBA_CACHE_DIR": str(cache / "numba"),
        "MPLCONFIGDIR": str(cache / "matplotlib"),
        "XDG_CACHE_HOME": str(cache / "xdg")
    })

    timings = {}

    def execute(name, script, arguments):

        print("\n===== RUN:", name, "=====", flush=True)

        start = time.perf_counter()

        command = [
            sys.executable, "-I", "-B", "-u",
            str(script), *map(str, arguments)
        ]

        with (out / f"{name}.log").open("w") as log:

            process = subprocess.Popen(
                command,
                cwd=ROOT,
                env=env,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                errors="replace",
                bufsize=1
            )

            for line in process.stdout:
                print(line, end="", flush=True)
                log.write(line)
                log.flush()

            status = process.wait()

        require(status == 0, f"Execution failed: {name}")

        timings[name] = round(
            time.perf_counter() - start, 3
        )

        print("PASS:", name)

    independent = out / "independent"
    discovery = out / "discovery"
    clustering = out / "clustering_evaluation"
    annotation = out / "annotation"
    evaluation = out / "annotation_evaluation"

    try:

        execute(
            "01_independent_qc",
            ROOT / "src/python/singlecell/run_qc_benchmark.py",
            [
                "--scenario", "independent",
                "--output", independent
            ]
        )

        qc = read(independent / "validation.json")

        require(
            qc["status"] == "synthetic_benchmark_replay_evaluated"
            and qc["scenario"] == "independent"
            and qc["historical_metrics_reproduced"],
            "Independent QC replay incomplete"
        )

        input_names = [
            "clean/synthetic_clean.h5ad",
            "challenge/synthetic_challenge.h5ad",
            "qc/qc_predictions.tsv",
            "qc/synthetic_qc_filtered.h5ad",
            "model/independent_predictions.tsv",
            "model/frozen_candidate_specification.json",
            "model/independent_evaluation.json"
        ]

        input_checksums = {
            name: sha(independent / name)
            for name in input_names
        }

        input_manifest = out / "independent_input_checksums.json"

        write(input_manifest, input_checksums)

        truth_checksums = {
            name: sha(independent / name)
            for name in [
                "clean/cell_ground_truth.tsv",
                "challenge/challenge_ground_truth.tsv"
            ]
        }

        print("PASS: Fresh discovery inputs sealed.")

        for folder in [
            discovery, clustering, annotation, evaluation
        ]:
            folder.mkdir()

        execute(
            "02_cellular_discovery",
            SRC / "run_cellular_discovery.py",
            [discovery, independent, input_manifest]
        )

        d = read(discovery / "validation.json")

        require(
            d["status"] == "single_cell_discovery_predictions_frozen"
            and d["leiden_partitions_evaluated"] == 36
            and d["all_raw_counts_preserved"]
            and not d["ground_truth_loaded"],
            "Discovery incomplete"
        )

        execute(
            "03_clustering_evaluation",
            SRC / "evaluate_cellular_discovery.py",
            [clustering, discovery, independent]
        )

        c = read(clustering / "validation.json")

        require(
            c["status"] == "single_cell_clustering_evaluation_review_ready"
            and c["partitions_evaluated"] == 36
            and c["shared_clean_cells"] == 8124,
            "Clustering evaluation incomplete"
        )

        execute(
            "04_cellular_annotation",
            SRC / "annotate_cellular_populations.py",
            [annotation, discovery]
        )

        a = read(annotation / "validation.json")

        require(
            a["status"] == "single_cell_annotation_predictions_frozen"
            and a["clusters_evaluated"] == 18
            and not a["individual_ground_truth_loaded"],
            "Annotation incomplete"
        )

        execute(
            "05_annotation_evaluation",
            SRC / "evaluate_cellular_annotations.py",
            [evaluation, discovery, annotation, independent]
        )

        e = read(evaluation / "validation.json")

        require(
            e["status"] == "single_cell_annotation_evaluation_review_ready"
            and e["annotation_records_evaluated"] == 26322
            and not e["annotation_thresholds_modified"],
            "Annotation evaluation incomplete"
        )

        print("\n===== COMPARE HISTORICAL SCIENTIFIC METRICS =====")

        expected = read(
            EVID / "historical_discovery_metrics.json"
        )

        observed = {
            "discovery": {
                "analytical_arms": d["analytical_arms"],
                "total_arm_cell_records": d["total_arm_cell_records"],
                "leiden_partitions_evaluated":
                    d["leiden_partitions_evaluated"],
                "seed_stability_comparisons":
                    d["seed_stability_comparisons"],
                "arm_results": {
                    arm: {
                        k: v for k, v in row.items()
                        if k != "elapsed_seconds"
                    }
                    for arm, row in d["arm_results"].items()
                }
            },

            "clustering_evaluation": {
                k: c[k]
                for k in [
                    "arm_results",
                    "shared_clean_cells",
                    "matched_cell_metrics",
                    "matched_partition_agreement"
                ]
            },

            "annotation": {
                k: a[k]
                for k in [
                    "arm_results",
                    "marker_populations",
                    "predefined_marker_genes",
                    "minimum_marker_margin",
                    "minimum_confident_cell_support"
                ]
            },

            "annotation_evaluation": {
                k: e[k]
                for k in [
                    "arm_results",
                    "matched_cell_results",
                    "matched_annotation_agreement",
                    "population_metric_records",
                    "donor_metric_records"
                ]
            }
        }

        counters = {
            "scalar_values_compared": 0,
            "maximum_float_difference": 0.0
        }

        for name, values in observed.items():

            compare(
                expected[name], values,
                name, counters
            )

            print("PASS: Historical metrics:", name)

        print("\n===== VERIFY SCIENTIFIC CONFIGURATIONS =====")

        historical_config = read(
            CFG / "discovery_configuration.json"
        )

        actual_config = read(
            discovery / "discovery_configuration.json"
        )

        historical_config.pop("published_commit", None)
        actual_config.pop("published_commit", None)

        require(
            historical_config == actual_config,
            "Discovery configuration differs"
        )

        require(
            read(CFG / "annotation_configuration.json")
            == read(annotation / "annotation_configuration.json"),
            "Annotation configuration differs"
        )

        print("PASS: Frozen scientific configurations reproduced.")

        print("\n===== COMPARE AGGREGATE TABLES =====")

        import pandas as pd

        table_sources = {}

        for name in [
            "all_partition_performance.tsv",
            "cluster_composition_and_purity.tsv",
            "matched_cell_partition_agreement.tsv",
            "resolution_accuracy_summary.tsv"
        ]:
            table_sources[name] = clustering / name

        for name in [
            "population_classification_metrics.tsv",
            "qc_class_annotation_performance.tsv",
            "doublet_annotation_performance.tsv",
            "marker_margin_by_qc_class.tsv",
            "matched_annotation_agreement.tsv"
        ]:
            table_sources[name] = evaluation / name

        table_sources["synthetic_marker_panels.tsv"] = (
            annotation / "synthetic_marker_panels.tsv"
        )

        table_results = {}

        for name, path in table_sources.items():

            old = pd.read_csv(EVID / name, sep="\t")
            new = pd.read_csv(path, sep="\t")

            pd.testing.assert_frame_equal(
                old, new,
                check_dtype=False,
                check_exact=False,
                rtol=0,
                atol=1e-8
            )

            table_results[name] = {
                "rows": len(old),
                "numerical_and_label_agreement": True,
                "byte_identical":
                    sha(EVID / name) == sha(path)
            }

            print("PASS:", name)

        print("\n===== VERIFY SOURCE AND INPUT INTEGRITY =====")

        for name, expected_hash in {
            **input_checksums, **truth_checksums
        }.items():

            require(
                sha(independent / name) == expected_hash,
                f"Regenerated input changed: {name}"
            )

        verify_sources()
        verify_environment()

        require(
            sha(MANIFEST) == manifest_hash,
            "Release manifest changed"
        )

        require(
            git("rev-parse", "HEAD") == head
            and not git("status", "--porcelain"),
            "Repository changed during replay"
        )

        summary = {
            "status": "portable_discovery_benchmark_reproduced",
            "synthetic_only": True,
            "independent_qc_regenerated": True,
            "analytical_stages_completed": 5,
            "analytical_arms": 3,
            "leiden_partitions": 36,
            "annotation_records": 26322,
            "shared_clean_cells": 8124,
            "historical_aggregate_metrics_reproduced": True,
            "metric_comparison": counters,
            "aggregate_tables_compared": len(table_results),
            "aggregate_table_results": table_results,
            "scientific_configurations_reproduced": True,
            "raw_counts_preserved": True,
            "stage_runtime_seconds": timings,
            "total_runtime_seconds": round(
                sum(timings.values()), 3
            ),
            "real_data_approved": False,
            "hybrid_model_approved": False
        }

        write(out / "validation.json", summary)

        print(json.dumps(summary, indent=2))

        print("PASS: Complete portable benchmark reproduced.")

    except Exception as error:

        write(
            out / "failure_report.json",
            {
                "status": "portable_replay_review_required",
                "error": str(error)
            }
        )

        print("Diagnostic checkpoint:", out)

        raise

if __name__ == "__main__":
    main()
