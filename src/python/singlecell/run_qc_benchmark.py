#!/usr/bin/env python3
"""Replay fixed synthetic single-cell QC benchmark scenarios."""

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys

from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
SRC = ROOT / "src/python/singlecell/benchmark_sources"
CFG = ROOT / "configs/singlecell-qc"
EVID = ROOT / "benchmarks/singlecell"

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

def verify_sources():

    manifest = read(
        EVID / "release_source_manifest.json"
    )

    for name, expected in manifest["files"].items():

        path = ROOT / name

        require(
            path.is_relative_to(ROOT)
            and path.resolve() == path
            and path.is_file()
            and sha(path) == expected,
            f"Source verification failed: {name}"
        )

    print("PASS: Release source manifest verified.")


def verify_environment():

    prefix = Path(sys.prefix).resolve()

    expected = read(
        ROOT / "environments/singlecell-package-inventory.json"
    )

    records = [
        read(p)
        for p in (prefix / "conda-meta").glob("*.json")
    ]

    actual = {
        r["name"]: {
            "version": r["version"],
            "build": r["build"],
            "platform": r["subdir"]
        }
        for r in records
    }

    require(
        len(records) == len(actual) == len(expected) == 171
        and actual == expected,
        "Run with the exact locked single-cell Conda environment"
    )

    print("PASS: Exact 171-package inventory verified.")

    return prefix


def main():

    parser = argparse.ArgumentParser(description=__doc__)

    parser.add_argument(
        "--scenario",
        choices=["development", "independent", "stress"]
    )

    parser.add_argument(
        "--output",
        type=Path,
        help="New, non-existing output directory"
    )

    parser.add_argument(
        "--verify-only",
        action="store_true"
    )

    args = parser.parse_args()

    verify_sources()
    prefix = verify_environment()

    if args.verify_only:
        return

    if not args.scenario or args.output is None:
        parser.error("--scenario and --output are required")

    out = args.output.expanduser().resolve()

    require(
        not out.exists(),
        "Output directory must not already exist"
    )

    require(
        not out.is_relative_to(ROOT)
        or out.is_relative_to(ROOT / "scratch"),
        "Outputs inside the release must be under scratch/"
    )

    git = shutil.which("git")

    if git:

        probe = subprocess.run(
            [git, "-C", str(ROOT),
             "rev-parse", "--show-toplevel"],
            capture_output=True, text=True
        )

        if probe.returncode == 0:

            gitroot = Path(probe.stdout.strip()).resolve()

            if out.is_relative_to(gitroot):

                subprocess.run([
                    git, "-C", str(gitroot),
                    "check-ignore", "-q", "--no-index",
                    str(
                        (out / "validation.json")
                        .relative_to(gitroot)
                    )
                ], check=True)

    out.mkdir(parents=True, exist_ok=False)

    for name in [
        "clean", "challenge", "base_challenge",
        "qc", "model", "calibration", "development",
        "cache"
    ]:
        (out / name).mkdir()

    for name in ["numba", "matplotlib", "xdg"]:
        (out / "cache" / name).mkdir()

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
        "NUMBA_CACHE_DIR": str(out / "cache/numba"),
        "MPLCONFIGDIR": str(out / "cache/matplotlib"),
        "XDG_CACHE_HOME": str(out / "cache/xdg")
    })

    def execute(script, arguments, log_name):

        print("RUN:", script.name, flush=True)

        log = out / log_name

        with log.open("w") as stream:

            result = subprocess.run(
                [
                    sys.executable, "-I", "-B", "-u",
                    str(script),
                    *map(str, arguments)
                ],
                cwd=ROOT,
                env=env,
                stdout=stream,
                stderr=subprocess.STDOUT
            )

        if result.returncode:

            print("\n".join(
                log.read_text(
                    errors="replace"
                ).splitlines()[-60:]
            ))

            raise RuntimeError(
                f"Execution failed: {log_name}"
            )

        print("PASS:", script.name, flush=True)

    def copy(source, target):

        shutil.copyfile(source, target)

        require(
            sha(source) == sha(target),
            "Copy checksum differs"
        )

    scenario = args.scenario

    expected = read(
        EVID / "historical_benchmark_metrics.json"
    )[scenario]

    spec = read(
        CFG / "frozen_candidate_specification.json"
    )

    require(
        spec["selected_method"] == "M05_hybrid_25"
        and spec["threshold"] == 0.8424556213017751
        and spec["scrublet_weight"] == 0.25,
        "Frozen model differs"
    )

    try:

        print("\n===== GENERATE SYNTHETIC COHORT =====")

        if scenario == "development":

            generator = (
                SRC / "simulation/generate_synthetic_cohort.py"
            )

            challenge = (
                SRC / "challenge/generate_qc_challenge.py"
            )

            predictor = (
                SRC / "baseline/predict_singlecell_qc.py"
            )

        elif scenario == "independent":

            generator = (
                SRC / "independent/clean/generate_independent_cohort.py"
            )

            challenge = (
                SRC / "independent/challenge/"
                "generate_independent_challenge.py"
            )

            predictor = (
                SRC / "independent/qc/predict_independent_qc.py"
            )

        else:

            generator = (
                SRC / "stress/clean/generate_stress_cohort.py"
            )

            challenge = (
                SRC / "stress/base_challenge/"
                "generate_stress_challenge.py"
            )

            predictor = (
                SRC / "stress/qc/predict_stress_qc.py"
            )

        execute(
            generator,
            [out / "clean", prefix],
            "clean.log"
        )

        clean_result = read(
            out / "clean/simulation_results.json"
        )

        require(
            clean_result["raw_count_total"]
            == expected["clean_count_total"]
            and clean_result["exact_sparse_roundtrip"],
            "Clean cohort differs from historical fixture"
        )

        challenge_dir = out / (
            "base_challenge"
            if scenario == "stress"
            else "challenge"
        )

        execute(
            challenge,
            [out / "clean", challenge_dir, prefix],
            "challenge.log"
        )

        if scenario == "stress":

            execute(
                SRC / "stress/challenge/thin_doublets.py",
                [out],
                "thinning.log"
            )

            copy(
                challenge_dir / "challenge_ground_truth.tsv",
                out / "challenge/challenge_ground_truth.tsv"
            )

            count_total = read(
                out / "challenge/stress_count_results.json"
            )["final_count_total"]

        else:

            count_total = read(
                challenge_dir / "challenge_results.json"
            )["final_count_total"]

        require(
            count_total == expected["challenge_count_total"],
            "Challenge differs from historical fixture"
        )

        print("\n===== EXECUTE BASIC QC AND SCRUBLET =====")

        copy(
            CFG / "qc_configuration.json",
            out / "qc/qc_configuration.json"
        )

        execute(
            predictor,
            [
                out / "challenge/synthetic_challenge.h5ad",
                out / "qc",
                prefix
            ],
            "qc.log"
        )

        qc = read(
            out / "qc/qc_prediction_results.json"
        )

        require(
            qc["ground_truth_loaded"] is False
            and qc["raw_count_conservation_verified"],
            "QC prediction invariants failed"
        )

        truth = (
            out / "challenge/challenge_ground_truth.tsv"
        )

        frozen = {
            p: sha(p)
            for p in (out / "qc").iterdir()
            if p.is_file()
        }

        write(
            out / "baseline_prediction_checksums.json",
            {
                str(p.relative_to(out)): h
                for p, h in frozen.items()
            }
        )

        print("\n===== EXECUTE BENCHMARK SCENARIO =====")

        if scenario == "development":

            execute(
                SRC / "baseline/evaluate_singlecell_qc.py",
                [
                    out / "qc",
                    truth,
                    frozen[out / "qc/qc_predictions.tsv"]
                ],
                "baseline_evaluation.log"
            )

            copy(
                CFG / "calibration_configuration.json",
                out / "calibration/calibration_configuration.json"
            )

            execute(
                SRC / "calibration/calibrate_doublet_threshold.py",
                [
                    out / "qc",
                    truth,
                    out / "calibration"
                ],
                "calibration.log"
            )

            copy(
                CFG / "hybrid_configuration.json",
                out / "development/hybrid_configuration.json"
            )

            execute(
                SRC / "hybrid/develop_hybrid_doublet_score.py",
                [
                    out / "qc",
                    truth,
                    out / "development"
                ],
                "development.log"
            )

            report = read(
                out / "development/hybrid_development_results.json"
            )

            candidate = report["selected_candidate"]

            require(
                candidate["method"] == spec["selected_method"]
                and candidate["threshold"] == spec["threshold"],
                "Development model selection differs"
            )

        else:

            for name in [
                "apply_frozen_candidate.py",
                "develop_hybrid_doublet_score.py"
            ]:

                copy(
                    SRC / scenario / "model" / name,
                    out / "model" / name
                )

            copy(
                CFG / "frozen_candidate_specification.json",
                out / "model/frozen_candidate_specification.json"
            )

            execute(
                out / "model/apply_frozen_candidate.py",
                [out],
                "model.log"
            )

            model = read(
                out / "model/prediction_results.json"
            )

            require(
                model["ground_truth_loaded"] is False
                and model["threshold_modified"] is False
                and model["model_reselected"] is False,
                "Frozen model application differs"
            )

            frozen.update({
                p: sha(p)
                for p in (out / "model").iterdir()
                if p.is_file()
            })

            write(
                out / "frozen_prediction_checksums.json",
                {
                    str(p.relative_to(out)): h
                    for p, h in frozen.items()
                }
            )

            evaluator = SRC / scenario / "model" / (
                "evaluate_stress_candidate.py"
                if scenario == "stress"
                else "evaluate_independent_candidate.py"
            )

            execute(
                evaluator,
                [
                    out,
                    frozen[
                        out / "model/independent_predictions.tsv"
                    ]
                ],
                "evaluation.log"
            )

            report = read(
                out / "model/independent_evaluation.json"
            )

            require(
                report["threshold_modified"] is False
                and report["model_reselected"] is False,
                "Evaluation changed frozen model"
            )

            candidate = report["candidate"]

        print("\n===== VERIFY FROZEN PREDICTIONS =====")

        for path, expected_hash in frozen.items():

            require(
                sha(path) == expected_hash,
                f"Frozen prediction changed: {path.name}"
            )

        print("\n===== COMPARE HISTORICAL NUMERICAL RESULTS =====")

        fields = [
            "auroc",
            "average_precision",
            "clean_singlet_retention",
            "heterotypic_removal",
            "homotypic_removal",
            "overall_abnormality_removal",
            "final_retained",
            "residual_doublets"
        ]

        observed = {
            **{k: candidate[k] for k in fields},
            "doublet_sensitivity": candidate.get(
                "doublet_sensitivity",
                candidate.get("doublet_sensitivity_scored_only")
            ),
            "doublet_precision": candidate.get(
                "doublet_precision",
                candidate.get("doublet_precision_scored_only")
            )
        }

        comparisons = {
            key: (
                abs(value - expected["candidate"][key])
                <= (0 if isinstance(value, int) else 1e-12)
            )
            for key, value in observed.items()
        }

        verify_sources()

        result = {
            "status": "synthetic_benchmark_replay_evaluated",
            "scenario": scenario,
            "historical_metrics_reproduced":
                all(comparisons.values()),
            "metric_comparisons": comparisons,
            "observed": observed,
            "real_data_approved": False
        }

        write(out / "validation.json", result)

        print(json.dumps(result, indent=2))

        require(
            all(comparisons.values()),
            "Historical numerical results differ"
        )

        print("PASS: Historical benchmark metrics reproduced.")

    except Exception as error:

        write(
            out / "failure_report.json",
            {
                "status": "replay_review_required",
                "error": str(error)
            }
        )

        print("Diagnostic checkpoint:", out)

        raise


if __name__ == "__main__":
    main()
