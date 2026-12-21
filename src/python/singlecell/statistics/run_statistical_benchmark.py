#!/usr/bin/env python3
"""Run the synthetic single-cell statistical genomics benchmark.

The upstream input contract provides frozen simulation, discovery,
annotation and truth artifacts. All analytical outputs are generated
in a new ignored scratch directory.
"""

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time

from datetime import datetime, timezone
from pathlib import Path


RELEASE = Path(__file__).resolve().parents[4]

ROOT = Path.cwd().resolve()

PY_SOURCE = RELEASE / "src/python/singlecell/statistics"

R_SOURCE = RELEASE / "src/R/singlecell/statistics"

SOURCE_MANIFEST = (
    RELEASE / "benchmarks/singlecell/statistics"
    / "release_source_manifest.json"
)

STAGES = [
    (
        "composition",
        "single_cell_donor_composition_review_ready",
        13
    ),
    (
        "differential_abundance",
        "single_cell_differential_abundance_review_ready",
        10
    ),
    (
        "composition_bias",
        "single_cell_composition_bias_review_ready",
        15
    ),
    (
        "pseudobulk",
        "single_cell_pseudobulk_aggregation_review_ready",
        35
    ),
    (
        "design",
        "single_cell_pseudobulk_design_review_ready",
        14
    ),
    (
        "edger",
        "single_cell_edger_review_ready",
        14
    ),
    (
        "deseq2",
        "single_cell_deseq2_review_ready",
        16
    ),
    (
        "signal_recovery",
        "single_cell_signal_recovery_review_ready",
        14
    )
]

INDEPENDENT_FILES = {
    "clean/synthetic_clean.h5ad",
    "challenge/synthetic_challenge.h5ad",
    "qc/qc_predictions.tsv",
    "qc/synthetic_qc_filtered.h5ad",
    "model/independent_predictions.tsv",
    "model/frozen_candidate_specification.json",
    "model/independent_evaluation.json"
}


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(
            lambda: stream.read(1048576), b""
        ):
            h.update(block)
    return h.hexdigest()


def read(path):
    return json.loads(Path(path).read_text())


def write(path, obj):
    Path(path).write_text(
        json.dumps(
            obj, indent=2, allow_nan=False,
            sort_keys=True
        ) + "\n"
    )


def git(*args):
    return subprocess.check_output(
        ["git", *args],
        cwd=ROOT,
        text=True
    ).strip()


def valid_digest(value):
    return (
        isinstance(value, str)
        and len(value) == 64
        and all(c in "0123456789abcdef" for c in value)
    )


def safe_member(folder, relative):
    path = folder / relative

    require(
        path.resolve() == path
        and path.is_relative_to(folder),
        f"Unsafe artifact path: {relative}"
    )

    return path


def verify_manifest(folder, manifest, expected_count=None):

    require(
        isinstance(manifest, dict)
        and len(manifest) > 0,
        "Invalid checksum manifest"
    )

    if expected_count is not None:

        require(
            len(manifest) == expected_count,
            "Manifest artifact inventory differs"
        )

    protected = {}

    for relative, expected in manifest.items():

        path = safe_member(folder, relative)

        require(
            valid_digest(expected)
            and path.is_file()
            and sha(path) == expected,
            f"Artifact fingerprint differs: {path}"
        )

        protected[path] = expected

    return protected


def verify_sources():

    protected = verify_manifest(
        RELEASE,
        read(SOURCE_MANIFEST)
    )

    require(
        Path(__file__).resolve() in protected,
        "Controller is absent from source manifest"
    )

    protected[SOURCE_MANIFEST] = sha(
        SOURCE_MANIFEST
    )

    print(
        "PASS: Portable statistical source manifest.",
        len(protected), "files including manifest."
    )

    return protected


def command(cmd, env, log=None):

    print("EXECUTE:", " ".join(map(str, cmd)))

    if log is None:

        subprocess.run(
            list(map(str, cmd)),
            cwd=ROOT,
            env=env,
            check=True
        )

        return

    with Path(log).open("w") as stream:

        result = subprocess.run(
            list(map(str, cmd)),
            cwd=ROOT,
            env=env,
            stdout=stream,
            stderr=subprocess.STDOUT
        )

    lines = Path(log).read_text(
        errors="replace"
    ).splitlines()

    if result.returncode != 0:

        print("\n".join(lines[-50:]))

        raise RuntimeError(
            f"Command failed: {cmd[0]}; inspect {log}"
        )

    print("\n".join(lines[-6:]))


def main():

    parser = argparse.ArgumentParser(
        description=__doc__
    )

    parser.add_argument(
        "--verify-only",
        action="store_true"
    )

    parser.add_argument(
        "--contract", type=Path
    )

    parser.add_argument(
        "--contract-sha256"
    )

    parser.add_argument(
        "--output", type=Path
    )

    parser.add_argument(
        "--rscript", type=Path
    )

    parser.add_argument(
        "--r-library", type=Path
    )

    args = parser.parse_args()

    require(
        ROOT == Path(
            git("rev-parse", "--show-toplevel")
        ).resolve(),
        "Run from the repository root"
    )

    protected = verify_sources()

    env = os.environ.copy()

    for name in [
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
        "NUMEXPR_NUM_THREADS"
    ]:

        env[name] = "1"

    # Reuse the already published single-cell package
    # lock verification.

    discovery_controller = (
        ROOT / "src/python/singlecell/discovery"
        / "run_discovery_benchmark.py"
    )

    command(
        [
            sys.executable, "-I", "-B",
            discovery_controller,
            "--verify-only"
        ],
        env
    )

    if args.verify_only:

        print("PASS: Source and Python environment verification.")
        return

    require(
        all(
            value is not None
            for value in [
                args.contract,
                args.contract_sha256,
                args.output,
                args.rscript,
                args.r_library
            ]
        ),
        "Full execution requires contract, output and R arguments"
    )

    head = git("rev-parse", "HEAD")

    def guard():

        require(
            git("branch", "--show-current") == "main"
            and git("rev-parse", "HEAD") == head
            and git("rev-parse", "origin/main") == head
            and not git("status", "--porcelain"),
            "Repository state changed"
        )

    guard()

    contract_path = args.contract.resolve()

    require(
        valid_digest(args.contract_sha256)
        and contract_path.is_file()
        and sha(contract_path) == args.contract_sha256,
        "Upstream contract fingerprint differs"
    )

    protected[contract_path] = args.contract_sha256

    contract = read(contract_path)

    require(
        contract["schema_version"] == 1
        and contract["synthetic_only"] is True,
        "Unsupported upstream contract"
    )

    def locate(key):

        value = contract[key]

        require(
            isinstance(value, str)
            and not Path(value).is_absolute(),
            f"Expected repository-relative path: {key}"
        )

        path = safe_member(ROOT, value)

        require(
            path.is_relative_to(ROOT / "scratch")
            and path.exists(),
            f"Missing or invalid upstream input: {key}"
        )

        return path

    ind = locate("independent")
    disc = locate("discovery")
    ann = locate("annotation")

    independent_manifest = locate(
        "independent_manifest"
    )

    anchors = {
        "repository_commit": head
    }

    upstream_files = {
        "discovery_manifest":
            disc / "frozen_discovery_checksums.json",

        "annotation_manifest":
            ann / "frozen_annotation_checksums.json",

        "independent_manifest":
            independent_manifest,

        "clean_truth":
            ind / "clean/cell_ground_truth.tsv",

        "challenge_truth":
            ind / "challenge/challenge_ground_truth.tsv",

        "gene_truth":
            ind / "clean/gene_ground_truth.tsv",

        "independent_validation":
            ind / "validation.json"
    }

    require(
        set(contract["sha256"]) == set(upstream_files),
        "Upstream contract anchor inventory differs"
    )

    for role, path in upstream_files.items():

        expected = contract["sha256"][role]

        require(
            path.is_file()
            and path.resolve() == path
            and valid_digest(expected)
            and sha(path) == expected,
            f"Upstream contract anchor differs: {role}"
        )

        protected[path] = expected

        anchors[role] = expected

    protected.update(
        verify_manifest(
            disc,
            read(upstream_files["discovery_manifest"]),
            41
        )
    )

    protected.update(
        verify_manifest(
            ann,
            read(upstream_files["annotation_manifest"]),
            27
        )
    )

    independent_hashes = read(independent_manifest)

    require(
        set(independent_hashes) == INDEPENDENT_FILES,
        "Independent input inventory differs"
    )

    protected.update(
        verify_manifest(
            ind,
            independent_hashes,
            7
        )
    )

    require(
        read(ann / "validation.json")["status"]
        == "single_cell_annotation_predictions_frozen"
        and read(disc / "validation.json")["status"]
        == "single_cell_discovery_predictions_frozen",
        "Upstream discovery or annotation stage incomplete"
    )

    for folder in [ann, disc]:

        validation_path = folder / "validation.json"

        protected[validation_path] = sha(
            validation_path
        )

    print("PASS: Verified upstream synthetic inputs.")

    rscript = args.rscript.resolve()
    rlib = args.r_library.resolve()

    require(
        rscript.is_file()
        and os.access(rscript, os.X_OK)
        and rlib.is_dir(),
        "R executable or library unavailable"
    )

    output = args.output.resolve()

    require(
        output.is_relative_to(ROOT / "scratch")
        and not output.exists()
        and output.parent.is_dir(),
        "Output must be a new directory under scratch"
    )

    subprocess.run(
        [
            "git", "check-ignore", "-q",
            "--no-index",
            str(output / "validation.json")
        ],
        cwd=ROOT,
        check=True
    )

    output.mkdir()

    # Adapter for the historical aggregation interface.
    # This is a verified copy of the supplied manifest,
    # not a dependency on historical publication folders.

    adapter = output / "upstream_manifest_adapter"

    adapter.mkdir()

    adapter_manifest = (
        adapter
        / "historical_independent_input_checksums.json"
    )

    shutil.copy2(
        independent_manifest,
        adapter_manifest
    )

    require(
        sha(adapter_manifest)
        == anchors["independent_manifest"],
        "Independent manifest adapter differs"
    )

    protected[adapter_manifest] = sha(
        adapter_manifest
    )

    anchor_file = output / "runtime_integrity_anchors.json"

    stage_outputs = {}

    stage_summaries = []

    stage_start = time.monotonic()

    def stage_dir(name):

        folder = output / name

        folder.mkdir(exist_ok=False)

        return folder

    def copy_source(source, folder, name=None):

        destination = folder / (
            name or source.name
        )

        require(
            source in protected
            and sha(source) == protected[source],
            f"Unverified portable source: {source}"
        )

        shutil.copy2(source, destination)

        require(
            sha(destination) == protected[source],
            "Copied analytical source differs"
        )

        return destination

    def runtime_environment():

        write(anchor_file, anchors)

        current = env.copy()

        current[
            "IGA_STATISTICAL_ANCHORS"
        ] = str(anchor_file)

        current[
            "IGA_STATISTICAL_ANCHORS_SHA256"
        ] = sha(anchor_file)

        return current

    def python_stage(name, source, arguments):

        folder = stage_dir(name)

        program = copy_source(
            PY_SOURCE / source,
            folder
        )

        command(
            [
                sys.executable, "-I", "-B", "-u",
                program,
                *arguments,
                "--output", folder
            ],
            runtime_environment(),
            folder / "execution.log"
        )

        return folder

    def r_stage(
        name, r_name, verifier_name,
        verifier_inputs, r_inputs
    ):

        folder = stage_dir(name)

        verifier = copy_source(
            PY_SOURCE / verifier_name,
            folder,
            "verify_and_finalize.py"
        )

        program = copy_source(
            R_SOURCE / r_name,
            folder
        )

        current_env = runtime_environment()

        verification = [
            sys.executable, "-I", "-B", "-u",
            verifier,
            *verifier_inputs,
            folder
        ]

        command(
            verification + ["pre"],
            current_env
        )

        command(
            [
                rscript, "--vanilla",
                program,
                *r_inputs,
                folder, rlib
            ],
            current_env,
            folder / "execution.log"
        )

        command(
            verification + ["post"],
            current_env,
            output / (name + "_verification.log")
        )

        return folder

    def finish(name, folder):

        specification = {
            n: (status, count)
            for n, status, count in STAGES
        }

        status, count = specification[name]

        evidence_path = folder / "validation.json"

        evidence = read(evidence_path)

        require(
            evidence["status"] == status
            and evidence["published_commit"] == head
            and evidence["synthetic_only"] is True
            and evidence["repository_unchanged"] is True
            and evidence["real_data_approved"] is False,
            f"Analytical stage incomplete: {name}"
        )

        fingerprints = evidence["output_checksums"]

        protected.update(
            verify_manifest(
                folder, fingerprints, count
            )
        )

        protected[evidence_path] = sha(
            evidence_path
        )

        stage_outputs[name] = folder

        stage_summaries.append({
            "stage": name,
            "status": status,
            "artifacts": count,
            "directory": name,
            "validation_sha256": sha(evidence_path),
            "elapsed_seconds": round(
                time.monotonic() - stage_start,
                3
            )
        })

        guard()

        print(
            "PASS: Stage completed:",
            name, "| artifacts:", count
        )

        return fingerprints

    print("\n===== STAGE 1: COMPOSITION =====")

    comp = python_stage(
        "composition",
        "build_donor_composition.py",
        [
            "--annotation", ann,
            "--truth", upstream_files["clean_truth"],
            "--annotation-manifest-sha256",
            anchors["annotation_manifest"],
            "--truth-sha256",
            anchors["clean_truth"]
        ]
    )

    fingerprints = finish(
        "composition", comp
    )

    for role, filename in {
        "composition_counts":
            "donor_cell_type_counts.tsv",
        "composition_design":
            "design_matrix.tsv",
        "composition_contrasts":
            "contrast_matrix.tsv",
        "composition_metadata":
            "donor_metadata.tsv"
    }.items():

        anchors[role] = fingerprints[filename]

    print("\n===== STAGE 2: DIFFERENTIAL ABUNDANCE =====")

    da = python_stage(
        "differential_abundance",
        "run_differential_abundance.py",
        ["--composition", comp]
    )

    fingerprints = finish(
        "differential_abundance", da
    )

    anchors["da_results"] = fingerprints[
        "differential_abundance_results.tsv"
    ]

    anchors["da_source"] = fingerprints[
        "run_differential_abundance.py"
    ]

    print("\n===== STAGE 3: COMPOSITION BIAS =====")

    bias = python_stage(
        "composition_bias",
        "evaluate_composition_bias.py",
        [
            "--composition", comp,
            "--differential-abundance", da,
            "--annotation", ann,
            "--independent", ind
        ]
    )

    fingerprints = finish(
        "composition_bias", bias
    )

    anchors["bias_summary"] = fingerprints[
        "overall_composition_bias_summary.tsv"
    ]

    print("\n===== STAGE 4: PSEUDOBULK =====")

    pb = python_stage(
        "pseudobulk",
        "build_pseudobulk_counts.py",
        [
            "--discovery", disc,
            "--annotation", ann,
            "--independent", ind,
            "--composition", comp,
            "--bias", bias,
            "--publication-preparation", adapter
        ]
    )

    fingerprints = finish("pseudobulk", pb)

    for role, filename in {
        "pb_A1_counts": "A1/counts.tsv",
        "pb_B1_counts": "B1/counts.tsv",
        "pb_D1_counts": "D1/counts.tsv",
        "pb_genes": "gene_inventory.tsv"
    }.items():

        anchors[role] = fingerprints[filename]

    print("\n===== STAGE 5: STATISTICAL DESIGN =====")

    des = r_stage(
        "design",
        "prepare_pseudobulk_design.R",
        "verify_design.py",
        [pb],
        [pb]
    )

    fingerprints = finish("design", des)

    for role, filename in {
        "design_filters":
            "gene_filter_inventory.tsv",
        "design_normalisation":
            "sample_normalisation.tsv",
        "design_summary":
            "design_filtering_summary.tsv"
    }.items():

        anchors[role] = fingerprints[filename]

    print("\n===== STAGE 6: EDGER =====")

    edger = r_stage(
        "edger",
        "run_pseudobulk_edger.R",
        "verify_edger.py",
        [pb, des],
        [pb, des]
    )

    fingerprints = finish("edger", edger)

    anchors["edger_results"] = fingerprints[
        "edger_results.tsv"
    ]

    print("\n===== STAGE 7: DESEQ2 =====")

    deseq = r_stage(
        "deseq2",
        "run_pseudobulk_deseq2.R",
        "verify_deseq2.py",
        [pb, des, edger],
        [pb, des, edger]
    )

    fingerprints = finish("deseq2", deseq)

    anchors["deseq2_results"] = fingerprints[
        "deseq2_results.tsv"
    ]

    anchors["matched_de_results"] = fingerprints[
        "edger_deseq2_matched_results.tsv"
    ]

    print("\n===== STAGE 8: SIGNAL RECOVERY =====")

    recovery = python_stage(
        "signal_recovery",
        "evaluate_signal_recovery.py",
        [
            "--pseudobulk", pb,
            "--design", des,
            "--edger", edger,
            "--deseq2", deseq,
            "--independent", ind
        ]
    )

    finish("signal_recovery", recovery)

    print("\n===== FINAL WORKFLOW INTEGRITY =====")

    for path, expected in protected.items():

        require(
            sha(path) == expected,
            f"Protected workflow artifact changed: {path}"
        )

    require(
        len(stage_outputs) == 8
        and sum(
            row["artifacts"]
            for row in stage_summaries
        ) == 131,
        "Completed workflow inventory differs"
    )

    command(
        ["make", "validate"],
        env,
        output / "repository_validation.log"
    )

    guard()

    final_science = read(
        recovery / "validation.json"
    )

    write(
        output / "validation.json",
        {
            "status":
                "single_cell_statistical_workflow_completed",
            "audit_utc":
                datetime.now(timezone.utc).isoformat(),
            "published_commit": head,
            "synthetic_only": True,
            "completed_stages": 8,
            "verified_stage_artifacts": 131,
            "stages": stage_summaries,
            "elapsed_seconds": round(
                time.monotonic() - stage_start,
                3
            ),
            "primary_signal_recovery":
                final_science["primary_signal_recovery"],
            "protected_files_verified":
                len(protected),
            "contract_sha256":
                args.contract_sha256,
            "source_manifest_sha256":
                sha(SOURCE_MANIFEST),
            "historical_numerical_replay_compared":
                False,
            "real_data_approved": False,
            "hybrid_model_approved": False,
            "repository_unchanged": True,
            "git_commit_performed": False,
            "github_push_performed": False
        }
    )

    print("PASS: All eight statistical stages completed.")
    print("Output:", output)


if __name__ == "__main__":
    main()

