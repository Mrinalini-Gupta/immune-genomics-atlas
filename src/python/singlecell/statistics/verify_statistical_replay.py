#!/usr/bin/env python3
"""Verify exact scientific reproducibility of the fixed benchmark."""

import argparse
import csv
import hashlib
import json

from pathlib import Path


RELEASE = Path(__file__).resolve().parents[4]

BASELINE = (
    RELEASE / "benchmarks/singlecell/statistics"
    / "numerical_reproducibility_results.tsv"
)

STAGES = {
    "composition": (
        "single_cell_donor_composition_review_ready",
        13, 11
    ),
    "differential_abundance": (
        "single_cell_differential_abundance_review_ready",
        10, 8
    ),
    "composition_bias": (
        "single_cell_composition_bias_review_ready",
        15, 13
    ),
    "pseudobulk": (
        "single_cell_pseudobulk_aggregation_review_ready",
        35, 33
    ),
    "design": (
        "single_cell_pseudobulk_design_review_ready",
        14, 11
    ),
    "edger": (
        "single_cell_edger_review_ready",
        14, 9
    ),
    "deseq2": (
        "single_cell_deseq2_review_ready",
        16, 11
    ),
    "signal_recovery": (
        "single_cell_signal_recovery_review_ready",
        14, 11
    )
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

    return json.loads(path.read_text())


def load_reference(path=BASELINE):

    with Path(path).open(newline="") as stream:

        rows = list(
            csv.DictReader(
                stream, delimiter="\t"
            )
        )

    require(
        len(rows) == 107
        and len({
            (row["stage"], row["artifact"])
            for row in rows
        }) == 107
        and all(
            row["historical_sha256"]
            == row["fresh_sha256"]
            and row["byte_identical"] == "True"
            and row["comparison_passed"] == "True"
            for row in rows
        ),
        "Invalid numerical regression reference"
    )

    return rows


def verify_table(path, expected):

    require(
        path.is_file()
        and sha(path) == expected,
        f"Exact scientific table differs: {path}"
    )


def verify_replay(folder):

    folder = Path(folder).resolve()

    evidence = read(
        folder / "validation.json"
    )

    require(
        evidence["status"]
        == "single_cell_statistical_workflow_completed"
        and evidence["completed_stages"] == 8
        and evidence["verified_stage_artifacts"] == 131
        and evidence["synthetic_only"] is True
        and evidence["real_data_approved"] is False,
        "Incomplete synthetic statistical workflow"
    )

    rows = load_reference()

    verified_tables = 0
    verified_artifacts = 0

    for stage, (status, count, tables) in STAGES.items():

        stage_dir = folder / stage

        stage_evidence = read(
            stage_dir / "validation.json"
        )

        require(
            stage_evidence["status"] == status
            and stage_evidence["synthetic_only"] is True,
            f"Invalid stage evidence: {stage}"
        )

        mapping = stage_evidence["output_checksums"]

        require(
            len(mapping) == count,
            f"Artifact inventory differs: {stage}"
        )

        for name, expected in mapping.items():

            path = stage_dir / name

            require(
                path.resolve() == path
                and path.is_relative_to(stage_dir)
                and path.is_file()
                and sha(path) == expected,
                f"Stage artifact differs: {stage}/{name}"
            )

            verified_artifacts += 1

        reference = [
            row for row in rows
            if row["stage"] == stage
        ]

        require(
            len(reference) == tables
            and {
                row["artifact"] for row in reference
            } == {
                name for name in mapping
                if name.endswith(".tsv")
            },
            f"Scientific table inventory differs: {stage}"
        )

        for row in reference:

            name = row["artifact"]

            path = stage_dir / name

            require(
                path.resolve() == path
                and path.is_relative_to(stage_dir),
                "Unsafe reference path"
            )

            verify_table(
                path,
                row["historical_sha256"]
            )

            verified_tables += 1

        print(
            "PASS:", stage,
            "| exact tables:", tables,
            "| verified artifacts:", count
        )

    require(
        verified_tables == 107
        and verified_artifacts == 131,
        "Incomplete numerical regression verification"
    )

    print("PASS: All 107 scientific tables byte-identical.")
    print("PASS: All 131 stage artifacts verified.")

    return {
        "scientific_tables_verified": verified_tables,
        "stage_artifacts_verified": verified_artifacts,
        "exact_reproducibility": True
    }


def main():

    parser = argparse.ArgumentParser(
        description=__doc__
    )

    parser.add_argument(
        "--replay", type=Path, required=True
    )

    args = parser.parse_args()

    result = verify_replay(args.replay)

    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()

