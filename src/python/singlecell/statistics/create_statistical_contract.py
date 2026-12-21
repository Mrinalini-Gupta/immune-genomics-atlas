#!/usr/bin/env python3
"""Build an integrity contract from a published upstream replay."""

import argparse
import hashlib
import json
import re
import subprocess

from pathlib import Path


INDEPENDENT_FILES = [
    "clean/synthetic_clean.h5ad",
    "challenge/synthetic_challenge.h5ad",
    "qc/qc_predictions.tsv",
    "qc/synthetic_qc_filtered.h5ad",
    "model/independent_predictions.tsv",
    "model/frozen_candidate_specification.json",
    "model/independent_evaluation.json"
]

TRUTH = {
    "clean_truth": (
        "clean/cell_ground_truth.tsv",
        "e61f954ad48d81d2be59003eaa821c941ad9492e03a2db8cac3149771156a68b"
    ),
    "challenge_truth": (
        "challenge/challenge_ground_truth.tsv",
        "2d13cfb677c38b0025a268c9ef944ba0d93c7ec240db96f9f4206e085ee6be10"
    ),
    "gene_truth": (
        "clean/gene_ground_truth.tsv",
        "c145191a3e6241f58d223df046c35ca7be210f42a917065057cbdf3ce259abeb"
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


def write(path, obj):

    path.write_text(
        json.dumps(
            obj, indent=2,
            sort_keys=True,
            allow_nan=False
        ) + "\n"
    )


def verify_mapping(folder, mapping, count):

    require(
        isinstance(mapping, dict)
        and len(mapping) == count,
        "Unexpected manifest inventory"
    )

    for name, expected in mapping.items():

        path = folder / name

        require(
            path.resolve() == path
            and path.is_relative_to(folder)
            and path.is_file()
            and isinstance(expected, str)
            and re.fullmatch(
                r"[0-9a-f]{64}", expected
            ) is not None
            and sha(path) == expected,
            f"Unverified manifest member: {name}"
        )


def main():

    parser = argparse.ArgumentParser(
        description=__doc__
    )

    parser.add_argument(
        "--upstream", type=Path, required=True
    )

    parser.add_argument(
        "--output", type=Path, required=True
    )

    args = parser.parse_args()

    root = Path.cwd().resolve()

    git_root = Path(
        subprocess.check_output(
            ["git", "rev-parse", "--show-toplevel"],
            text=True
        ).strip()
    ).resolve()

    require(
        root == git_root,
        "Run from the repository root"
    )

    upstream = args.upstream.resolve()

    output = args.output.resolve()

    require(
        upstream.is_relative_to(root / "scratch")
        and upstream.is_dir()
        and output.is_relative_to(root / "scratch")
        and not output.exists()
        and output.parent.is_dir()
        and not output.is_relative_to(upstream),
        "Invalid upstream or contract output directory"
    )

    ind = upstream / "independent"
    disc = upstream / "discovery"
    ann = upstream / "annotation"

    discovery_manifest = (
        disc / "frozen_discovery_checksums.json"
    )

    annotation_manifest = (
        ann / "frozen_annotation_checksums.json"
    )

    discovery_hashes = read(discovery_manifest)

    annotation_hashes = read(annotation_manifest)

    verify_mapping(disc, discovery_hashes, 41)

    verify_mapping(ann, annotation_hashes, 27)

    for arm in [
        "A_baseline_qc",
        "B_hybrid_qc",
        "C_clean_reference"
    ]:

        require(
            arm + "/discovery_processed.h5ad"
            in discovery_hashes
            and arm + "/frozen_annotation_predictions.tsv"
            in annotation_hashes,
            "Essential frozen analytical input missing"
        )

    for folder, expected in [
        (
            disc,
            "single_cell_discovery_predictions_frozen"
        ),
        (
            ann,
            "single_cell_annotation_predictions_frozen"
        )
    ]:

        evidence = read(
            folder / "validation.json"
        )

        require(
            evidence["status"] == expected
            and evidence["synthetic_only"] is True
            and evidence["real_data_approved"] is False,
            "Invalid synthetic checkpoint"
        )

    roles = {
        "discovery_manifest": discovery_manifest,
        "annotation_manifest": annotation_manifest,
        "independent_validation":
            ind / "validation.json"
    }

    for role, (name, expected) in TRUTH.items():

        path = ind / name

        require(
            path.is_file()
            and sha(path) == expected,
            f"Fixed simulation truth differs: {role}"
        )

        roles[role] = path

    independent = {
        name: sha(ind / name)
        for name in INDEPENDENT_FILES
    }

    verify_mapping(ind, independent, 7)

    subprocess.run(
        [
            "git", "check-ignore",
            "-q", "--no-index",
            str(output / "upstream_contract.json")
        ],
        check=True
    )

    output.mkdir()

    independent_manifest = (
        output / "independent_input_checksums.json"
    )

    write(independent_manifest, independent)

    roles["independent_manifest"] = (
        independent_manifest
    )

    contract = {
        "schema_version": 1,
        "synthetic_only": True,
        "independent": str(ind.relative_to(root)),
        "discovery": str(disc.relative_to(root)),
        "annotation": str(ann.relative_to(root)),
        "independent_manifest": str(
            independent_manifest.relative_to(root)
        ),
        "sha256": {
            role: sha(path)
            for role, path in roles.items()
        }
    }

    contract_path = output / "upstream_contract.json"

    write(contract_path, contract)

    digest = sha(contract_path)

    (
        output / "contract_sha256.txt"
    ).write_text(digest + "\n")

    print("PASS: 41 discovery artifacts.")
    print("PASS: 27 annotation artifacts.")
    print("PASS: Seven independent input artifacts.")
    print("PASS: Three fixed simulation truth fingerprints.")
    print("Contract:", contract_path)
    print("SHA256:", digest)


if __name__ == "__main__":
    main()

