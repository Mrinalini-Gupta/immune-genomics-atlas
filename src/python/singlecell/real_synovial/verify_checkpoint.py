"""Verify frozen real synovial checkpoints without refitting models."""

import argparse
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path


def require(condition, message):

    if not condition:
        raise RuntimeError(message)


def read_json(path):

    return json.loads(
        Path(path).read_text()
    )


def sha256(path):

    digest = hashlib.sha256()

    with Path(path).open("rb") as stream:
        for block in iter(
            lambda: stream.read(4194304), b""
        ):
            digest.update(block)

    return digest.hexdigest()


def safe_path(root, relative):

    root = Path(root).resolve()

    relative = Path(relative)

    require(
        not relative.is_absolute()
        and ".." not in relative.parts,
        f"Unsafe relative path: {relative}"
    )

    path = (root / relative).resolve()

    require(
        path.is_relative_to(root),
        f"Path escapes permitted root: {relative}"
    )

    return path


def verify_file(path, expected, cache):

    path = Path(path).resolve()

    require(
        path.is_file(),
        f"Missing required file: {path}"
    )

    if path not in cache:

        cache[path] = sha256(path)

    require(
        cache[path] == expected,
        f"Checksum mismatch: {path}"
    )


def verify_outputs(folder, manifest, cache):

    for relative, expected in manifest[
        "output_checksums"
    ].items():

        verify_file(
            safe_path(folder, relative),
            expected,
            cache
        )


def verify(root, contract):

    root = Path(root).resolve()

    scratch = root / "scratch"

    checkpoint = safe_path(
        root,
        contract["checkpoint_path"]
    )

    require(
        checkpoint.is_relative_to(scratch.resolve()),
        "Checkpoint is outside local scratch"
    )

    checked = {}

    manifest_path = checkpoint / "validation.json"

    verify_file(
        manifest_path,
        contract["checkpoint_manifest_sha256"],
        checked
    )

    report = read_json(manifest_path)

    require(
        report["status"] ==
            "real_synovial_snakemake_reproducibility_ready"
        and report["published_commit"] ==
            contract["historical_base_commit"],
        "Unexpected historical checkpoint status"
    )

    for field, value in contract[
        "expected_reproducibility_metrics"
    ].items():

        require(
            report[field] == value,
            f"Historical metric differs: {field}"
        )

    verify_outputs(
        checkpoint,
        report,
        checked
    )

    protected = read_json(
        checkpoint / "verified_source_checksums.json"
    )

    require(
        len(protected) ==
            contract["expected_reproducibility_metrics"][
                "unique_protected_sources_verified"
            ],
        "Protected source inventory differs"
    )

    for relative, digest in protected.items():

        path = safe_path(root, relative)

        require(
            path.is_relative_to(scratch.resolve()),
            "Protected source outside scratch"
        )

        verify_file(
            path,
            digest,
            checked
        )

    for name, source in contract[
        "source_checkpoints"
    ].items():

        folder = safe_path(
            root,
            source["relative_path"]
        )

        require(
            folder.is_relative_to(scratch.resolve()),
            "Source checkpoint outside scratch"
        )

        source_manifest = folder / "validation.json"

        verify_file(
            source_manifest,
            source["manifest_sha256"],
            checked
        )

        evidence = read_json(source_manifest)

        require(
            evidence["status"] == source["status"]
            and evidence["published_commit"] ==
                contract["historical_base_commit"],
            f"Unexpected source checkpoint: {name}"
        )

        verify_outputs(
            folder,
            evidence,
            checked
        )

        print("PASS:", name)

    return {
        "status": "real_synovial_checkpoint_verification_passed",
        "audit_utc": datetime.now(
            timezone.utc
        ).isoformat(),
        "historical_base_commit":
            contract["historical_base_commit"],
        "source_checkpoints_verified":
            len(contract["source_checkpoints"]),
        "protected_sources_verified": len(protected),
        "unique_files_checksummed": len(checked),
        "historical_reproducibility_metrics_verified":
            len(contract["expected_reproducibility_metrics"]),
        "historical_replay_tables_verified":
            report["integration_byte_identical_tables"],
        "new_model_fits_performed": False,
        "new_integration_replay_performed": False,
        "verification_scope":
            "local_artifact_integrity_and_historical_receipts"
    }


def main():

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--root", required=True, type=Path
    )

    parser.add_argument(
        "--contract", required=True, type=Path
    )

    parser.add_argument(
        "--output", required=True, type=Path
    )

    args = parser.parse_args()

    root = args.root.resolve()
    output = args.output.resolve()

    require(
        output.is_relative_to(
            (root / "scratch").resolve()
        ),
        "Verification receipt must remain in scratch"
    )

    require(
        not output.exists(),
        "Receipt already exists; choose a new output "
        "or archive the previous receipt first"
    )

    contract = read_json(args.contract)

    receipt = verify(root, contract)

    receipt["release_contract_sha256"] = sha256(
        args.contract
    )

    output.parent.mkdir(
        parents=True, exist_ok=True
    )

    temporary = output.with_suffix(
        output.suffix + ".tmp"
    )

    temporary.write_text(
        json.dumps(
            receipt,
            indent=2,
            sort_keys=True
        ) + "\n"
    )

    temporary.replace(output)

    print(json.dumps(receipt, indent=2))


if __name__ == "__main__":
    main()
