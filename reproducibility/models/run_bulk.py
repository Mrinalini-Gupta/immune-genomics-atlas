"""Verify historical input identities and refit primary bulk models."""

import argparse
import csv
import hashlib
import subprocess

from pathlib import Path


HERE = Path(__file__).resolve().parent


def digest(path):

    h = hashlib.sha256()

    with path.open("rb") as f:

        for block in iter(
            lambda: f.read(4 * 1024 * 1024),
            b""
        ):

            h.update(block)

    return h.hexdigest()


def main():

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--input-root",
        required=True,
        type=Path
    )

    parser.add_argument(
        "--output",
        required=True,
        type=Path
    )

    parser.add_argument(
        "--rscript",
        default="Rscript"
    )

    parser.add_argument(
        "--verify-only",
        action="store_true"
    )

    args = parser.parse_args()

    manifest = HERE / "bulk_input_manifest.tsv"

    with manifest.open(newline="") as f:

        rows = list(
            csv.DictReader(f, delimiter="\t")
        )

    expected = {

        "primary_model_inputs.rds",
        "M01_primary_results.tsv",
        "limma_voom_fit.rds",
        "deseq2_fit.rds"
    }

    if (
        len(rows) != 4
        or {r["filename"] for r in rows} != expected
    ):

        raise RuntimeError(
            "Unexpected bulk input manifest"
        )

    for row in rows:

        name = row["filename"]

        path = args.input_root / name

        if not path.is_file():

            raise FileNotFoundError(path)

        if path.stat().st_size != int(row["bytes"]):

            raise RuntimeError(
                f"Input size mismatch: {name}"
            )

        if digest(path) != row["sha256"]:

            raise RuntimeError(
                f"Input checksum mismatch: {name}"
            )

        print(
            "PASS: Verified", name, flush=True
        )

    if args.verify_only:
        return

    if args.output.exists():

        raise FileExistsError(args.output)

    subprocess.run(

        [

            args.rscript,

            "--vanilla",

            str(HERE / "refit_bulk.R"),

            str(args.input_root.resolve()),

            str(args.output.resolve())
        ],

        check=True
    )

    with (
        args.output /
        "bulk_model_equivalence.tsv"
    ).open() as f:

        checks = list(
            csv.DictReader(f, delimiter="\t")
        )

    if (
        len(checks) != 7
        or any(r["status"] != "PASS" for r in checks)
    ):

        raise RuntimeError(
            "Bulk model validation incomplete"
        )

    print("PASS: Canonical bulk reproduction")


if __name__ == "__main__":

    main()
