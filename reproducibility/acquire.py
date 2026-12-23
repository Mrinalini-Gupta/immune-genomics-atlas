"""Acquire or verify original research files using frozen identities."""

import argparse
import csv
import hashlib
import os
import shutil
import tempfile
import urllib.request

from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def digest(path):

    h = hashlib.sha256()

    with path.open("rb") as f:

        for block in iter(
            lambda: f.read(4 * 1024 * 1024),
            b""
        ):

            h.update(block)

    return h.hexdigest()


def load_contracts():

    manifest = (
        ROOT /
        "reproducibility/acquisition_manifest.tsv"
    )

    with manifest.open(newline="") as f:

        rows = list(
            csv.DictReader(f, delimiter="\t")
        )

    contracts = {
        r["input_id"]: r
        for r in rows
    }

    if len(contracts) != len(rows):

        raise RuntimeError(
            "Duplicate acquisition input IDs"
        )

    return contracts


def verify(path, contract):

    if not path.is_file():

        raise FileNotFoundError(path)

    if path.stat().st_size != int(
        contract["bytes"]
    ):

        raise RuntimeError(
            f"File-size mismatch: {path}"
        )

    actual = digest(path)

    if actual != contract["sha256"]:

        raise RuntimeError(
            f"SHA256 mismatch: {path}"
        )

    print(
        "PASS:",
        contract["input_id"],
        actual
    )


def download(contract, output):

    url = contract["source_url"]

    if not url.startswith("https://"):

        raise RuntimeError(
            "Only HTTPS acquisition is allowed"
        )

    output = output.resolve()

    output.mkdir(
        parents=True,
        exist_ok=True
    )

    filename = contract["filename"]

    if Path(filename).name != filename:

        raise RuntimeError(
            "Unsafe acquisition filename"
        )

    destination = output / filename

    if destination.exists():

        verify(destination, contract)

        print(
            "Existing verified file retained"
        )

        return

    expected = int(contract["bytes"])

    if shutil.disk_usage(output).free < (
        expected + 100 * 1024**2
    ):

        raise RuntimeError(
            "Insufficient disk space"
        )

    fd, name = tempfile.mkstemp(
        prefix=".partial-",
        dir=output
    )

    os.close(fd)

    partial = Path(name)

    try:

        request = urllib.request.Request(

            url,

            headers={
                "User-Agent":
                    "ImmuneGenomicsAtlas/1.0"
            }
        )

        received = 0

        with urllib.request.urlopen(
            request,
            timeout=120
        ) as response:

            if not response.geturl().startswith(
                "https://"
            ):

                raise RuntimeError(
                    "Unexpected non-HTTPS redirect"
                )

            with partial.open("wb") as f:

                while True:

                    block = response.read(
                        4 * 1024 * 1024
                    )

                    if not block:
                        break

                    received += len(block)

                    if received > expected:

                        raise RuntimeError(
                            "Download exceeds frozen file size"
                        )

                    f.write(block)

        verify(partial, contract)

        if destination.exists():

            raise FileExistsError(
                destination
            )

        partial.rename(destination)

        print(
            "Verified acquisition:",
            destination
        )

    finally:

        if partial.exists():

            partial.unlink()


def main():

    parser = argparse.ArgumentParser()

    parser.add_argument(

        "action",

        choices=[
            "list",
            "verify",
            "download"
        ]
    )

    parser.add_argument("--input-id")

    parser.add_argument(
        "--file",
        type=Path
    )

    parser.add_argument(
        "--output",
        type=Path
    )

    parser.add_argument(
        "--accept-source-terms",
        action="store_true"
    )

    args = parser.parse_args()

    contracts = load_contracts()

    if args.action == "list":

        for identifier, row in contracts.items():

            print(
                identifier,
                row["accession"],
                row["filename"],
                row["historical_identity"]
            )

        return

    if args.input_id not in contracts:

        parser.error(
            "A valid --input-id is required"
        )

    contract = contracts[args.input_id]

    if args.action == "verify":

        if args.file is None:

            parser.error(
                "--file is required"
            )

        verify(
            args.file,
            contract
        )

    elif args.action == "download":

        if not args.accept_source_terms:

            parser.error(
                "Review the original source conditions "
                "and provide --accept-source-terms"
            )

        if args.output is None:

            parser.error(
                "--output is required"
            )

        download(
            contract,
            args.output
        )


if __name__ == "__main__":

    main()
