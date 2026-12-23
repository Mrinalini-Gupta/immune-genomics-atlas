"""Run selected statistical modules from explicit input contracts."""

import argparse
import csv
import hashlib
import subprocess
import sys

from pathlib import Path


REQUIRED = {
    "GWAS_RAW",
    "ABUNDANCE_PRIMARY",
    "ABUNDANCE_PERMUTATIONS",
    "CROSS_GENE",
    "CROSS_PATHWAY",
    "ATLAS_ANNOTATION"
}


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
        "--contracts",
        required=True,
        type=Path
    )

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
        "--module",
        choices=[
            "all",
            "gwas",
            "statistics"
        ],
        default="all"
    )

    args = parser.parse_args()

    with args.contracts.open() as f:

        original = list(
            csv.DictReader(f, delimiter="\t")
        )

    identifiers = [
        row["input_id"]
        for row in original
    ]

    if len(identifiers) != len(set(identifiers)):

        raise RuntimeError(
            "Duplicate input identifiers"
        )

    rows = {
        row["input_id"]: row
        for row in original
    }

    selected = set(REQUIRED)

    if args.module == "gwas":

        selected = {"GWAS_RAW"}

    elif args.module == "statistics":

        selected.remove("GWAS_RAW")

    root = args.input_root.resolve()

    resolved = []

    for identifier in sorted(selected):

        row = rows[identifier]

        relative = Path(
            row["historical_local_path"]
        )

        if (
            relative.is_absolute() or
            ".." in relative.parts
        ):

            raise RuntimeError(
                f"Unsafe input path: {relative}"
            )

        p = (root / relative).resolve()

        if root not in p.parents:

            raise RuntimeError(
                f"Input escapes root: {p}"
            )

        if not p.is_file():

            raise FileNotFoundError(p)

        if p.stat().st_size != int(row["bytes"]):

            raise RuntimeError(
                f"Size mismatch: {identifier}"
            )

        if digest(p) != row["sha256"]:

            raise RuntimeError(
                f"SHA256 mismatch: {identifier}"
            )

        resolved.append({

            "input_id": identifier,
            "resolved_path": str(p),
            "sha256": row["sha256"]
        })

        print(
            "PASS: Verified input",
            identifier,
            flush=True
        )

    output = args.output.resolve()

    output.mkdir(
        parents=True,
        exist_ok=False
    )

    contract = output / "resolved_inputs.tsv"

    with contract.open(
        "w",
        newline=""
    ) as f:

        writer = csv.DictWriter(
            f,
            fieldnames=list(resolved[0]),
            delimiter="\t",
            lineterminator="\n"
        )

        writer.writeheader()
        writer.writerows(resolved)

    source = Path(__file__).resolve().parent

    if args.module in {"all", "gwas"}:

        gwas = next(
            row["resolved_path"]
            for row in resolved
            if row["input_id"] == "GWAS_RAW"
        )

        subprocess.run(
            [
                sys.executable,
                str(
                    source /
                    "gwas_reproduction.py"
                ),
                "--input",
                gwas,
                "--output",
                str(output / "gwas")
            ],
            check=True
        )

    if args.module in {"all", "statistics"}:

        subprocess.run(
            [
                args.rscript,
                "--vanilla",
                str(
                    source /
                    "statistical_reproduction.R"
                ),
                str(contract),
                str(output / "statistics")
            ],
            check=True
        )

    print(
        "PASS: Selected canonical modules executed"
    )


if __name__ == "__main__":
    main()
