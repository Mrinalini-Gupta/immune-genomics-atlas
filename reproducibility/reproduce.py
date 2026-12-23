"""Regenerate supported outputs from verified aggregate research inputs."""

import argparse
import csv
import hashlib
import math
import os
import shutil
import subprocess

from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def digest(path):
    h = hashlib.sha256()

    with path.open("rb") as f:
        for block in iter(
            lambda: f.read(1024 * 1024), b""
        ):
            h.update(block)

    return h.hexdigest()


def read_tsv(path):
    with path.open(newline="") as f:
        return list(csv.reader(f, delimiter="\t"))


def verify_inputs():

    manifest = (
        ROOT /
        "reproducibility/input_manifest.tsv"
    )

    with manifest.open() as f:
        rows = list(
            csv.DictReader(f, delimiter="\t")
        )

    if len(rows) != 8:
        raise RuntimeError(
            "Unexpected input manifest length"
        )

    for row in rows:

        relative = Path(row["path"])

        if (
            relative.is_absolute() or
            ".." in relative.parts
        ):
            raise RuntimeError(
                "Invalid input manifest path"
            )

        path = ROOT / relative

        if not path.is_file():
            raise FileNotFoundError(path)

        if digest(path) != row["sha256"]:
            raise RuntimeError(
                f"Input checksum mismatch: {path}"
            )

    print(
        f"PASS: {len(rows)} declared inputs verified"
    )


def compare_tables(expected, observed):

    a = read_tsv(expected)
    b = read_tsv(observed)

    assert a and b
    assert a[0] == b[0], observed
    assert len(a) == len(b), observed

    for number, (left, right) in enumerate(
        zip(a[1:], b[1:]), 2
    ):

        assert len(left) == len(right), number

        for x, y in zip(left, right):

            if x == y:
                continue

            try:
                fx = float(x)
                fy = float(y)
            except ValueError:
                raise RuntimeError(
                    f"Text mismatch at row {number}: "
                    f"{x!r} versus {y!r}"
                )

            if not math.isclose(
                fx,
                fy,
                rel_tol=1e-10,
                abs_tol=1e-12
            ):
                raise RuntimeError(
                    f"Numerical mismatch at row {number}: "
                    f"{x} versus {y}"
                )

    print(
        "PASS: Numerical equivalence:",
        expected.name
    )


def verify_figure(path):

    assert path.is_file(), path

    with path.open("rb") as f:
        magic = f.read(8)

    if path.suffix == ".png":
        assert magic == b"\x89PNG\r\n\x1a\n"

    elif path.suffix == ".pdf":
        assert magic.startswith(b"%PDF-")

    assert path.stat().st_size > 1000

    print("PASS: Generated figure:", path.name)


def run_r(rscript, script, args, env):

    subprocess.run(
        [
            rscript,
            "--vanilla",
            str(script)
        ] + [str(x) for x in args],
        env=env,
        cwd=ROOT,
        check=True
    )


def reproduce_atlas(rscript, output, env):

    tables = (
        ROOT /
        "results/single_cell_atlas/tables"
    )

    destination = output / "single_cell_atlas"

    run_r(
        rscript,
        ROOT / "reproducibility/reproduce_atlas.R",
        [tables, destination],
        env
    )

    compare_tables(
        tables /
        "atlas_population_annotation_inventory.tsv",

        destination /
        "atlas_population_annotation_inventory.tsv"
    )

    for name in [
        "S01_Atlas_annotation_profile_counts",
        "S02_Atlas_annotation_fractions"
    ]:

        for ext in [".png", ".pdf"]:

            verify_figure(
                destination / (name + ext)
            )


def reproduce_tmem196(rscript, output, env):

    sandbox = output / "TMEM196"

    section = (
        sandbox /
        "results/pseudobulk_expression"
    )

    tables = section / "tables"
    figures = section / "figures"

    tables.mkdir(parents=True)
    figures.mkdir(parents=True)

    original = (
        ROOT /
        "results/pseudobulk_expression"
    )

    for name in [
        "TMEM196_controlled_pooled_evidence.tsv",
        "TMEM196_valid_method_evidence.tsv"
    ]:

        shutil.copy2(
            original / "tables" / name,
            tables / name
        )

    runenv = dict(env)
    runenv["OUT"] = str(sandbox)

    run_r(
        rscript,
        original / "analysis/exact_TMEM196.R",
        [],
        runenv
    )

    compare_tables(
        original /
        "tables/TMEM196_exact_model_evidence.tsv",

        tables /
        "TMEM196_exact_model_evidence.tsv"
    )

    for ext in [".png", ".pdf"]:

        verify_figure(
            figures /
            ("T02_TMEM196_exact_model_evidence" + ext)
        )


def main():

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--output",
        type=Path
    )

    parser.add_argument(
        "--rscript",
        default=os.environ.get(
            "IGA_RSCRIPT",
            "Rscript"
        )
    )

    parser.add_argument(
        "--r-library",
        default=os.environ.get(
            "IGA_R_LIBRARY",
            ""
        )
    )

    parser.add_argument(
        "--module",
        choices=[
            "all",
            "atlas",
            "tmem196",
            "verify"
        ],
        default="all"
    )

    args = parser.parse_args()

    verify_inputs()

    if args.module == "verify":
        return

    if args.output is None:
        parser.error("--output is required")

    output = args.output.resolve()

    output.mkdir(
        parents=True,
        exist_ok=False
    )

    env = dict(os.environ)

    if args.r_library:

        env["IGA_R_LIBRARY"] = str(
            Path(args.r_library).resolve()
        )

    else:

        env.pop("IGA_R_LIBRARY", None)

    completed = []

    if args.module in {"all", "atlas"}:

        reproduce_atlas(
            args.rscript,
            output,
            env
        )

        completed.append("atlas")

    if args.module in {"all", "tmem196"}:

        reproduce_tmem196(
            args.rscript,
            output,
            env
        )

        completed.append("tmem196")

    with (
        output / "reproduction_status.tsv"
    ).open("w", newline="") as f:

        writer = csv.writer(
            f,
            delimiter="\t",
            lineterminator="\n"
        )

        writer.writerow([
            "module",
            "status",
            "scope"
        ])

        for name in completed:

            writer.writerow([
                name,
                "PASS",
                "DERIVED_EVIDENCE_REPRODUCTION"
            ])

    print("PASS: Supported reproduction modules")


if __name__ == "__main__":
    main()
