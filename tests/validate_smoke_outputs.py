#!/usr/bin/env python3

"""Validate outputs from synthetic workflow smoke tests."""

import argparse
import csv
from pathlib import Path


EXPECTED_VARIANTS = {
    "sim002",
    "sim004",
    "sim006",
}

SIGNIFICANCE_THRESHOLD = 5e-8


def validate_nextflow(directory):
    log = directory / "smoke-test.log"

    content = log.read_text(encoding="utf-8")

    expected = (
        "ImmuneGenomics Atlas: "
        "Nextflow smoke test passed"
    )

    if expected not in content.splitlines():
        raise ValueError(
            "Nextflow expected output is missing."
        )

    print("PASS: Nextflow output validation.")


def validate_snakemake(directory):

    summary_path = directory / "summary.tsv"

    with summary_path.open(encoding="utf-8") as handle:
        summary = {
            row["metric"]: int(row["value"])
            for row in csv.DictReader(
                handle,
                delimiter="\t",
            )
        }

    expected_summary = {
        "total_variants": 6,
        "significant_variants": 3,
    }

    if summary != expected_summary:
        raise ValueError(
            f"Unexpected summary: {summary}"
        )

    variants_path = (
        directory / "significant_variants.tsv"
    )

    with variants_path.open(
        encoding="utf-8"
    ) as handle:
        variants = list(
            csv.DictReader(
                handle,
                delimiter="\t",
            )
        )

    actual_ids = {
        row["variant_id"]
        for row in variants
    }

    if actual_ids != EXPECTED_VARIANTS:
        raise ValueError(
            f"Unexpected variants: {actual_ids}"
        )

    if len(variants) != 3:
        raise ValueError(
            "Unexpected number of significant variants."
        )

    for variant in variants:
        p_value = float(variant["p_value"])

        if not 0 <= p_value < SIGNIFICANCE_THRESHOLD:
            raise ValueError(
                "Invalid or non-significant p-value."
            )

    print("PASS: Snakemake variant counts.")
    print("PASS: Snakemake variant identifiers.")
    print("PASS: Genome-wide significance filtering.")


def main():

    parser = argparse.ArgumentParser(
        description=__doc__
    )

    parser.add_argument(
        "--nextflow-dir",
        type=Path,
        required=True,
    )

    parser.add_argument(
        "--snakemake-dir",
        type=Path,
        required=True,
    )

    args = parser.parse_args()

    validate_nextflow(args.nextflow_dir)
    validate_snakemake(args.snakemake_dir)

    print(
        "PASS: All workflow smoke-test "
        "output validations."
    )


if __name__ == "__main__":
    main()
