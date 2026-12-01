#!/usr/bin/env python3

"""Validate synthetic NGS quality-control workflow outputs."""

import argparse
import csv
from pathlib import Path
from zipfile import ZipFile


EXPECTED = {
    "high_quality": "PASS",
    "degraded_quality": "FAIL",
}


def validate_sample(results, sample, expected):

    archive_path = (
        results / "fastqc" /
        f"{sample}_fastqc.zip"
    )

    html_path = (
        results / "fastqc" /
        f"{sample}_fastqc.html"
    )

    if (
        not html_path.is_file()
        or html_path.stat().st_size == 0
    ):
        raise ValueError(
            f"Missing FastQC HTML: {html_path}"
        )

    with ZipFile(archive_path) as archive:

        if archive.testzip() is not None:
            raise ValueError(
                f"Corrupt FastQC ZIP: {archive_path}"
            )

        summary_name = next(
            name for name in archive.namelist()
            if name.endswith("/summary.txt")
        )

        data_name = next(
            name for name in archive.namelist()
            if name.endswith("/fastqc_data.txt")
        )

        summary = archive.read(
            summary_name
        ).decode("utf-8")

        data = archive.read(
            data_name
        ).decode("utf-8")

    statuses = {}

    for line in summary.splitlines():

        status, module, filename = line.split("\t")

        statuses[module] = status

    metrics = {}

    for line in data.splitlines():

        if line.startswith((
            "Encoding\t",
            "Total Sequences\t",
            "Sequence length\t",
        )):
            key, value = line.split("\t", 1)
            metrics[key] = value

    if "Sanger" not in metrics["Encoding"]:
        raise ValueError(
            f"Incorrect encoding for {sample}"
        )

    if int(metrics["Total Sequences"]) != 500:
        raise ValueError(
            f"Incorrect read count for {sample}"
        )

    if metrics["Sequence length"] != "75":
        raise ValueError(
            f"Incorrect sequence length for {sample}"
        )

    actual = statuses[
        "Per base sequence quality"
    ]

    if actual != expected:
        raise ValueError(
            f"{sample}: expected {expected}, "
            f"observed {actual}"
        )

    print(
        f"PASS: {sample} | "
        f"500 reads | "
        f"Phred+33 | QC={actual}"
    )

    return {
        "sample": sample,
        "reads": 500,
        "read_length": 75,
        "encoding": metrics["Encoding"],
        "per_base_quality": actual,
        "expected_status": expected,
    }


def main():

    parser = argparse.ArgumentParser(
        description=__doc__
    )

    parser.add_argument(
        "--results",
        type=Path,
        required=True,
    )

    args = parser.parse_args()

    observed_archives = {
        path.name
        for path in (
            args.results / "fastqc"
        ).glob("*_fastqc.zip")
    }

    expected_archives = {
        f"{sample}_fastqc.zip"
        for sample in EXPECTED
    }

    if observed_archives != expected_archives:
        raise ValueError("Unexpected FastQC report set")

    rows = [
        validate_sample(
            args.results,
            sample,
            status,
        )
        for sample, status in EXPECTED.items()
    ]

    report = (
        args.results /
        "multiqc/multiqc_report.html"
    )

    if (
        not report.is_file()
        or report.stat().st_size == 0
    ):
        raise ValueError("Missing MultiQC report")

    summary = (
        args.results /
        "qc_validation_summary.tsv"
    )

    with summary.open(
        "w",
        encoding="utf-8",
        newline="",
    ) as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=list(rows[0]),
            delimiter="\t",
        )

        writer.writeheader()
        writer.writerows(rows)

    print("PASS: MultiQC HTML report exists.")
    print("PASS: FASTQ encoding regression test.")
    print("PASS: All NGS quality-control checks.")
    print(f"Summary: {summary}")


if __name__ == "__main__":
    main()
