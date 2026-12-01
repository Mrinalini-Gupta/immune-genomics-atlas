#!/usr/bin/env python3

"""Validate the ImmuneGenomics Atlas repository foundation."""

import json
import subprocess
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


REQUIRED_FILES = [
    "README.md",
    "LICENSE",
    "CITATION.cff",
    "CHANGELOG.md",
    ".gitignore",
    ".editorconfig",
    "docs/architecture.md",
    "docs/research/protocol.md",
    "docs/research/statistical-analysis-plan.md",
    "docs/research/data-governance.md",
    "docs/research/references.bib",
    "configs/execution-profiles.json",
    "workflows/nextflow/README.md",
    "workflows/snakemake/README.md",
    "src/python/README.md",
    "src/R/README.md",
    "scripts/bash/README.md",
    "data/manifests/README.md",
    "data/test_fixtures/README.md",
    "tests/README.md",
    "Makefile",
]


PROTECTED_PATHS = [
    "data/raw/sample.fastq.gz",
    "data/processed/atlas.h5ad",
    "data/genotypes/sample.vcf.gz",
    "data/raw/sample_metadata.csv",
    "data/test_fixtures/patient_data.csv",
    "credentials/token.txt",
    ".env",
    "work/test.txt",
    "results/unreviewed_results.tsv",
]


def is_ignored(relative_path):
    result = subprocess.run(
        [
            "git",
            "check-ignore",
            "--no-index",
            "-q",
            relative_path,
        ],
        cwd=ROOT,
        check=False,
    )

    if result.returncode not in (0, 1):
        raise RuntimeError(
            f"git check-ignore failed: {relative_path}"
        )

    return result.returncode == 0


def validate_files():
    for relative_path in REQUIRED_FILES:
        path = ROOT / relative_path

        if not path.is_file() or path.stat().st_size == 0:
            raise ValueError(
                f"Required file missing or empty: {relative_path}"
            )

        print(f"PASS: {relative_path}")


def validate_profiles():
    path = ROOT / "configs/execution-profiles.json"

    with path.open(encoding="utf-8") as handle:
        configuration = json.load(handle)

    profiles = configuration["profiles"]

    expected = {"local_test", "pilot", "production"}

    if set(profiles) != expected:
        raise ValueError("Unexpected execution profiles")

    for name, profile in profiles.items():
        for field in ("cpus", "memory_gb", "max_parallel_jobs"):
            if type(profile[field]) is not int or profile[field] < 1:
                raise ValueError(
                    f"Invalid resource setting: {name}/{field}"
                )

        print(f"PASS: Execution profile {name}")

    local = profiles["local_test"]

    if local["memory_gb"] > 4:
        raise ValueError("Local memory budget exceeds 4 GB")

    if local["allow_full_dataset"] is not False:
        raise ValueError("Full datasets enabled locally")


def validate_data_protection():
    for relative_path in PROTECTED_PATHS:
        if not is_ignored(relative_path):
            raise ValueError(
                f"Unprotected data path: {relative_path}"
            )

        print(f"PASS: Protected path {relative_path}")

    allowed_paths = [
        "data/manifests/README.md",
        "data/manifests/datasets.yaml",
        "data/test_fixtures/README.md",
        "results/README.md",
    ]

    for relative_path in allowed_paths:
        if is_ignored(relative_path):
            raise ValueError(
                f"Approved path incorrectly ignored: {relative_path}"
            )

        print(f"PASS: Approved path {relative_path}")


def main():
    print("===== REQUIRED FILES =====")
    validate_files()

    print("\n===== EXECUTION PROFILES =====")
    validate_profiles()

    print("\n===== DATA PROTECTION =====")
    validate_data_protection()

    print("\nPASS: Repository foundation validation complete.")


if __name__ == "__main__":
    main()
