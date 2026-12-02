#!/usr/bin/env python3

"""Conservative GRCh37 SNP-only GWAS standardisation."""

import argparse
import csv
import gzip
import hashlib
import json
import math
import os
import subprocess

from collections import Counter
from decimal import Decimal
from pathlib import Path

from audit_gwas import COLUMNS, MISSING
from audit_reference_alleles import IndexedFasta

BASES = set("ACGT")

HEADER = [
    "chromosome",
    "position_grch37",
    "reference_allele",
    "alternate_allele",
    "variant_key",
    "rsid",
    "effect_allele",
    "other_allele",
    "beta",
    "standard_error",
    "p_value",
    "negative_log10_p",
    "palindromic",
    "position_grch38_reported",
    "source_row",
]


def sha256(path):

    with path.open("rb") as handle:
        return hashlib.file_digest(
            handle, "sha256"
        ).hexdigest()


def disposition(ea, oa):

    if (
        not ea or not oa
        or not set(ea) <= BASES
        or not set(oa) <= BASES
        or ea == oa
    ):
        return "invalid_alleles"

    if len(ea) == len(oa) == 1:
        return "retained_SNP"

    if len(ea) != len(oa):
        return "deferred_length_changing"

    return "deferred_multi_base"


def negative_log10p(text):

    # Preserve the exact original p-value separately.
    # Decimal prevents underflow during parsing.

    p = Decimal(text)

    if not p.is_finite() or not 0 < p <= 1:
        raise ValueError(f"Invalid p-value: {text}")

    exponent = p.adjusted()

    mantissa = float(p.scaleb(-exponent))

    return -(exponent + math.log10(mantissa))


def self_test():

    assert disposition("G", "A") == "retained_SNP"

    assert disposition("AT", "A") == (
        "deferred_length_changing"
    )

    assert disposition("AC", "GT") == (
        "deferred_multi_base"
    )

    assert disposition("NA", "A") == "invalid_alleles"

    assert disposition("A", "A") == "invalid_alleles"

    assert negative_log10p("1e-500") == 500

    assert abs(
        negative_log10p("0.05")
        - 1.301029995663981
    ) < 1e-12

    assert negative_log10p("1") == 0

    print("PASS: Synthetic standardisation tests.")


def main():

    parser = argparse.ArgumentParser()

    parser.add_argument("--input", type=Path, required=True)

    parser.add_argument("--reference", type=Path, required=True)

    parser.add_argument("--previous", type=Path, required=True)

    parser.add_argument("--output", type=Path, required=True)

    args = parser.parse_args()

    self_test()

    previous = json.loads(
        args.previous.read_text()
    )

    input_hash = sha256(args.input)

    assert input_hash == previous["input_sha256"]

    assert sha256(args.reference) == (
        previous["reference_fasta_sha256"]
    )

    assert sha256(
        Path(str(args.reference) + ".fai")
    ) == previous["reference_index_sha256"]

    print("PASS: Scientific input and reference hashes.")

    out = args.output

    unsorted = out / "snps.unsorted.tsv"

    sorted_data = out / "snps.sorted.tsv"

    excluded = out / "deferred_and_quarantined.tsv.gz"

    counts = Counter()

    chromosome_counts = Counter()

    reference = IndexedFasta(args.reference)

    try:

        with (
            gzip.open(args.input, "rt", newline="") as source,
            unsorted.open("w", newline="") as retained,
            gzip.open(
                excluded, "wt",
                compresslevel=3, newline=""
            ) as deferred
        ):

            reader = csv.reader(source, delimiter="\t")

            assert next(reader) == COLUMNS

            writer = csv.writer(
                retained,
                delimiter="\t",
                lineterminator="\n"
            )

            rejected = csv.writer(
                deferred,
                delimiter="\t",
                lineterminator="\n"
            )

            rejected.writerow(
                COLUMNS + ["source_row", "reason"]
            )

            for row_number, row in enumerate(reader, 1):

                counts["total_rows"] += 1

                if row_number % 1000000 == 0:

                    print(
                        f"Processed {row_number:,} records",
                        flush=True
                    )

                assert len(row) == len(COLUMNS)

                (
                    rsid, chrom, pos, ea, oa,
                    beta, se, p, hg19_id, pos38
                ) = row

                category = disposition(ea, oa)

                counts[category] += 1

                if category != "retained_SNP":

                    rejected.writerow(
                        row + [row_number, category]
                    )

                    continue

                position = int(pos)

                assert 1 <= int(chrom) <= 22

                assert position > 0

                actual_ref = reference.fetch(
                    "chr" + chrom,
                    position,
                    1
                )

                assert actual_ref == oa

                assert hg19_id == (
                    f"{chrom}_{pos}_{oa}_{ea}"
                )

                assert math.isfinite(float(beta))

                assert math.isfinite(float(se))

                assert float(se) > 0

                logp = negative_log10p(p)

                if float(p) == 0:

                    counts["retained_p_underflow"] += 1

                palindrome = int(
                    {ea, oa} in (
                        {"A", "T"},
                        {"C", "G"}
                    )
                )

                counts["retained_palindromic"] += palindrome

                if rsid.strip().upper() in MISSING:

                    rsid = "."

                    counts["retained_missing_rsid"] += 1

                if pos38.strip().upper() in MISSING:

                    pos38 = "."

                    counts["retained_missing_grch38"] += 1

                key = f"{chrom}:{position}:{oa}:{ea}"

                writer.writerow([
                    chrom,
                    position,
                    oa,
                    ea,
                    key,
                    rsid,
                    ea,
                    oa,
                    beta,
                    se,
                    p,
                    format(logp, ".12g"),
                    palindrome,
                    pos38,
                    row_number
                ])

                chromosome_counts[chrom] += 1

    finally:

        reference.close()

    expected = {

        "total_rows": 13297690,

        "retained_SNP": 11840928,

        "deferred_length_changing": 1444162,

        "deferred_multi_base": 8466,

        "invalid_alleles": 4134,
    }

    for key, value in expected.items():

        assert counts[key] == value, (
            key, counts[key], value
        )

    assert sum(
        counts[key]
        for key in expected
        if key != "total_rows"
    ) == counts["total_rows"]

    assert sum(
        chromosome_counts.values()
    ) == counts["retained_SNP"]

    print("PASS: Complete record accounting.")

    print("Sorting SNP records on disk...", flush=True)

    env = dict(os.environ)

    env["LC_ALL"] = "C"

    subprocess.run(
        [
            "sort",
            "-S", "256M",
            "-T", str(out),
            "-k1,1n",
            "-k2,2n",
            "-k3,3",
            "-k4,4",
            "-o", str(sorted_data),
            str(unsorted)
        ],
        env=env,
        check=True
    )

    print("PASS: SNP sorting completed.")

    print("Validating sorted records...", flush=True)

    last = None

    checked = 0

    with sorted_data.open() as handle:

        for line in handle:

            row = line.rstrip("\n").split("\t")

            assert len(row) == len(HEADER)

            key = (
                int(row[0]),
                int(row[1]),
                row[2],
                row[3]
            )

            if last is not None:

                assert key > last, (
                    "Duplicate or unsorted SNP", key
                )

            last = key

            assert row[4] == (
                f"{row[0]}:{row[1]}:{row[2]}:{row[3]}"
            )

            assert row[2] == row[7]

            assert row[3] == row[6]

            checked += 1

    assert checked == counts["retained_SNP"]

    print("PASS: All SNP keys unique and correctly sorted.")

    # Add a header suitable for tabix indexing.

    output_table = out / "standardised_snps.tsv"

    with (
        output_table.open("wb") as target,
        sorted_data.open("rb") as source
    ):

        target.write(
            ("#" + "\t".join(HEADER) + "\n").encode()
        )

        for block in iter(
            lambda: source.read(1024 * 1024),
            b""
        ):

            target.write(block)

    report = {

        "dataset": "ishigaki_2022_ra_eur",

        "genome_build": "GRCh37",

        "analysis_subset": "autosomal_SNP_only_pilot",

        "input_sha256": input_hash,

        "reference_sha256":
            previous["reference_fasta_sha256"],

        "record_counts": dict(counts),

        "retained_by_chromosome":
            dict(chromosome_counts),

        "sorted_unique_SNP_records": checked,

        "deferred_and_quarantined_records":
            counts["total_rows"] - checked,

        "original_beta_preserved": True,

        "original_standard_error_preserved": True,

        "original_p_value_preserved": True,

        "reference_alleles_rechecked": True,

        "raw_data_modified": False,

        "limitations": [

            "SNP-only pilot, not complete variant harmonisation.",

            "Indels and multi-base substitutions deferred.",

            "Palindromic SNPs retained for within-study QC.",

            "GRCh38 coordinates retained as reported, not verified mappings.",

            "Missing allele frequencies and per-variant sample sizes not imputed.",

            "Scientific reuse remains subject to governance review."
        ]
    }

    (
        out / "standardisation_report.json"
    ).write_text(
        json.dumps(report, indent=2) + "\n"
    )

    # Delete only intermediate files created by this run.

    unsorted.unlink()

    sorted_data.unlink()

    print(json.dumps(report, indent=2))

    print("PASS: SNP-only standardisation completed.")


if __name__ == "__main__":

    main()
