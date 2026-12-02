#!/usr/bin/env python3

"""Disk-backed GWAS duplicate and coordinate audit."""

import argparse
import csv
import gzip
import hashlib
import itertools
import json
import math
import os
import re
import subprocess
import sys

from collections import Counter
from decimal import Decimal, InvalidOperation
from pathlib import Path

from audit_gwas import COLUMNS, MISSING

DNA = re.compile(r"^[ACGT]+$")
RSID = re.compile(r"^rs[0-9]+$")
AUTOSOMES = {str(i) for i in range(1, 23)}


def chromosome_lengths(path):

    result = {}

    with path.open() as handle:

        for line in handle:

            chrom, length = line.split()

            if chrom.startswith("chr"):

                chrom = chrom[3:]

                if chrom in AUTOSOMES:

                    assert chrom not in result

                    result[chrom] = int(length)

    assert set(result) == AUTOSOMES
    assert all(n > 0 for n in result.values())

    return result


def valid_position(value, limit):

    try:

        return 1 <= int(value) <= limit

    except ValueError:

        return False


def external_sort(source, destination, temporary):

    env = dict(os.environ)

    env["LC_ALL"] = "C"

    subprocess.run(
        [
            "sort",
            "-S", "256M",
            "-T", str(temporary),
            "-o", str(destination),
            str(source)
        ],
        env=env,
        check=True
    )


def group_statistics(lines):

    totals = Counter()

    records = (
        line.rstrip("\n").split("\t")
        for line in lines
    )

    for key, group in itertools.groupby(
        records,
        key=lambda row: row[0]
    ):

        n = 0
        distinct = 0

        for value, subgroup in itertools.groupby(
            group,
            key=lambda row: row[1]
        ):

            count = sum(1 for _ in subgroup)

            n += count

            distinct += 1

            if count > 1:

                totals["repeated_pair_groups"] += 1

                totals["repeated_pair_excess_rows"] += count - 1

        totals["unique_keys"] += 1

        totals["records"] += n

        if n > 1:

            totals["repeated_key_groups"] += 1

            totals["records_in_repeated_groups"] += n

            totals["excess_records"] += n - 1

        if distinct > 1:

            totals["keys_with_multiple_values"] += 1

    return {
        key: totals[key]
        for key in [
            "records",
            "unique_keys",
            "repeated_key_groups",
            "records_in_repeated_groups",
            "excess_records",
            "repeated_pair_groups",
            "repeated_pair_excess_rows",
            "keys_with_multiple_values",
        ]
    }


def self_test():

    # Sorted synthetic key-value pairs.
    # A occurs twice with the same value.
    # B occurs three times with two different values.
    # C occurs once.

    lines = [
        "A\tG\n",
        "A\tG\n",
        "B\tC\n",
        "B\tT\n",
        "B\tT\n",
        "C\tA\n",
    ]

    result = group_statistics(lines)

    assert result["records"] == 6
    assert result["unique_keys"] == 3
    assert result["repeated_key_groups"] == 2
    assert result["records_in_repeated_groups"] == 5
    assert result["excess_records"] == 3
    assert result["repeated_pair_groups"] == 2
    assert result["repeated_pair_excess_rows"] == 2
    assert result["keys_with_multiple_values"] == 1

    assert valid_position("1", 100)
    assert valid_position("100", 100)
    assert not valid_position("0", 100)
    assert not valid_position("101", 100)
    assert not valid_position("NA", 100)

    assert Decimal("1e-500") > 0

    print("PASS: Synthetic duplicate and coordinate tests.")


def main():

    parser = argparse.ArgumentParser()

    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--previous", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)

    args = parser.parse_args()

    self_test()

    out = args.output

    previous = json.loads(args.previous.read_text())

    with args.input.open("rb") as handle:

        source_sha = hashlib.file_digest(
            handle, "sha256"
        ).hexdigest()

    assert source_sha == previous["input_sha256"]

    hg19 = chromosome_lengths(out / "hg19.chrom.sizes")

    hg38 = chromosome_lengths(out / "hg38.chrom.sizes")

    print("PASS: Both reference chromosome tables validated.")

    counts = Counter()

    variant_keys = out / "variant_keys.tsv"
    rsid_keys = out / "rsid_keys.tsv"
    position_keys = out / "position_keys.tsv"

    exceptions = out / "exception_examples.tsv"

    example_counts = Counter()

    with (
        gzip.open(args.input, "rt", newline="") as source,
        variant_keys.open("w") as variants,
        rsid_keys.open("w") as rsids,
        position_keys.open("w") as positions,
        exceptions.open("w") as example_file
    ):

        reader = csv.reader(source, delimiter="\t")

        assert next(reader) == COLUMNS

        example_writer = csv.writer(
            example_file,
            delimiter="\t"
        )

        example_writer.writerow(["issue"] + COLUMNS)

        def flag(name, row):

            counts[name] += 1

            if example_counts[name] < 20:

                example_writer.writerow([name] + row)

                example_counts[name] += 1

        for row in reader:

            counts["total_rows"] += 1

            if counts["total_rows"] % 1000000 == 0:

                print(
                    f"Scanned {counts['total_rows']:,} rows",
                    flush=True
                )

            if len(row) != len(COLUMNS):

                counts["malformed_rows"] += 1

                continue

            (
                rsid, chrom, pos, ea, oa,
                beta, se, p, hg19_id, pos38
            ) = row

            try:

                exact_p = Decimal(p)

                if not exact_p.is_finite() or not 0 <= exact_p <= 1:

                    flag("invalid_exact_p_value", row)

                elif exact_p == 0:

                    counts["reported_zero_p_values"] += 1

                elif float(exact_p) == 0:

                    counts["positive_p_float_underflow"] += 1

            except InvalidOperation:

                flag("invalid_exact_p_value", row)

            if chrom not in AUTOSOMES:

                flag("unsupported_chromosome", row)

                continue

            position_valid = valid_position(
                pos,
                hg19[chrom]
            )

            if not position_valid:

                flag("grch37_position_out_of_bounds", row)

            if pos38.strip().upper() in MISSING:

                counts["missing_grch38_position"] += 1

            elif not valid_position(pos38, hg38[chrom]):

                flag("grch38_position_out_of_bounds", row)

            if rsid.strip().upper() in MISSING:

                counts["missing_rsid"] += 1

            if (
                not DNA.fullmatch(ea)
                or not DNA.fullmatch(oa)
                or ea == oa
            ):

                flag("invalid_allele_representation", row)

                continue

            if not position_valid:

                continue

            # Order-independent identity key.
            # This detects duplicate allele pairs even
            # when effect/non-effect allele order differs.

            a1, a2 = sorted((ea, oa))

            position_key = f"{chrom}:{int(pos)}"

            variant_key = f"{position_key}:{a1}:{a2}"

            ordered_alleles = f"{oa}:{ea}"

            variants.write(
                f"{variant_key}\t{ordered_alleles}\n"
            )

            positions.write(
                f"{position_key}\t{variant_key}\n"
            )

            counts["variant_records_indexed"] += 1

            if RSID.fullmatch(rsid):

                rsids.write(
                    f"{rsid}\t{variant_key}\n"
                )

                counts["rsid_records_indexed"] += 1

    assert counts["total_rows"] == previous["total_rows"]

    print("PASS: Total row count independently reproduced.")

    print("\n===== DISK-BASED DUPLICATE DETECTION =====")

    summaries = {}

    for label, path in [
        ("variant_identity", variant_keys),
        ("rsid_identity", rsid_keys),
        ("genomic_position", position_keys)
    ]:

        print(f"Sorting {label}...", flush=True)

        sorted_path = path.with_suffix(".sorted.tsv")

        external_sort(path, sorted_path, out)

        with sorted_path.open() as handle:

            summaries[label] = group_statistics(handle)

        print(
            json.dumps(summaries[label], indent=2),
            flush=True
        )

        # Remove only the temporary unsorted index
        # after successful sorting and summarisation.

        path.unlink()

    assert (
        summaries["variant_identity"]["records"]
        == counts["variant_records_indexed"]
    )

    assert (
        summaries["genomic_position"]["records"]
        == counts["variant_records_indexed"]
    )

    assert (
        summaries["rsid_identity"]["records"]
        == counts["rsid_records_indexed"]
    )

    assert (
        counts["positive_p_float_underflow"]
        == previous["qc_flags"].get(
            "positive_p_float_underflow", 0
        )
    )

    report = {

        "input_sha256": source_sha,

        "coordinate_and_precision_checks": dict(counts),

        "duplicate_analysis": summaries,

        "reference_sources": {

            build: {
                "url": (
                    "https://hgdownload.soe.ucsc.edu/"
                    f"goldenPath/{build}/bigZips/"
                    f"{build}.chrom.sizes"
                ),
                "sha256": hashlib.sha256(
                    (out / f"{build}.chrom.sizes").read_bytes()
                ).hexdigest()
            }

            for build in ["hg19", "hg38"]
        },

        "limitations": [

            "Identity keys are not reference-normalised.",

            "Repeated positions can represent distinct variants.",

            "Repeated allele pairs require conflict inspection.",

            "Chromosome bounds do not verify reference alleles.",

            "GRCh38 chromosome bounds do not prove correct liftOver.",

            "No variants were removed.",

            "Effect-size and p-value consistency remains pending."
        ]
    }

    path = out / "extended_qc_report.json"

    path.write_text(
        json.dumps(report, indent=2) + "\n"
    )

    print("\n===== EXTENDED QC SUMMARY =====")

    print(json.dumps(report, indent=2))

    print("\nPASS: Extended GWAS audit completed.")

    print("Report:", path)


if __name__ == "__main__":

    main()
