#!/usr/bin/env python3

"""Prepare memory-efficient GWAS diagnostic visualisations."""

import argparse
import csv
import gzip
import hashlib
import json
import math
import random
import struct

from collections import Counter
from pathlib import Path


def main():

    parser = argparse.ArgumentParser()

    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    parser.add_argument("--sizes", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)

    args = parser.parse_args()

    report = json.loads(args.report.read_text())

    assert report["output_validation"] == "passed"

    with args.input.open("rb") as handle:

        digest = hashlib.file_digest(
            handle, "sha256"
        ).hexdigest()

    assert digest == report["output_sha256"][
        "standardised_snps.tsv.gz"
    ]

    sizes = {}

    for line in args.sizes.read_text().splitlines():

        name, length = line.split()

        if name in {
            f"chr{i}" for i in range(1, 23)
        }:
            sizes[int(name[3:])] = int(length)

    assert len(sizes) == 22

    offsets = {}
    offset = 0

    for chrom in range(1, 23):

        offsets[chrom] = offset
        offset += sizes[chrom]

    rng = random.Random(20261202)

    threshold = -math.log10(5e-8)

    counts = Counter()
    sampled = Counter()

    total = 0
    underflow = 0
    maximum = 0.0

    buffer = bytearray()

    with (
        gzip.open(args.input, "rt", newline="") as source,
        (args.output / "all_logp.bin").open("wb") as binary,
        (args.output / "manhattan_points.tsv").open(
            "w", newline=""
        ) as table
    ):

        reader = csv.reader(source, delimiter="\t")

        header = next(reader)

        assert header[0] == "#chromosome"
        assert header[11] == "negative_log10_p"

        writer = csv.writer(
            table,
            delimiter="\t",
            lineterminator="\n"
        )

        writer.writerow([
            "chromosome",
            "position",
            "genome_position",
            "negative_log10_p",
            "variant_key"
        ])

        for row in reader:

            assert len(row) == 15

            chrom = int(row[0])
            position = int(row[1])
            logp = float(row[11])

            assert chrom in sizes
            assert 1 <= position <= sizes[chrom]
            assert math.isfinite(logp)
            assert logp >= 0

            total += 1

            counts[chrom] += 1

            maximum = max(maximum, logp)

            if float(row[10]) == 0:
                underflow += 1

            # Binary doubles for every SNP.
            # The original decimal p-values remain in
            # the standardised source table.

            buffer.extend(struct.pack("<d", logp))

            if len(buffer) >= 1024 * 1024:

                binary.write(buffer)
                buffer.clear()

            # Retain all points at or above the displayed
            # threshold and a seeded 1% background sample.

            if logp >= threshold or rng.random() < 0.01:

                writer.writerow([
                    chrom,
                    position,
                    offsets[chrom] + position,
                    logp,
                    row[4]
                ])

                sampled[chrom] += 1

            if total % 1000000 == 0:

                print(
                    f"Prepared {total:,} SNPs",
                    flush=True
                )

        binary.write(buffer)

    assert total == report["sorted_unique_SNP_records"]

    assert total == 11840928
    assert underflow == 1182

    assert {
        str(k): v for k, v in counts.items()
    } == report["retained_by_chromosome"]

    assert (
        args.output / "all_logp.bin"
    ).stat().st_size == total * 8

    with (
        args.output / "chromosome_coverage.tsv"
    ).open("w", newline="") as handle:

        writer = csv.writer(
            handle, delimiter="\t"
        )

        writer.writerow([
            "chromosome",
            "length",
            "offset",
            "midpoint",
            "n",
            "plot_points"
        ])

        for chrom in range(1, 23):

            writer.writerow([
                chrom,
                sizes[chrom],
                offsets[chrom],
                offsets[chrom] + sizes[chrom] / 2,
                counts[chrom],
                sampled[chrom]
            ])

    result = {
        "input_sha256": digest,
        "total_snps": total,
        "qq_input_records": total,
        "manhattan_displayed_points": sum(sampled.values()),
        "background_sampling_probability": 0.01,
        "random_seed": 20261202,
        "display_threshold": 5e-8,
        "maximum_negative_log10_p": maximum,
        "positive_p_float_underflow": underflow,
        "genome_build": "GRCh37",
        "scope": "local technical diagnostic"
    }

    (
        args.output / "plot_preparation.json"
    ).write_text(
        json.dumps(result, indent=2) + "\n"
    )

    print(json.dumps(result, indent=2))

    print("PASS: Full GWAS plotting data prepared.")


if __name__ == "__main__":
    main()
