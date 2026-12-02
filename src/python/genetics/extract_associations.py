#!/usr/bin/env python3

"""Extract GWAS threshold-crossing SNPs with exact p-values."""

import argparse
import csv
import gzip
import hashlib
import json
import math
import struct

from collections import Counter
from decimal import Decimal
from pathlib import Path

THRESHOLD = Decimal("5e-8")

MHC_CHROMOSOME = 6
MHC_START = 25_000_000
MHC_END = 35_000_000


def in_mhc(chromosome, position):

    return (
        chromosome == MHC_CHROMOSOME
        and MHC_START <= position <= MHC_END
    )


def is_significant(p):

    value = Decimal(p)

    if not value.is_finite() or not 0 < value <= 1:
        raise ValueError(f"Invalid p-value: {p}")

    return value < THRESHOLD


def self_test():

    assert is_significant("1e-977")

    assert is_significant("4.999999e-8")

    assert not is_significant("5e-8")

    assert not is_significant("5.000001e-8")

    assert in_mhc(6, 25000000)

    assert in_mhc(6, 35000000)

    assert not in_mhc(6, 24999999)

    assert not in_mhc(6, 35000001)

    assert not in_mhc(1, 30000000)

    print("PASS: Exact p-value and MHC boundary tests.")


def main():

    parser = argparse.ArgumentParser()

    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--expected-sha256", required=True)

    args = parser.parse_args()

    self_test()

    with args.input.open("rb") as handle:

        source_hash = hashlib.file_digest(
            handle, "sha256"
        ).hexdigest()

    assert source_hash == args.expected_sha256

    out = args.output

    counts = Counter()
    total_by_chromosome = Counter()
    significant_by_chromosome = Counter()

    strongest = {}
    significant = []

    buffer = bytearray()

    with (
        gzip.open(args.input, "rt", newline="") as source,
        (out / "significant_snps.tsv").open(
            "w", newline=""
        ) as all_hits,
        (out / "significant_non_mhc.tsv").open(
            "w", newline=""
        ) as non_mhc_hits,
        (out / "significant_mhc.tsv").open(
            "w", newline=""
        ) as mhc_hits,
        (out / "non_mhc_logp.bin").open("wb") as binary
    ):

        reader = csv.reader(source, delimiter="\t")

        header = next(reader)

        header[0] = header[0].lstrip("#")

        assert len(header) == 15
        assert header[10] == "p_value"
        assert header[11] == "negative_log10_p"

        output_header = header + ["region_class"]

        writers = [
            csv.writer(
                handle,
                delimiter="\t",
                lineterminator="\n"
            )
            for handle in [
                all_hits, non_mhc_hits, mhc_hits
            ]
        ]

        for writer in writers:
            writer.writerow(output_header)

        for row in reader:

            assert len(row) == 15

            chrom = int(row[0])
            pos = int(row[1])

            p = Decimal(row[10])
            logp = float(row[11])

            assert p.is_finite() and 0 < p <= 1
            assert math.isfinite(logp) and logp >= 0

            counts["total_snps"] += 1

            total_by_chromosome[chrom] += 1

            mhc = in_mhc(chrom, pos)

            region = "MHC" if mhc else "non_MHC"

            counts[f"total_{region}"] += 1

            record = row + [region]

            if not mhc:

                buffer.extend(
                    struct.pack("<d", logp)
                )

                if len(buffer) >= 1024 * 1024:

                    binary.write(buffer)
                    buffer.clear()

            if (
                chrom not in strongest
                or (p, row[4]) < strongest[chrom][:2]
            ):

                strongest[chrom] = (
                    p, row[4], record
                )

            if p < THRESHOLD:

                counts["significant_snps"] += 1

                counts[f"significant_{region}"] += 1

                significant_by_chromosome[chrom] += 1

                writers[0].writerow(record)

                if mhc:
                    writers[2].writerow(record)
                else:
                    writers[1].writerow(record)

                significant.append(
                    (p, row[4], record)
                )

            elif p == THRESHOLD:

                counts["exactly_at_threshold"] += 1

            if counts["total_snps"] % 1000000 == 0:

                print(
                    f"Scanned {counts['total_snps']:,} SNPs",
                    flush=True
                )

        binary.write(buffer)

    assert counts["total_snps"] == 11840928

    assert (
        counts["total_MHC"]
        + counts["total_non_MHC"]
        == counts["total_snps"]
    )

    assert (
        counts["significant_MHC"]
        + counts["significant_non_MHC"]
        == counts["significant_snps"]
    )

    assert (
        sum(significant_by_chromosome.values())
        == counts["significant_snps"]
    )

    assert set(strongest) == set(range(1, 23))

    assert (
        out / "non_mhc_logp.bin"
    ).stat().st_size == counts["total_non_MHC"] * 8

    significant.sort(key=lambda x: (x[0], x[1]))

    with (
        out / "top_100_significant_snps.tsv"
    ).open("w", newline="") as handle:

        writer = csv.writer(handle, delimiter="\t")

        writer.writerow(output_header)

        for _, _, record in significant[:100]:

            writer.writerow(record)

    with (
        out / "strongest_snp_per_chromosome.tsv"
    ).open("w", newline="") as handle:

        writer = csv.writer(handle, delimiter="\t")

        writer.writerow(output_header)

        for chrom in range(1, 23):

            writer.writerow(strongest[chrom][2])

    with (
        out / "association_counts_by_chromosome.tsv"
    ).open("w", newline="") as handle:

        writer = csv.writer(handle, delimiter="\t")

        writer.writerow([
            "chromosome",
            "total_snps",
            "significant_snps",
            "significant_percentage"
        ])

        for chrom in range(1, 23):

            n = total_by_chromosome[chrom]
            hits = significant_by_chromosome[chrom]

            writer.writerow([
                chrom, n, hits, 100 * hits / n
            ])

    result = {

        "input_sha256": source_hash,

        "genome_build": "GRCh37",

        "significance_threshold": str(THRESHOLD),

        "comparison_operator": "strictly_less_than",

        "MHC_definition": {
            "chromosome": MHC_CHROMOSOME,
            "start_inclusive": MHC_START,
            "end_inclusive": MHC_END
        },

        "counts": dict(counts),

        "strongest_overall": (
            dict(zip(
                output_header,
                significant[0][2]
            ))
            if significant else None
        ),

        "strongest_non_MHC": next(
            (
                dict(zip(output_header, record))
                for _, _, record in significant
                if record[-1] == "non_MHC"
            ),
            None
        ),

        "limitations": [
            "SNP-only technical diagnostic.",
            "Significant SNPs are not independent loci.",
            "No LD clumping performed.",
            "No causal gene assignments performed.",
            "Original decimal p-values preserved.",
            "Scientific reuse subject to governance review."
        ]
    }

    (out / "association_summary.json").write_text(
        json.dumps(result, indent=2) + "\n"
    )

    print(json.dumps(result, indent=2))

    print("PASS: Association extraction completed.")


if __name__ == "__main__":
    main()
