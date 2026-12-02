#!/usr/bin/env python3

"""Audit chromosome-level KING estimates without automatic exclusion."""

import csv
import json
import math
import os

from collections import Counter
from pathlib import Path


def classify(kinship):

    if kinship > 0.354:
        return "duplicate_or_monozygotic_twin_range"

    if kinship > 0.177:
        return "first_degree_range"

    if kinship > 0.0884:
        return "second_degree_range"

    if kinship > 0.0442:
        return "third_degree_range"

    return "below_third_degree_threshold"


def self_test():

    assert classify(0.5) == "duplicate_or_monozygotic_twin_range"

    assert classify(0.25) == "first_degree_range"

    assert classify(0.125) == "second_degree_range"

    assert classify(0.0625) == "third_degree_range"

    assert classify(0.01) == "below_third_degree_threshold"

    print("PASS: Kinship classification tests.")


def main():

    self_test()

    out = Path(os.environ["IGA_OUTPUT"])

    dest = Path(os.environ["IGA_DEST"])

    samples = set(
        (dest / "EUR.samples.txt").read_text().splitlines()
    )

    assert len(samples) == 503

    markers = (
        out / "relatedness_pruning.prune.in"
    ).read_text().splitlines()

    assert len(markers) == len(set(markers))

    assert len(markers) > 0

    pairs = set()

    flagged = []

    counts = Counter()

    maximum = -math.inf

    minimum = math.inf

    minimum_markers = len(markers)

    with (out / "relatedness.kin0").open() as handle:

        header = handle.readline().strip().split()

        header = [
            {"IID1": "ID1", "IID2": "ID2"}.get(
                name.lstrip("#").upper(),
                name.lstrip("#").upper()
            )
            for name in header
        ]

        assert len(header) == len(set(header)), (
            f"Duplicate normalised columns: {header}"
        )

        print("Normalised KING header:", header)

        assert {"ID1", "ID2", "NSNP", "KINSHIP"} <= set(header)

        for line in handle:

            if not line.strip():
                continue

            fields = line.split()

            assert len(fields) == len(header)

            row = dict(zip(header, fields))

            a = row["ID1"]

            b = row["ID2"]

            assert a in samples
            assert b in samples
            assert a != b

            pair = tuple(sorted([a, b]))

            assert pair not in pairs

            pairs.add(pair)

            coefficient = float(row["KINSHIP"])

            n = int(row["NSNP"])

            assert math.isfinite(coefficient)

            assert 0 < n <= len(markers)

            minimum_markers = min(minimum_markers, n)

            maximum = max(maximum, coefficient)

            minimum = min(minimum, coefficient)

            category = classify(coefficient)

            counts[category] += 1

            if coefficient > 0.0884:

                flagged.append({
                    "sample_1": pair[0],
                    "sample_2": pair[1],
                    "markers": n,
                    "kinship": coefficient,
                    "screening_category": category
                })

    expected_pairs = len(samples) * (len(samples) - 1) // 2

    assert len(pairs) == expected_pairs

    assert sum(counts.values()) == expected_pairs

    flagged.sort(
        key=lambda row: row["kinship"],
        reverse=True
    )

    with (
        out / "relatedness_review_pairs.tsv"
    ).open("w", newline="") as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "sample_1",
                "sample_2",
                "markers",
                "kinship",
                "screening_category"
            ],
            delimiter="\t"
        )

        writer.writeheader()

        writer.writerows(flagged)

    result = {

        "chromosome": 1,

        "sample_count": len(samples),

        "ld_pruned_markers": len(markers),

        "expected_sample_pairs": expected_pairs,

        "observed_sample_pairs": len(pairs),

        "minimum_markers_per_pair": minimum_markers,

        "minimum_kinship": minimum,

        "maximum_kinship": maximum,

        "kinship_categories": dict(counts),

        "review_threshold": 0.0884,

        "flagged_pairs": len(flagged),

        "flagged_individuals": len({
            sample
            for row in flagged
            for sample in [
                row["sample_1"],
                row["sample_2"]
            ]
        }),

        "samples_removed": 0,

        "genome_wide_relatedness": "pending",

        "status": (
            "potential_relatives_require_review"
            if flagged else
            "no_pairs_above_chromosome_screening_threshold"
        ),

        "limitations": [
            "Kinship estimated from chromosome 1 only.",
            "Relationship ranges are screening categories.",
            "No automatic individual exclusions.",
            "Genome-wide confirmation required."
        ]
    }

    (out / "relatedness_report.json").write_text(
        json.dumps(result, indent=2) + "\n"
    )

    print(json.dumps(result, indent=2))

    print("PASS: All pairwise kinship estimates audited.")


if __name__ == "__main__":
    main()
