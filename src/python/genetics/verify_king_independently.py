#!/usr/bin/env python3

"""Independent verification of KING-robust from original GT calls."""

import csv
import json
import math
import os
import statistics

from collections import defaultdict
from pathlib import Path

out = Path(os.environ["IGA_OUTPUT"])

filtered = Path(os.environ["IGA_FILTERED"])

raw = Path(os.environ["IGA_RAW"])

markers = (
    filtered / "relatedness_pruning.prune.in"
).read_text().splitlines()

marker_set = set(markers)

samples = (
    out / "original_samples.txt"
).read_text().splitlines()

plink_samples = (
    out / "plink_samples.txt"
).read_text().splitlines()

expected_samples = set(
    (raw / "EUR.samples.txt").read_text().splitlines()
)

assert len(samples) == len(set(samples)) == 503

assert set(samples) == expected_samples

assert len(plink_samples) == len(set(plink_samples)) == 503

assert set(plink_samples) == expected_samples

assert len(markers) == len(marker_set) == 17537

gt_map = {
    "0|0": 0,
    "0|1": 1,
    "1|0": 1,
    "1|1": 2,
    "0/0": 0,
    "0/1": 1,
    "1/0": 1,
    "1/1": 2
}


def load_genotypes(path, sample_order):

    columns = {
        sample: i
        for i, sample in enumerate(sample_order)
    }

    permutation = [columns[s] for s in samples]

    result = {}

    with path.open() as handle:

        for line in handle:

            fields = line.rstrip("\n").split("\t")

            chrom, position, ref, alt = fields[:4]

            key = ":".join([
                chrom.removeprefix("chr"),
                position,
                ref,
                alt
            ])

            if key not in marker_set:
                continue

            assert key not in result

            calls = fields[4:]

            assert len(calls) == len(sample_order)

            assert all(
                call in gt_map
                for call in calls
            ), key

            encoded = bytes(
                gt_map[call]
                for call in calls
            )

            result[key] = bytes(
                encoded[i]
                for i in permutation
            )

    assert set(result) == marker_set, (
        path.name,
        len(result),
        len(marker_set - set(result))
    )

    return result


original = load_genotypes(
    out / "original_genotypes.tsv",
    samples
)

plink = load_genotypes(
    out / "plink_genotypes.tsv",
    plink_samples
)

print("PASS: Exact marker and sample identities aligned.")

mismatch_count = 0

mismatch_markers = 0

for key in markers:

    differences = sum(
        a != b
        for a, b in zip(
            original[key],
            plink[key]
        )
    )

    mismatch_count += differences

    mismatch_markers += differences > 0

print("Genotype calls compared:", len(markers) * len(samples))

print("Genotype dosage mismatches:", mismatch_count)

print("Markers with mismatches:", mismatch_markers)

# Encode each genotype category as a bitset.
# One bit per byte is sufficient for bitwise population counts.

tables = [
    bytes(int(i == category) for i in range(256))
    for category in [0, 1, 2]
]


def genotype_bitsets(dataset):

    ordered = [dataset[key] for key in markers]

    result = {}

    for index, sample in enumerate(samples):

        genotypes = bytes(
            row[index]
            for row in ordered
        )

        zero, het, two = [
            int.from_bytes(
                genotypes.translate(table),
                "little"
            )
            for table in tables
        ]

        assert (
            zero.bit_count()
            + het.bit_count()
            + two.bit_count()
        ) == len(markers)

        result[sample] = (
            zero,
            het,
            two,
            het.bit_count()
        )

    return result


def king(a, b):

    z1, h1, t1, nhet1 = a

    z2, h2, t2, nhet2 = b

    ibs0 = (
        (z1 & t2) | (t1 & z2)
    ).bit_count()

    ibs1 = (h1 ^ h2).bit_count()

    denominator = 4 * min(nhet1, nhet2)

    assert denominator > 0

    return 0.5 - (
        4 * ibs0 + ibs1
    ) / denominator


# Small deterministic tests:
# identical genotypes must produce kinship 0.5.

fixture = (0b001, 0b010, 0b100, 1)

assert king(fixture, fixture) == 0.5

assert king(
    (0b001, 0b010, 0b100, 1),
    (0b100, 0b010, 0b001, 1)
) == -1.5

print("PASS: Independent estimator unit tests.")

original_bits = genotype_bitsets(original)

plink_bits = (
    original_bits
    if mismatch_count == 0
    else genotype_bitsets(plink)
)

del original, plink

print("PASS: Genotype bitsets constructed.")

with (
    raw / "integrated_call_samples_v3.20130502.ALL.panel"
).open() as handle:

    populations = {
        row["sample"]: row["pop"]
        for row in csv.DictReader(handle, delimiter="\t")
        if row["super_pop"] == "EUR"
    }

assert set(populations) == expected_samples

original_values = []

plink_values = []

independent_plink_values = []

pair_ids = set()

strata = defaultdict(list)

tolerance = 1e-6

max_difference_raw = 0.0

max_difference_plink = 0.0

disagreements_raw = 0

disagreements_plink = 0

with (
    filtered / "relatedness.kin0"
).open() as handle, (
    out / "kinship_comparison.tsv"
).open("w", newline="") as target:

    reader = csv.DictReader(handle, delimiter="\t")

    reader.fieldnames = [
        name.lstrip("#")
        for name in reader.fieldnames
    ]

    writer = csv.writer(
        target,
        delimiter="\t",
        lineterminator="\n"
    )

    writer.writerow([
        "sample_1",
        "sample_2",
        "population_1",
        "population_2",
        "reported_plink_kinship",
        "independent_original_kinship",
        "independent_reexported_kinship",
        "absolute_difference_original",
        "absolute_difference_reexported"
    ])

    for row in reader:

        a = row["IID1"]

        b = row["IID2"]

        assert a != b

        pair = tuple(sorted([a, b]))

        assert pair not in pair_ids

        pair_ids.add(pair)

        assert int(row["NSNP"]) == len(markers)

        reported = float(row["KINSHIP"])

        assert math.isfinite(reported)

        independent_raw = king(
            original_bits[a],
            original_bits[b]
        )

        independent_reexported = king(
            plink_bits[a],
            plink_bits[b]
        )

        diff_raw = abs(
            reported - independent_raw
        )

        diff_plink = abs(
            reported - independent_reexported
        )

        max_difference_raw = max(
            max_difference_raw,
            diff_raw
        )

        max_difference_plink = max(
            max_difference_plink,
            diff_plink
        )

        disagreements_raw += diff_raw > tolerance

        disagreements_plink += diff_plink > tolerance

        original_values.append(independent_raw)

        plink_values.append(reported)

        independent_plink_values.append(
            independent_reexported
        )

        group = "-".join(sorted([
            populations[a],
            populations[b]
        ]))

        strata[group].append(
            (reported, independent_raw)
        )

        writer.writerow([
            a,
            b,
            populations[a],
            populations[b],
            reported,
            independent_raw,
            independent_reexported,
            diff_raw,
            diff_plink
        ])

        if len(pair_ids) % 25000 == 0:

            print(
                f"Compared {len(pair_ids):,} pairs",
                flush=True
            )

assert len(pair_ids) == 126253


def describe(values):

    return {
        "count": len(values),
        "minimum": min(values),
        "median": statistics.median(values),
        "mean": statistics.fmean(values),
        "maximum": max(values),
        "pairs_above_0.0884": sum(
            value > 0.0884
            for value in values
        )
    }


report = {
    "status": "diagnostic_completed",
    "chromosome": 1,
    "samples": len(samples),
    "markers": len(markers),
    "pairs_compared": len(pair_ids),
    "genotype_calls_compared": len(samples) * len(markers),
    "genotype_dosage_mismatches": mismatch_count,
    "markers_with_genotype_mismatches": mismatch_markers,
    "comparison_tolerance": tolerance,
    "reported_plink": describe(plink_values),
    "independent_original_vcf": describe(original_values),
    "independent_reexported_pgen": describe(
        independent_plink_values
    ),
    "original_comparison": {
        "pairs_outside_tolerance": disagreements_raw,
        "maximum_absolute_difference": max_difference_raw
    },
    "reexported_comparison": {
        "pairs_outside_tolerance": disagreements_plink,
        "maximum_absolute_difference": max_difference_plink
    },
    "samples_removed": 0,
    "genome_wide_relatedness": "pending",
    "ld_analysis": "on_hold"
}

if mismatch_count:

    report["interpretation"] = (
        "Original and re-exported genotype calls differ. "
        "Investigate genotype conversion."
    )

elif disagreements_plink:

    report["interpretation"] = (
        "Genotype dosages agree, but reported KING estimates "
        "differ from the independent estimator. "
        "Investigate software computation and estimator options."
    )

else:

    report["interpretation"] = (
        "Independent calculation reproduces PLINK estimates. "
        "Investigate marker selection, population structure "
        "and chromosome-specific estimation."
    )

with (
    out / "population_pair_summary.tsv"
).open("w", newline="") as handle:

    writer = csv.writer(
        handle,
        delimiter="\t",
        lineterminator="\n"
    )

    writer.writerow([
        "population_pair",
        "n_pairs",
        "reported_median",
        "independent_median",
        "reported_flagged",
        "independent_flagged"
    ])

    for group, values in sorted(strata.items()):

        x, y = zip(*values)

        writer.writerow([
            group,
            len(values),
            statistics.median(x),
            statistics.median(y),
            sum(v > 0.0884 for v in x),
            sum(v > 0.0884 for v in y)
        ])

(out / "independent_king_report.json").write_text(
    json.dumps(report, indent=2) + "\n"
)

print(json.dumps(report, indent=2))

print("PASS: Independent kinship diagnostic completed.")
