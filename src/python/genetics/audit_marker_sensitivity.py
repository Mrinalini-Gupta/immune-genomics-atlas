#!/usr/bin/env python3

"""Compare KING estimates and genotype heterozygosity across marker sets."""

import csv
import json
import math
import os
import statistics

from collections import defaultdict
from pathlib import Path

out = Path(os.environ["IGA_OUTPUT"])
raw = Path(os.environ["IGA_RAW"])
filtered = Path(os.environ["IGA_FILTERED"])
previous = Path(os.environ["IGA_PREVIOUS"])

with (
    raw / "integrated_call_samples_v3.20130502.ALL.panel"
).open() as handle:

    populations = {
        row["sample"]: row["pop"]
        for row in csv.DictReader(handle, delimiter="\t")
        if row["super_pop"] == "EUR"
    }

assert len(populations) == 503

threshold = 0.0884

expected_pairs = 503 * 502 // 2


def describe(values):

    values = list(values)

    return {
        "n": len(values),
        "minimum": min(values),
        "median": statistics.median(values),
        "mean": statistics.fmean(values),
        "maximum": max(values),
        "standard_deviation": statistics.pstdev(values),
        "pairs_above_0.0884": sum(
            x > threshold for x in values
        )
    }


def load_king(path, expected_markers):

    result = {}

    with path.open() as handle:

        header = handle.readline().split()

        header = [
            {
                "IID1": "ID1",
                "IID2": "ID2"
            }.get(
                name.lstrip("#"),
                name.lstrip("#")
            )
            for name in header
        ]

        assert {
            "ID1", "ID2", "NSNP", "KINSHIP"
        } <= set(header)

        for line in handle:

            if not line.strip():
                continue

            fields = line.split()
            assert len(fields) == len(header)

            row = dict(zip(header, fields))

            a, b = row["ID1"], row["ID2"]

            assert a != b

            assert a in populations and b in populations

            pair = tuple(sorted([a, b]))

            assert pair not in result

            assert int(row["NSNP"]) == expected_markers

            coefficient = float(row["KINSHIP"])

            assert math.isfinite(coefficient)

            result[pair] = coefficient

    assert len(result) == expected_pairs

    return result


panels = {
    "LD_pruned": load_king(
        filtered / "relatedness.kin0",
        17537
    ),
    "random_common": load_king(
        out / "random_common.kin0",
        17537
    ),
    "all_common": load_king(
        out / "all_common.kin0",
        461074
    )
}

assert all(
    set(panel) == set(panels["LD_pruned"])
    for panel in panels.values()
)

summary = {
    name: describe(panel.values())
    for name, panel in panels.items()
}

assert summary["LD_pruned"][
    "pairs_above_0.0884"
] == 41823

with (
    out / "king_marker_comparison.tsv"
).open("w", newline="") as handle:

    writer = csv.writer(
        handle,
        delimiter="\t",
        lineterminator="\n"
    )

    writer.writerow([
        "sample_1",
        "sample_2",
        "population_1",
        "population_2",
        "LD_pruned",
        "random_common",
        "all_common"
    ])

    for a, b in sorted(panels["LD_pruned"]):

        writer.writerow([
            a, b,
            populations[a],
            populations[b],
            panels["LD_pruned"][(a, b)],
            panels["random_common"][(a, b)],
            panels["all_common"][(a, b)]
        ])

print("PASS: All three KING marker panels compared.")

print(json.dumps(summary, indent=2))

# Compare threshold crossings for the same pairs.

flagged = {
    name: {
        pair for pair, value in panel.items()
        if value > threshold
    }
    for name, panel in panels.items()
}

transitions = {
    "flagged_in_all_three": len(
        set.intersection(*flagged.values())
    ),
    "flagged_in_pruned_but_not_all_common": len(
        flagged["LD_pruned"] - flagged["all_common"]
    ),
    "flagged_in_all_common_but_not_pruned": len(
        flagged["all_common"] - flagged["LD_pruned"]
    )
}

# Assess observed genotype frequencies within populations.
# Expected heterozygosity uses sample allele frequencies
# under Hardy-Weinberg proportions. This is descriptive,
# not a formal significance test.

gt_map = {
    "0|0": 0, "0/0": 0,
    "0|1": 1, "1|0": 1,
    "0/1": 1, "1/0": 1,
    "1|1": 2, "1/1": 2
}


def audit_heterozygosity(
    genotype_path,
    sample_path,
    marker_path
):

    samples = sample_path.read_text().splitlines()

    markers = set(
        marker_path.read_text().splitlines()
    )

    assert len(samples) == len(set(samples)) == 503

    assert set(samples) == set(populations)

    assert len(markers) == 17537

    indices = defaultdict(list)

    for i, sample in enumerate(samples):

        indices[populations[sample]].append(i)

    indices["EUR_pooled"] = list(
        range(len(samples))
    )

    totals = {
        name: {
            "observed_heterozygotes": 0,
            "expected_heterozygotes": 0.0,
            "observed_IBS0_pairs": 0,
            "expected_IBS0_pairs": 0.0,
            "polymorphic_markers": 0
        }
        for name in indices
    }

    sample_hets = [0] * len(samples)

    seen = set()

    with genotype_path.open() as handle:

        for line in handle:

            fields = line.rstrip("\n").split("\t")

            key = ":".join(fields[:4])

            if key not in markers:
                continue

            assert key not in seen

            seen.add(key)

            calls = [
                gt_map[gt]
                for gt in fields[4:]
            ]

            assert len(calls) == len(samples)

            for i, call in enumerate(calls):

                sample_hets[i] += call == 1

            for group, indexes in indices.items():

                n = len(indexes)

                g0 = sum(calls[i] == 0 for i in indexes)
                g1 = sum(calls[i] == 1 for i in indexes)
                g2 = n - g0 - g1

                p = (g1 + 2 * g2) / (2 * n)

                q = 1 - p

                expected_het = 2 * p * q

                expected_ibs0 = (
                    n * (n - 1) / 2
                    * 2 * p**2 * q**2
                )

                result = totals[group]

                result["observed_heterozygotes"] += g1

                result["expected_heterozygotes"] += (
                    n * expected_het
                )

                result["observed_IBS0_pairs"] += g0 * g2

                result["expected_IBS0_pairs"] += expected_ibs0

                result["polymorphic_markers"] += 0 < p < 1

    assert seen == markers

    for group, result in totals.items():

        denominator = len(indices[group]) * len(markers)

        observed = (
            result["observed_heterozygotes"]
            / denominator
        )

        expected = (
            result["expected_heterozygotes"]
            / denominator
        )

        result["sample_count"] = len(indices[group])

        result["observed_heterozygosity"] = observed

        result["expected_heterozygosity"] = expected

        result["observed_expected_het_ratio"] = (
            observed / expected
        )

        result["observed_expected_IBS0_ratio"] = (
            result["observed_IBS0_pairs"]
            / result["expected_IBS0_pairs"]
        )

    return totals, {
        sample: sample_hets[i] / len(markers)
        for i, sample in enumerate(samples)
    }


pruned_het, pruned_samples = audit_heterozygosity(
    previous / "original_genotypes.tsv",
    previous / "original_samples.txt",
    filtered / "relatedness_pruning.prune.in"
)

random_het, random_samples = audit_heterozygosity(
    out / "random_genotypes.tsv",
    out / "random_samples.txt",
    out / "random_common_markers.txt"
)

with (
    out / "heterozygosity_comparison.tsv"
).open("w", newline="") as handle:

    writer = csv.writer(
        handle,
        delimiter="\t",
        lineterminator="\n"
    )

    writer.writerow([
        "marker_set",
        "population",
        "samples",
        "observed_heterozygosity",
        "expected_heterozygosity",
        "observed_expected_het_ratio",
        "observed_expected_IBS0_ratio"
    ])

    for label, data in [
        ("LD_pruned", pruned_het),
        ("random_common", random_het)
    ]:

        for pop, result in sorted(data.items()):

            writer.writerow([
                label,
                pop,
                result["sample_count"],
                result["observed_heterozygosity"],
                result["expected_heterozygosity"],
                result["observed_expected_het_ratio"],
                result["observed_expected_IBS0_ratio"]
            ])

with (
    out / "sample_heterozygosity.tsv"
).open("w", newline="") as handle:

    writer = csv.writer(
        handle,
        delimiter="\t",
        lineterminator="\n"
    )

    writer.writerow([
        "sample",
        "population",
        "LD_pruned",
        "random_common"
    ])

    for sample in sorted(populations):

        writer.writerow([
            sample,
            populations[sample],
            pruned_samples[sample],
            random_samples[sample]
        ])

strata = defaultdict(
    lambda: defaultdict(list)
)

for name, panel in panels.items():

    for (a, b), coefficient in panel.items():

        group = "-".join(sorted([
            populations[a],
            populations[b]
        ]))

        strata[group][name].append(coefficient)

with (
    out / "population_marker_sensitivity.tsv"
).open("w", newline="") as handle:

    writer = csv.writer(
        handle,
        delimiter="\t",
        lineterminator="\n"
    )

    writer.writerow([
        "population_pair",
        "marker_set",
        "n_pairs",
        "median_kinship",
        "flagged_pairs"
    ])

    for group, methods in sorted(strata.items()):

        for name, values in methods.items():

            writer.writerow([
                group, name, len(values),
                statistics.median(values),
                sum(v > threshold for v in values)
            ])

report = {
    "status": "marker_sensitivity_diagnostic_completed",
    "chromosome": 1,
    "samples": 503,
    "random_seed": 20261202,
    "marker_counts": {
        "LD_pruned": 17537,
        "random_common": 17537,
        "all_common": 461074
    },
    "kinship_summary": summary,
    "threshold_crossing_comparison": transitions,
    "heterozygosity": {
        "LD_pruned": pruned_het,
        "random_common": random_het
    },
    "samples_removed": 0,
    "genome_wide_relatedness": "pending",
    "ld_analysis": "on_hold",
    "limitations": [
        "All marker panels are chromosome 1 only.",
        "Unpruned markers contain linkage disequilibrium.",
        "Random control is not frequency-bin matched.",
        "Expected genotype proportions use sample frequencies.",
        "Heterozygosity comparisons are descriptive.",
        "No causal explanation established automatically."
    ]
}

(out / "marker_sensitivity_report.json").write_text(
    json.dumps(report, indent=2) + "\n"
)

print("PASS: Heterozygosity and IBS0 comparisons completed.")

print("Threshold crossing comparison:")

print(json.dumps(transitions, indent=2))

print("PASS: Marker sensitivity report generated.")
