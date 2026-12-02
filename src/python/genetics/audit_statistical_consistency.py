#!/usr/bin/env python3

"""Audit GWAS Wald consistency and repeated allele identities."""

import argparse
import csv
import gzip
import hashlib
import itertools
import json
import math
import sys

from collections import Counter, defaultdict
from decimal import Decimal, localcontext
from pathlib import Path

from audit_gwas import COLUMNS

LOG10 = math.log(10)
TOLERANCE = 0.01


def wald_log10p(z):

    """Stable negative log10 of a two-sided normal-tail p-value."""

    z = abs(z)

    if z <= 35:
        return -math.log10(
            math.erfc(z / math.sqrt(2))
        )

    # Normal-tail asymptotic expansion.
    # Avoids floating-point underflow at large z.
    q = 1 / (z * z)

    correction = (
        1 - q + 3*q**2 - 15*q**3
        + 105*q**4 - 945*q**5
    )

    logp = (
        math.log(2)
        - 0.5 * z * z
        - math.log(z)
        - 0.5 * math.log(2 * math.pi)
        + math.log(correction)
    )

    return -logp / LOG10


def decimal_log10p(p):

    if p <= 0:
        return math.inf

    with localcontext() as context:
        context.prec = 40
        return float(-p.log10())


def rounding_half_unit(value):

    d = Decimal(value)

    return Decimal(5).scaleb(
        d.as_tuple().exponent - 1
    )


def rounding_interval(value):

    d = Decimal(value)
    half = rounding_half_unit(value)

    return d - half, d + half


def assess(beta_text, se_text, p_text):

    beta = float(beta_text)
    se = float(se_text)
    p = float(p_text)

    if (
        not math.isfinite(beta)
        or not math.isfinite(se)
        or se <= 0
        or not math.isfinite(p)
        or not 0 <= p <= 1
    ):
        return "invalid_statistics", None, None, None

    if p == 0:

        exact_p = Decimal(p_text)

        if exact_p < 0:
            return "invalid_statistics", None, None, None

        if exact_p == 0:
            return "reported_zero_p", None, None, None

        observed = decimal_log10p(exact_p)

    else:

        observed = -math.log10(p)

    z = abs(beta / se)

    if not math.isfinite(z) or z > 1e150:

        return "invalid_statistics", None, None, None

    calculated = wald_log10p(z)

    difference = abs(calculated - observed)

    if difference <= TOLERANCE:

        return (
            "point_estimate_agreement",
            difference, observed, calculated
        )

    # Account for the displayed precision of beta,
    # standard error and p-value.

    beta_low, beta_high = rounding_interval(beta_text)

    se_low, se_high = rounding_interval(se_text)

    min_beta = (
        Decimal(0)
        if beta_low <= 0 <= beta_high
        else min(abs(beta_low), abs(beta_high))
    )

    max_beta = max(abs(beta_low), abs(beta_high))

    z_low = float(min_beta / se_high)

    lower = wald_log10p(z_low)

    if se_low <= 0:

        upper = math.inf

    else:

        upper = wald_log10p(
            float(max_beta / se_low)
        )

    p_low, p_high = rounding_interval(p_text)

    p_low = max(Decimal(0), p_low)
    p_high = min(Decimal(1), p_high)

    observed_low = decimal_log10p(p_high)
    observed_high = decimal_log10p(p_low)

    overlap = (
        lower <= observed_high + TOLERANCE
        and upper >= observed_low - TOLERANCE
    )

    category = (
        "rounding_compatible"
        if overlap
        else "requires_methodological_review"
    )

    return category, difference, observed, calculated


def duplicate_keys(path):

    repeated = set()

    with path.open() as handle:

        for key, group in itertools.groupby(
            handle,
            key=lambda line: line.split("\t", 1)[0]
        ):

            if sum(1 for _ in group) > 1:
                repeated.add(key)

    return repeated


def classify_pair(rows):

    if len(rows) != 2:
        return "more_than_two_records"

    a, b = rows

    if not (
        a["effect_allele"] == b["other_allele"]
        and a["other_allele"] == b["effect_allele"]
    ):
        return "not_reversed_alleles"

    opposite_beta = (
        Decimal(a["beta"]) == -Decimal(b["beta"])
    )

    same_se = (
        Decimal(a["standard_error"])
        == Decimal(b["standard_error"])
    )

    same_p = (
        Decimal(a["p_value"])
        == Decimal(b["p_value"])
    )

    if opposite_beta and same_se and same_p:

        return "exact_statistical_agreement_after_flip"

    return "reversed_alleles_statistical_disagreement"


def self_test():

    assert wald_log10p(0) == 0

    assert abs(
        wald_log10p(2) + math.log10(
            0.0455002638963584
        )
    ) < 1e-10

    assert 349 < wald_log10p(40) < 350

    assert decimal_log10p(
        Decimal("1e-500")
    ) == 500

    category, *_ = assess(
        "0.2000", "0.1000", "0.0455"
    )

    assert category == "point_estimate_agreement"

    category, *_ = assess(
        "0.2", "0.1", "0.1"
    )

    assert category == "rounding_compatible"

    category, *_ = assess(
        "0.2000", "0.1000", "1e-50"
    )

    assert category == "requires_methodological_review"

    category, *_ = assess(
        "1.0", "0.1", "0"
    )

    assert category == "reported_zero_p"

    category, _, observed, _ = assess(
        "5.0", "0.1", "1e-500"
    )

    assert observed == 500

    a = {
        "effect_allele": "G",
        "other_allele": "A",
        "beta": "0.2",
        "standard_error": "0.1",
        "p_value": "0.0455"
    }

    b = {
        "effect_allele": "A",
        "other_allele": "G",
        "beta": "-0.2",
        "standard_error": "0.1",
        "p_value": "0.0455"
    }

    assert classify_pair([a, b]) == (
        "exact_statistical_agreement_after_flip"
    )

    b["beta"] = "-0.3"

    assert classify_pair([a, b]) == (
        "reversed_alleles_statistical_disagreement"
    )

    print("PASS: Statistical and duplicate self-tests.")


def main():

    parser = argparse.ArgumentParser()

    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--previous", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)

    args = parser.parse_args()

    self_test()

    previous = json.loads(
        (args.previous / "extended_qc_report.json").read_text()
    )

    with args.input.open("rb") as handle:

        source_sha = hashlib.file_digest(
            handle, "sha256"
        ).hexdigest()

    assert source_sha == previous["input_sha256"]

    print("PASS: Scientific input checksum.")

    repeated = duplicate_keys(
        args.previous / "variant_keys.sorted.tsv"
    )

    assert len(repeated) == 353

    print("Repeated variant groups:", len(repeated))

    counts = Counter()

    pairs = defaultdict(list)

    maximum_difference = 0

    examples = Counter()

    example_path = (
        args.output / "statistical_review_examples.tsv"
    )

    with (
        gzip.open(args.input, "rt", newline="") as source,
        example_path.open("w", newline="") as evidence
    ):

        reader = csv.reader(source, delimiter="\t")

        assert next(reader) == COLUMNS

        writer = csv.writer(
            evidence,
            delimiter="\t"
        )

        writer.writerow(COLUMNS + [
            "qc_category",
            "reported_negative_log10p",
            "wald_negative_log10p",
            "absolute_log10_difference"
        ])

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

            category, delta, observed, calculated = assess(
                beta, se, p
            )

            counts[category] += 1

            if delta is not None:

                maximum_difference = max(
                    maximum_difference, delta
                )

            if float(p) == 0 and Decimal(p) > 0:

                counts["positive_p_float_underflow"] += 1

            if category in {
                "requires_methodological_review",
                "invalid_statistics",
                "reported_zero_p"
            }:

                if examples[category] < 100:

                    writer.writerow(
                        row + [
                            category,
                            observed,
                            calculated,
                            delta
                        ]
                    )

                    examples[category] += 1

            # Collect only the previously identified
            # duplicate groups into memory.

            a1, a2 = sorted((ea, oa))

            try:
                key = f"{chrom}:{int(pos)}:{a1}:{a2}"
            except ValueError:
                continue

            if key in repeated:

                pairs[key].append(
                    dict(zip(COLUMNS, row))
                )

    assert counts["total_rows"] == 13297690

    assert set(pairs) == repeated

    assert sum(
        len(rows) for rows in pairs.values()
    ) == 706

    assert counts["positive_p_float_underflow"] == 1251

    categories = [
        "point_estimate_agreement",
        "rounding_compatible",
        "requires_methodological_review",
        "invalid_statistics",
        "reported_zero_p",
        "malformed_rows",
    ]

    assert sum(
        counts[name] for name in categories
    ) == counts["total_rows"]

    pair_summary = Counter()

    pair_evidence = []

    for key, rows in sorted(pairs.items()):

        category = classify_pair(rows)

        pair_summary[category] += 1

        pair_evidence.append({
            "variant_key": key,
            "classification": category,
            "records": rows
        })

    assert sum(pair_summary.values()) == 353

    (args.output / "duplicate_pair_evidence.json").write_text(
        json.dumps(pair_evidence, indent=2) + "\n"
    )

    report = {
        "input_sha256": source_sha,
        "total_rows": counts["total_rows"],

        "statistical_consistency": {
            name: counts[name]
            for name in categories
        },

        "positive_p_float_underflow":
            counts["positive_p_float_underflow"],

        "maximum_absolute_log10p_difference":
            maximum_difference,

        "log10p_tolerance": TOLERANCE,

        "duplicate_groups": len(pairs),

        "records_in_duplicate_groups": 706,

        "duplicate_pair_classification":
            dict(pair_summary),

        "review_example_counts": dict(examples),

        "limitations": [
            "Wald relationship is a diagnostic assumption.",
            "Rounding intervals assume rounding to displayed precision.",
            "P-value differences are not proof of invalid data.",
            "Original published p-values were preserved.",
            "No variants were removed.",
            "Reference allele verification remains pending."
        ]
    }

    report_path = (
        args.output / "statistical_qc_report.json"
    )

    report_path.write_text(
        json.dumps(report, indent=2) + "\n"
    )

    print("\n===== STATISTICAL QC REPORT =====")

    print(json.dumps(report, indent=2))

    print("\nPASS: Complete statistical consistency audit.")


if __name__ == "__main__":
    main()
