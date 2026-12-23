"""Reconstruct source-wide GWAS counts without probability underflow."""

import argparse
import csv
import gzip
import math

from collections import defaultdict
from decimal import Decimal
from pathlib import Path


def neglog10_probability(text):

    # Decimal preserves source probabilities that are
    # too small to be represented by a binary double.

    p = Decimal(text)

    if not p.is_finite() or p <= 0 or p > 1:

        raise ValueError(
            "Invalid source probability"
        )

    exponent = p.adjusted()

    mantissa = p.scaleb(-exponent)

    return (
        -exponent -
        math.log10(float(mantissa))
    )


def main():

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--input",
        required=True,
        type=Path
    )

    parser.add_argument(
        "--output",
        required=True,
        type=Path
    )

    args = parser.parse_args()

    args.output.mkdir(
        parents=True,
        exist_ok=False
    )

    threshold = -math.log10(5e-8)

    normal_limit = -math.log10(
        float.fromhex("0x1.0p-1022")
    )

    subnormal_limit = -math.log10(
        float.fromhex("0x0.0000000000001p-1022")
    )

    scopes = {
        "all_autosomes": {
            "records": 0,
            "significant": 0,
            "maximum_neglog10p": 0.0
        },
        "exclude_MHC_25_35Mb": {
            "records": 0,
            "significant": 0,
            "maximum_neglog10p": 0.0
        },
        "exclude_MHC_25_34Mb": {
            "records": 0,
            "significant": 0,
            "maximum_neglog10p": 0.0
        }
    }

    chromosomes = defaultdict(
        lambda: {
            "records": 0,
            "significant": 0,
            "maximum_neglog10p": 0.0
        }
    )

    total = 0
    invalid = 0
    below_normal = 0
    below_subnormal = 0

    def update(bucket, value):

        bucket["records"] += 1

        bucket["significant"] += int(
            value >= threshold
        )

        bucket["maximum_neglog10p"] = max(
            bucket["maximum_neglog10p"],
            value
        )

    with gzip.open(
        args.input,
        "rt",
        newline=""
    ) as f:

        reader = csv.reader(
            f,
            delimiter="\t"
        )

        header = next(reader)

        required = [
            "chromosome",
            "base_pair_location",
            "p_value"
        ]

        assert all(
            field in header
            for field in required
        )

        ci = header.index("chromosome")
        pi = header.index("base_pair_location")
        vi = header.index("p_value")

        for row in reader:

            total += 1

            try:

                if len(row) != len(header):
                    raise ValueError("Field count")

                chromosome = int(row[ci])
                position = int(row[pi])

                if not (
                    1 <= chromosome <= 22
                    and position > 0
                ):
                    raise ValueError("Coordinate")

                value = neglog10_probability(
                    row[vi]
                )

            except (
                ValueError,
                ArithmeticError,
                IndexError
            ):

                invalid += 1
                continue

            below_normal += int(
                value > normal_limit
            )

            below_subnormal += int(
                value > subnormal_limit
            )

            update(
                scopes["all_autosomes"],
                value
            )

            update(
                chromosomes[chromosome],
                value
            )

            mhc_35 = (
                chromosome == 6
                and
                25000000 <= position <= 35000000
            )

            mhc_34 = (
                chromosome == 6
                and
                25000000 <= position <= 34000000
            )

            if not mhc_35:

                update(
                    scopes["exclude_MHC_25_35Mb"],
                    value
                )

            if not mhc_34:

                update(
                    scopes["exclude_MHC_25_34Mb"],
                    value
                )

            if total % 1000000 == 0:

                print(
                    "Processed source records:",
                    total,
                    flush=True
                )

    def write_table(filename, rows):

        with (
            args.output / filename
        ).open("w", newline="") as f:

            writer = csv.DictWriter(
                f,
                fieldnames=list(rows[0]),
                delimiter="\t",
                lineterminator="\n"
            )

            writer.writeheader()
            writer.writerows(rows)

    summary = []

    for scope, values in scopes.items():

        summary.append({
            "scope": scope,
            **values
        })

    write_table(
        "GWAS_reproduced_scope_summary.tsv",
        summary
    )

    write_table(
        "GWAS_reproduced_chromosome_summary.tsv",
        [
            {
                "chromosome": chromosome,
                **chromosomes[chromosome]
            }
            for chromosome in sorted(chromosomes)
        ]
    )

    write_table(
        "GWAS_reproduced_probability_audit.tsv",
        [{
            "source_records": total,
            "invalid_records": invalid,
            "below_normal_double": below_normal,
            "below_subnormal_double": below_subnormal
        }]
    )

    print("Source records:", total)
    print("Invalid records:", invalid)

    for row in summary:
        print(row)

    print(
        "PASS: Source-wide GWAS calculation completed"
    )


if __name__ == "__main__":
    main()
