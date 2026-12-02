#!/usr/bin/env python3

"""Memory-efficient technical audit of GWAS summary statistics."""

import argparse
import csv
import gzip
import hashlib
import json
import math
import re
import sys
import tempfile

from collections import Counter
from datetime import datetime, timezone
from decimal import Decimal
from pathlib import Path

COLUMNS = [
    "variant_id",
    "chromosome",
    "base_pair_location",
    "effect_allele",
    "other_allele",
    "beta",
    "standard_error",
    "p_value",
    "variant_id_hg19",
    "base_pair_location_grch38",
]

MISSING = {"", ".", "NA", "NAN", "NULL", "NONE"}

CHROMOSOMES = {
    str(i) for i in range(1, 23)
} | {"X", "Y", "MT"}

DNA = re.compile(r"^[ACGT]+$")

RSID = re.compile(r"^rs[0-9]+$")


def missing(value):
    return value.strip().upper() in MISSING


def positive_integer(value):

    try:
        return int(value) > 0
    except ValueError:
        return False


def finite_number(value):

    try:
        result = float(value)
        return result if math.isfinite(result) else None
    except ValueError:
        return None


def sha256(path):

    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def audit(path):

    totals = Counter()
    flags = Counter()
    chromosome_counts = Counter()
    variant_types = Counter()
    missing_counts = Counter()

    with gzip.open(
        path,
        "rt",
        encoding="utf-8",
        newline=""
    ) as handle:

        reader = csv.reader(handle, delimiter="\t")

        header = next(reader)

        if header != COLUMNS:
            raise ValueError(
                f"Unexpected dataset header: {header}"
            )

        for row in reader:

            totals["total_rows"] += 1

            if totals["total_rows"] % 1000000 == 0:
                print(
                    f"Scanned {totals['total_rows']:,} rows",
                    file=sys.stderr,
                    flush=True
                )

            if len(row) != len(COLUMNS):

                flags["incorrect_column_count"] += 1

                totals["core_fields_invalid"] += 1

                continue

            (
                rsid,
                chrom,
                position,
                ea,
                oa,
                beta,
                se,
                p,
                hg19_id,
                grch38_position
            ) = row

            for name, value in zip(COLUMNS, row):

                if missing(value):
                    missing_counts[name] += 1

            core_valid = True

            chromosome_counts[chrom or "MISSING"] += 1

            if missing(rsid):
                flags["missing_variant_id"] += 1

            elif not RSID.fullmatch(rsid):
                flags["non_rsid_identifier"] += 1

            if chrom not in CHROMOSOMES:

                flags["nonstandard_chromosome"] += 1

                core_valid = False

            if not positive_integer(position):

                flags["invalid_grch37_position"] += 1

                core_valid = False

            if missing(grch38_position):

                flags["missing_grch38_position"] += 1

            elif not positive_integer(grch38_position):

                flags["invalid_grch38_position"] += 1

            ea_valid = bool(DNA.fullmatch(ea))

            oa_valid = bool(DNA.fullmatch(oa))

            if not ea_valid or not oa_valid:

                flags["non_acgt_or_missing_alleles"] += 1

                variant_types["unclassified"] += 1

                core_valid = False

            elif ea == oa:

                flags["identical_alleles"] += 1

                variant_types["identical_alleles"] += 1

                core_valid = False

            elif len(ea) == len(oa) == 1:

                variant_types["SNP"] += 1

                if {ea, oa} in ({"A", "T"}, {"C", "G"}):
                    flags["palindromic_SNP"] += 1

            elif len(ea) != len(oa):

                variant_types["length_changing_variant"] += 1

            else:

                variant_types["multi_base_substitution"] += 1

            beta_value = finite_number(beta)
            se_value = finite_number(se)
            p_value = finite_number(p)

            if beta_value is None:

                flags["invalid_beta"] += 1

                core_valid = False

            if se_value is None or se_value <= 0:

                flags["invalid_standard_error"] += 1

                core_valid = False

            if p_value is None or not 0 <= p_value <= 1:

                flags["invalid_p_value"] += 1

                core_valid = False

            elif p_value == 0:

                exact_p = Decimal(p)

                if exact_p < 0:

                    flags["invalid_p_value"] += 1

                    core_valid = False

                elif exact_p == 0:

                    flags["reported_zero_p_value"] += 1

                else:

                    flags["positive_p_float_underflow"] += 1

            if missing(hg19_id):

                flags["missing_hg19_identifier"] += 1

            else:

                expected_id = (
                    f"{chrom}_{position}_{oa}_{ea}"
                )

                if hg19_id != expected_id:

                    flags["hg19_identifier_mismatch"] += 1

            if core_valid:

                totals["core_fields_valid"] += 1

            else:

                totals["core_fields_invalid"] += 1

    assert totals["total_rows"] > 0

    assert (
        totals["core_fields_valid"]
        + totals["core_fields_invalid"]
        == totals["total_rows"]
    )

    assert (
        sum(chromosome_counts.values())
        + flags["incorrect_column_count"]
        == totals["total_rows"]
    )

    assert (
        sum(variant_types.values())
        + flags["incorrect_column_count"]
        == totals["total_rows"]
    )

    return {
        "columns": COLUMNS,
        "total_rows": totals["total_rows"],
        "core_fields_valid": totals["core_fields_valid"],
        "core_fields_invalid": totals["core_fields_invalid"],
        "core_fields_valid_percentage": (
            100 * totals["core_fields_valid"]
            / totals["total_rows"]
        ),
        "chromosome_counts": dict(chromosome_counts),
        "variant_types": dict(variant_types),
        "missing_values_by_column": {
            name: missing_counts[name]
            for name in COLUMNS
        },
        "qc_flags": dict(flags),
        "interpretation": {
            "core_validity": (
                "Standard chromosome label, positive GRCh37 "
                "position, distinct ACGT alleles, finite beta, "
                "positive finite SE, and p-value in [0,1]."
            ),
            "flags_may_overlap": True,
            "palindromic_variants": (
                "Flagged for future harmonisation, "
                "not automatically excluded."
            ),
            "duplicate_detection": "pending",
            "reference_allele_verification": "pending",
            "reference_coordinate_bounds": "pending",
            "effect_p_value_consistency": "pending",
            "raw_data_modified": False,
        }
    }


def self_test():

    rows = [
        [
            "rs1", "1", "100", "G", "A",
            "0.2", "0.1", "0.0455",
            "1_100_A_G", "110"
        ],
        [
            "rs2", "2", "200", "T", "A",
            "-0.2", "0.1", "0.0455",
            "2_200_A_T", "210"
        ],
        [
            "rs3", "3", "300", "AT", "A",
            "0.1", "0.2", "0.617",
            "3_300_A_AT", "310"
        ],
        [
            "rs4", "4", "400", "G", "A",
            "0.5", "0", "0.01",
            "4_400_A_G", "410"
        ],
        [
            "rs5", "5", "500", "G", "A",
            "0.5", "0.1", "1.2",
            "5_500_A_G", "510"
        ],
        [
            "rs6", "6", "600", "C", "G",
            "0.5", "0.1", "0.001",
            "WRONG_ID", "NA"
        ],
        [
            "rs7", "7", "700", "C", "A",
            "5", "0.1", "0",
            "7_700_A_C", "710"
        ],
        [
            "rs8", "8", "800", "C", "A",
            "5", "0.1", "1e-500",
            "8_800_A_C", "810"
        ],
        ["malformed"],
    ]

    with tempfile.TemporaryDirectory() as directory:

        path = Path(directory) / "synthetic_gwas.tsv.gz"

        with gzip.open(
            path,
            "wt",
            newline=""
        ) as handle:

            writer = csv.writer(
                handle,
                delimiter="\t"
            )

            writer.writerow(COLUMNS)
            writer.writerows(rows)

        result = audit(path)

        assert result["total_rows"] == 9
        assert result["core_fields_valid"] == 6
        assert result["core_fields_invalid"] == 3

        flags = result["qc_flags"]

        assert flags["invalid_standard_error"] == 1
        assert flags["invalid_p_value"] == 1
        assert flags["palindromic_SNP"] == 2
        assert flags["hg19_identifier_mismatch"] == 1
        assert flags["missing_grch38_position"] == 1
        assert flags["reported_zero_p_value"] == 1
        assert flags["positive_p_float_underflow"] == 1
        assert flags["incorrect_column_count"] == 1

        assert result["variant_types"]["SNP"] == 7

        assert (
            result["variant_types"]["length_changing_variant"]
            == 1
        )

    print("PASS: All synthetic GWAS QC tests.")


def main():

    parser = argparse.ArgumentParser()

    parser.add_argument("--input", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--expected-sha256")
    parser.add_argument("--self-test", action="store_true")

    args = parser.parse_args()

    if args.self_test:
        self_test()
        return

    if not all([
        args.input,
        args.output,
        args.expected_sha256
    ]):
        parser.error(
            "Input, output and expected SHA-256 are required."
        )

    actual_sha = sha256(args.input)

    if actual_sha != args.expected_sha256:
        raise ValueError("Input SHA-256 mismatch.")

    print("PASS: Input SHA-256 verified.", flush=True)

    print("Starting complete GWAS row inspection.", flush=True)

    result = audit(args.input)

    result["input_filename"] = args.input.name
    result["input_sha256"] = actual_sha

    result["audit_at_utc"] = (
        datetime.now(timezone.utc).isoformat()
    )

    result["python_version"] = sys.version

    args.output.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    args.output.write_text(
        json.dumps(result, indent=2) + "\n"
    )

    print(json.dumps(result, indent=2))

    print("\nPASS: Complete streaming row audit.")

    print("QC report:", args.output)


if __name__ == "__main__":
    main()
