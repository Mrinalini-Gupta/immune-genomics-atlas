#!/usr/bin/env python3

"""Exact allele-key harmonisation of GRCh37 SNPs."""

import csv
import gzip
import json
import math
import os

from collections import Counter
from decimal import Decimal
from pathlib import Path

out = Path(os.environ["IGA_OUTPUT"])
filtered = Path(os.environ["IGA_FILTERED"])
source = Path(os.environ["IGA_SOURCE"])
gwas = Path(os.environ["IGA_GWAS"])

lead = "1:114377568:A:G"
centre = 114377568
start = centre - 500000
end = centre + 500000

threshold = Decimal("5e-8")


def records(path):
    with path.open() as handle:
        header = None

        for line in handle:
            if line.startswith("##") or not line.strip():
                continue

            fields = line.split()

            if header is None:
                header = fields
                header[0] = header[0].lstrip("#")
                continue

            assert len(fields) == len(header)
            yield dict(zip(header, fields))


reference = {}

for row in records(
    filtered / "filtered_frequency.acount"
):
    key = row["ID"]

    assert key not in reference

    chrom, pos, ref, alt = key.split(":")

    assert chrom == "1"
    assert ref == row["REF"]
    assert alt == row["ALT"]

    n = int(row["OBS_CT"])
    ac = int(row["ALT_CTS"])

    assert n == 1006
    assert 0 < ac < n

    af = ac / n

    assert min(af, 1-af) >= 0.01

    reference[key] = (ac, n)

assert len(reference) == 661226

print("PASS: Filtered reference allele counts loaded.")

# Identify GWAS keys absent from the filtered panel.

unmatched = set()
gwas_keys = set()

with gzip.open(gwas, "rt") as handle:

    reader = csv.DictReader(handle, delimiter="\t")

    for row in reader:

        chrom = row["#chromosome"]

        if chrom != "1":
            break

        key = row["variant_key"]

        assert key not in gwas_keys

        gwas_keys.add(key)

        if key not in reference:
            unmatched.add(key)

assert len(gwas_keys) == 905251

# Distinguish variants excluded by reference MAF
# from variants absent from the original SNP panel.

present_before_filtering = set()

for row in records(source / "chr1_eur.pvar"):

    key = row["ID"]

    if key in unmatched:
        present_before_filtering.add(key)

print("PASS: Unmatched variants classified.")

fields = [
    "variant_key",
    "chromosome",
    "position",
    "rsid",
    "reference_allele",
    "alternate_allele",
    "effect_allele",
    "other_allele",
    "beta",
    "standard_error",
    "p_value",
    "negative_log10_p",
    "z_score",
    "palindromic",
    "reference_alt_count",
    "reference_allele_count",
    "reference_alt_frequency",
    "reference_maf",
    "status"
]

counts = Counter()
significant = Counter()
region_counts = Counter()
primary = []

lead_row = None

with gzip.open(gwas, "rt") as handle, \
     (out / "chr1_harmonisation.tsv").open(
         "w", newline=""
     ) as target, \
     (out / "ptpn22_region_all.tsv").open(
         "w", newline=""
     ) as region, \
     (out / "ptpn22_region_matched.tsv").open(
         "w", newline=""
     ) as matched:

    reader = csv.DictReader(
        handle, delimiter="\t"
    )

    writer = csv.DictWriter(
        target, fieldnames=fields,
        delimiter="\t", lineterminator="\n"
    )

    region_writer = csv.DictWriter(
        region, fieldnames=fields,
        delimiter="\t", lineterminator="\n"
    )

    matched_writer = csv.DictWriter(
        matched, fieldnames=fields,
        delimiter="\t", lineterminator="\n"
    )

    for w in [writer, region_writer, matched_writer]:
        w.writeheader()

    for row in reader:

        if row["#chromosome"] != "1":
            break

        key = row["variant_key"]
        position = int(row["position_grch37"])

        ra = row["reference_allele"]
        aa = row["alternate_allele"]

        assert key == f"1:{position}:{ra}:{aa}"

        # Our validated GWAS subset is ALT-effect coded.
        assert row["effect_allele"] == aa
        assert row["other_allele"] == ra

        palindrome = {ra, aa} in (
            {"A", "T"}, {"C", "G"}
        )

        beta = float(row["beta"])
        se = float(row["standard_error"])
        p = Decimal(row["p_value"])

        assert math.isfinite(beta)
        assert math.isfinite(se) and se > 0
        assert 0 < p <= 1

        result = {
            "variant_key": key,
            "chromosome": 1,
            "position": position,
            "rsid": row["rsid"],
            "reference_allele": ra,
            "alternate_allele": aa,
            "effect_allele": row["effect_allele"],
            "other_allele": row["other_allele"],
            "beta": row["beta"],
            "standard_error": row["standard_error"],
            "p_value": row["p_value"],
            "negative_log10_p": row["negative_log10_p"],
            "z_score": beta / se,
            "palindromic": int(palindrome),
            "reference_alt_count": ".",
            "reference_allele_count": ".",
            "reference_alt_frequency": ".",
            "reference_maf": "."
        }

        if key in reference:

            ac, n = reference[key]
            af = ac / n

            result.update({
                "reference_alt_count": ac,
                "reference_allele_count": n,
                "reference_alt_frequency": af,
                "reference_maf": min(af, 1-af)
            })

            status = (
                "matched_palindromic"
                if palindrome else
                "matched_nonpalindromic"
            )

        elif key in present_before_filtering:

            status = "excluded_by_reference_maf"

        else:

            status = "exact_key_absent_from_reference"

        result["status"] = status

        counts[status] += 1

        if p < threshold:
            significant[status] += 1

        writer.writerow(result)

        if start <= position <= end:

            region_writer.writerow(result)
            region_counts[status] += 1

            # Conservative primary analysis:
            # exact, non-palindromic, frequency-eligible SNPs.

            if status == "matched_nonpalindromic":

                matched_writer.writerow(result)
                primary.append(key)

                if key == lead:
                    lead_row = result

assert sum(counts.values()) == 905251
assert sum(significant.values()) == 884

assert lead_row is not None
assert len(primary) == len(set(primary))
assert 2 <= len(primary) <= 6000

(out / "regional_variant_ids.txt").write_text(
    "".join(key + "\n" for key in primary)
)

matched_total = (
    counts["matched_palindromic"]
    + counts["matched_nonpalindromic"]
)

report = {
    "status": "chromosome_1_harmonisation_completed",
    "genome_build": "GRCh37",
    "chromosome": 1,
    "gwas_snps": sum(counts.values()),
    "reference_filtered_snps": len(reference),
    "exact_matched_snps": matched_total,
    "match_percentage": (
        100 * matched_total / sum(counts.values())
    ),
    "disposition_counts": dict(counts),
    "significant_gwas_snps": sum(significant.values()),
    "significant_disposition_counts": dict(significant),
    "region_start": start,
    "region_end": end,
    "regional_disposition_counts": dict(region_counts),
    "regional_primary_snps": len(primary),
    "lead_variant": lead_row,
    "reference_sample_count": 503,
    "effect_allele_orientation": "ALT",
    "palindromic_primary_analysis": "excluded",
    "reference_maf_threshold": 0.01,
    "gwas_effect_allele_frequency": "unavailable",
    "gwas_per_variant_sample_size": "unavailable",
    "scientific_scope": "local_technical_pilot"
}

(out / "harmonisation_report.json").write_text(
    json.dumps(report, indent=2) + "\n"
)

print(json.dumps(report, indent=2))

print("PASS: Chromosome 1 harmonisation completed.")
