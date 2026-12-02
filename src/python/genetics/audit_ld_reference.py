#!/usr/bin/env python3

"""Streaming audit of an ancestry-selected SNP reference panel."""

import csv
import hashlib
import json
import os

from collections import Counter
from pathlib import Path

from audit_reference_alleles import IndexedFasta


def read_table(path):

    with path.open() as handle:

        header = None

        for line in handle:

            if line.startswith("##"):
                continue

            fields = line.strip().split()

            if not fields:
                continue

            if header is None:

                header = fields

                header[0] = header[0].lstrip("#")

                continue

            if len(fields) != len(header):

                raise ValueError(
                    f"Malformed row in {path.name}"
                )

            yield dict(zip(header, fields))


def sha256(path):

    with path.open("rb") as handle:

        return hashlib.file_digest(
            handle, "sha256"
        ).hexdigest()


def main():

    out = Path(os.environ["IGA_OUTPUT"])

    dest = Path(os.environ["IGA_DEST"])

    ref = Path(os.environ["IGA_REF"])

    expected_samples = set(
        (dest / "EUR.samples.txt").read_text().splitlines()
    )

    assert len(expected_samples) == 503

    samples = list(
        read_table(out / "chr1_eur.psam")
    )

    observed_samples = {
        row["IID"] for row in samples
    }

    assert len(samples) == 503

    assert observed_samples == expected_samples

    print("PASS: PLINK2 sample identity validation.")

    counts = Counter()

    last_position = 0

    position_keys = set()

    reference = IndexedFasta(ref)

    try:

        for row in read_table(out / "chr1_eur.pvar"):

            chrom = row["CHROM"]

            position = int(row["POS"])

            ra = row["REF"]

            aa = row["ALT"]

            key = row["ID"]

            assert chrom == "1"

            assert ra in {"A", "C", "G", "T"}

            assert aa in {"A", "C", "G", "T"}

            assert ra != aa

            assert key == f"{chrom}:{position}:{ra}:{aa}"

            assert position >= last_position

            if position != last_position:

                position_keys.clear()

            if key in position_keys:

                counts["duplicate_key_excess"] += 1

            position_keys.add(key)

            last_position = position

            observed = reference.fetch(
                "chr1", position, 1
            )

            if observed == ra:

                counts["reference_matches"] += 1

            else:

                counts["reference_mismatches"] += 1

            if {ra, aa} in (
                {"A", "T"},
                {"C", "G"}
            ):

                counts["palindromic_snps"] += 1

            counts["total_snps"] += 1

            if counts["total_snps"] % 1000000 == 0:

                print(
                    f"Audited {counts['total_snps']:,} variants",
                    flush=True
                )

    finally:

        reference.close()

    assert counts["total_snps"] > 0

    assert (
        counts["reference_matches"]
        + counts["reference_mismatches"]
        == counts["total_snps"]
    )

    print("PASS: Variant identity and reference audit completed.")

    frequency = Counter()

    pilot_variant = None

    for row in read_table(out / "chr1_frequency.acount"):

        alt_count = float(row["ALT_CTS"])

        observations = int(row["OBS_CT"])

        assert 0 <= alt_count <= observations <= 1006

        frequency["total_records"] += 1

        if observations == 0:

            frequency["no_called_alleles"] += 1

            continue

        af = alt_count / observations

        maf = min(af, 1 - af)

        if maf == 0:

            frequency["monomorphic"] += 1

        elif maf < 0.01:

            frequency["maf_below_1_percent"] += 1

        elif maf < 0.05:

            frequency["maf_1_to_5_percent"] += 1

        else:

            frequency["maf_at_least_5_percent"] += 1

        if row["ID"] == "1:114377568:A:G":

            pilot_variant = {
                "variant_key": row["ID"],
                "rsid_from_gwas": "rs2476601",
                "reference_allele": row["REF"],
                "alternate_allele": row["ALT"],
                "alternate_allele_count": alt_count,
                "observed_allele_count": observations,
                "alternate_allele_frequency": af,
                "minor_allele_frequency": maf
            }

    assert frequency["total_records"] == counts["total_snps"]

    assert pilot_variant is not None

    print("PASS: Allele frequency audit completed.")

    variant_missingness = Counter()

    max_variant_missingness = 0.0

    for row in read_table(out / "chr1_missingness.vmiss"):

        fraction = float(row["F_MISS"])

        assert 0 <= fraction <= 1

        variant_missingness["total_records"] += 1

        if fraction == 0:

            variant_missingness["complete_genotypes"] += 1

        if fraction > 0.02:

            variant_missingness["missingness_above_2_percent"] += 1

        max_variant_missingness = max(
            max_variant_missingness,
            fraction
        )

    assert (
        variant_missingness["total_records"]
        == counts["total_snps"]
    )

    sample_missingness = list(
        read_table(out / "chr1_missingness.smiss")
    )

    assert len(sample_missingness) == 503

    assert {
        row["IID"] for row in sample_missingness
    } == expected_samples

    sample_rates = [
        float(row["F_MISS"])
        for row in sample_missingness
    ]

    assert all(0 <= x <= 1 for x in sample_rates)

    print("PASS: Sample and variant missingness audit.")

    pedigree = (
        dest / "integrated_call_samples_v3.20250704.ALL.ped"
    )

    families = {}

    parent_pairs = set()

    represented = set()

    with pedigree.open() as handle:

        for line in handle:

            fields = line.strip().split()

            if len(fields) < 4:

                continue

            family, individual, father, mother = fields[:4]

            if individual not in expected_samples:

                continue

            assert individual not in represented

            represented.add(individual)

            families.setdefault(
                family, []
            ).append(individual)

            for parent in [father, mother]:

                if parent in expected_samples:

                    assert parent != individual

                    parent_pairs.add(
                        tuple(sorted(
                            [individual, parent]
                        ))
                    )

    multiple_member_families = [
        family for family, members in families.items()
        if len(members) > 1
    ]

    print(
        "European samples represented in pedigree:",
        len(represented)
    )

    print(
        "Within-panel recorded parent-child pairs:",
        len(parent_pairs)
    )

    print(
        "Multiple-member pedigree families:",
        len(multiple_member_families)
    )

    result = {

        "dataset": "1000genomes_phase3_grch37",

        "chromosome": 1,

        "ancestry_panel": "EUR",

        "sample_count": len(samples),

        "variant_qc": {
            key: counts[key]
            for key in [
                "total_snps",
                "reference_matches",
                "reference_mismatches",
                "duplicate_key_excess",
                "palindromic_snps"
            ]
        },

        "allele_frequency_qc": {
            key: frequency[key]
            for key in [
                "total_records",
                "no_called_alleles",
                "monomorphic",
                "maf_below_1_percent",
                "maf_1_to_5_percent",
                "maf_at_least_5_percent"
            ]
        },

        "variant_missingness_qc": {
            "total_records": variant_missingness["total_records"],
            "complete_genotypes":
                variant_missingness["complete_genotypes"],
            "missingness_above_2_percent":
                variant_missingness["missingness_above_2_percent"],
            "maximum_missingness": max_variant_missingness
        },

        "sample_missingness_qc": {
            "total_samples": len(sample_rates),
            "mean_missingness":
                sum(sample_rates) / len(sample_rates),
            "maximum_missingness": max(sample_rates),
            "samples_above_2_percent":
                sum(x > 0.02 for x in sample_rates)
        },

        "pedigree_review": {
            "represented_samples": len(represented),
            "unrepresented_samples":
                len(expected_samples - represented),
            "recorded_parent_child_pairs":
                len(parent_pairs),
            "multiple_member_families":
                len(multiple_member_families),
            "genotype_based_relatedness": "pending"
        },

        "pilot_variant": pilot_variant,

        "output_sha256": {
            name: sha256(out / name)
            for name in [
                "chr1_eur.pgen",
                "chr1_eur.pvar",
                "chr1_eur.psam",
                "chr1_frequency.acount",
                "chr1_missingness.vmiss",
                "chr1_missingness.smiss"
            ]
        },

        "limitations": [
            "Chromosome 1 only.",
            "Biallelic SNPs only.",
            "No MAF or missingness exclusions applied yet.",
            "PLINK sample founders assumed during import.",
            "Pedigree screening does not establish unrelatedness.",
            "Genotype-based relatedness review pending.",
            "Cross-dataset harmonisation pending."
        ]
    }

    assert sum(
        frequency[key]
        for key in [
            "no_called_alleles",
            "monomorphic",
            "maf_below_1_percent",
            "maf_1_to_5_percent",
            "maf_at_least_5_percent"
        ]
    ) == counts["total_snps"]

    result["status"] = (
        "preliminary_qc_completed"
        if counts["reference_mismatches"] == 0
        and counts["duplicate_key_excess"] == 0
        else "manual_variant_review_required"
    )

    (out / "reference_qc_report.json").write_text(
        json.dumps(result, indent=2) + "\n"
    )

    print(json.dumps(result, indent=2))

    print("PASS: Preliminary reference QC report generated.")


if __name__ == "__main__":

    main()
