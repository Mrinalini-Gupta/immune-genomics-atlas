#!/usr/bin/env python3

"""Audit GWAS allele orientation against an indexed reference FASTA."""

import argparse
import csv
import gzip
import hashlib
import json
import mmap
import re
import tempfile

from collections import Counter, defaultdict
from pathlib import Path

from audit_gwas import COLUMNS

DNA = re.compile(r"^[ACGT]+$")

AUTOSOMES = {str(i) for i in range(1, 23)}

CATEGORIES = [
    "other_allele_only_matches",
    "effect_allele_only_matches",
    "both_alleles_match",
    "neither_allele_matches",
    "invalid_alleles",
    "invalid_coordinate",
    "ambiguous_reference_sequence",
    "malformed_row",
]


def digest(path, algorithm="sha256"):

    with path.open("rb") as handle:
        return hashlib.file_digest(
            handle, algorithm
        ).hexdigest()


class IndexedFasta:

    def __init__(self, path):

        self.index = {}

        index_path = Path(str(path) + ".fai")

        for line in index_path.read_text().splitlines():

            name, length, offset, bases, width = (
                line.split("\t")[:5]
            )

            assert name not in self.index

            entry = tuple(map(
                int,
                (length, offset, bases, width)
            ))

            assert entry[0] > 0
            assert entry[1] >= 0
            assert entry[2] > 0
            assert entry[3] >= entry[2]

            self.index[name] = entry

        self.handle = path.open("rb")

        self.mapping = mmap.mmap(
            self.handle.fileno(),
            0,
            access=mmap.ACCESS_READ
        )

    def close(self):

        self.mapping.close()
        self.handle.close()

    def fetch(self, chrom, position, length):

        size, offset, bases, width = self.index[chrom]

        start = position - 1

        stop = start + length - 1

        if start < 0 or stop >= size:
            return None

        first = (
            offset
            + (start // bases) * width
            + start % bases
        )

        last = (
            offset
            + (stop // bases) * width
            + stop % bases
        )

        sequence = (
            self.mapping[first:last + 1]
            .replace(b"\n", b"")
            .replace(b"\r", b"")
            .upper()
        )

        assert len(sequence) == length

        return sequence.decode("ascii")


def classify(reference, chrom, position, ea, oa):

    if (
        not DNA.fullmatch(ea)
        or not DNA.fullmatch(oa)
        or ea == oa
    ):
        return "invalid_alleles"

    chrom = "chr" + chrom

    if chrom not in reference.index:

        return "invalid_coordinate"

    try:

        position = int(position)

    except ValueError:

        return "invalid_coordinate"

    sequence = reference.fetch(
        chrom,
        position,
        max(len(ea), len(oa))
    )

    if sequence is None:

        return "invalid_coordinate"

    if not DNA.fullmatch(sequence):

        return "ambiguous_reference_sequence"

    other_match = sequence.startswith(oa)

    effect_match = sequence.startswith(ea)

    if other_match and effect_match:

        return "both_alleles_match"

    if other_match:

        return "other_allele_only_matches"

    if effect_match:

        return "effect_allele_only_matches"

    return "neither_allele_matches"


def variant_type(ea, oa):

    if (
        not DNA.fullmatch(ea)
        or not DNA.fullmatch(oa)
        or ea == oa
    ):
        return "unclassified"

    if len(ea) == len(oa) == 1:

        return "SNP"

    if len(ea) != len(oa):

        return "length_changing_variant"

    return "multi_base_substitution"


def self_test():

    with tempfile.TemporaryDirectory() as tmp:

        path = Path(tmp) / "test.fa"

        path.write_bytes(
            b">chr1\nAcGT\nACNT\n"
        )

        Path(str(path) + ".fai").write_text(
            "chr1\t8\t6\t4\t5\n"
        )

        ref = IndexedFasta(path)

        try:

            assert ref.fetch("chr1", 1, 4) == "ACGT"

            assert ref.fetch("chr1", 3, 4) == "GTAC"

            assert ref.fetch("chr1", 8, 1) == "T"

            assert ref.fetch("chr1", 8, 2) is None

            assert classify(
                ref, "1", "1", "G", "A"
            ) == "other_allele_only_matches"

            assert classify(
                ref, "1", "1", "A", "G"
            ) == "effect_allele_only_matches"

            assert classify(
                ref, "1", "1", "AC", "A"
            ) == "both_alleles_match"

            assert classify(
                ref, "1", "1", "G", "T"
            ) == "neither_allele_matches"

            assert classify(
                ref, "1", "7", "G", "A"
            ) == "ambiguous_reference_sequence"

            assert classify(
                ref, "1", "1", "NA", "A"
            ) == "invalid_alleles"

            assert classify(
                ref, "1", "0", "G", "A"
            ) == "invalid_coordinate"

        finally:

            ref.close()

    print(
        "PASS: FASTA lookup, line boundaries, soft masking "
        "and allele classification.",
        flush=True
    )


def main():

    parser = argparse.ArgumentParser()

    parser.add_argument("--input", type=Path, required=True)

    parser.add_argument("--reference", type=Path, required=True)

    parser.add_argument("--chrom-sizes", type=Path, required=True)

    parser.add_argument("--previous", type=Path, required=True)

    parser.add_argument("--output", type=Path, required=True)

    args = parser.parse_args()

    self_test()

    previous = json.loads(
        (
            args.previous / "statistical_qc_report.json"
        ).read_text()
    )

    source_sha = digest(args.input)

    assert source_sha == previous["input_sha256"]

    reference = IndexedFasta(args.reference)

    chrom_sizes = dict(
        line.split()
        for line in args.chrom_sizes.read_text().splitlines()
    )

    for chrom in AUTOSOMES:

        name = "chr" + chrom

        assert (
            reference.index[name][0]
            == int(chrom_sizes[name])
        )

    print("PASS: All 22 reference chromosome lengths.", flush=True)

    pair_records = json.loads(
        (
            args.previous / "duplicate_pair_evidence.json"
        ).read_text()
    )

    duplicate_keys = {
        item["variant_key"]
        for item in pair_records
    }

    assert len(duplicate_keys) == 353

    counts = Counter()

    by_type = defaultdict(Counter)

    by_chromosome = defaultdict(Counter)

    pairs = defaultdict(list)

    examples = Counter()

    total = 0

    examples_path = (
        args.output / "reference_review_examples.tsv"
    )

    try:

        with (
            gzip.open(
                args.input, "rt", newline=""
            ) as source,
            examples_path.open(
                "w", newline=""
            ) as evidence
        ):

            reader = csv.reader(source, delimiter="\t")

            assert next(reader) == COLUMNS

            writer = csv.writer(
                evidence, delimiter="\t"
            )

            writer.writerow(
                COLUMNS + ["reference_category"]
            )

            for row in reader:

                total += 1

                if total % 1000000 == 0:

                    print(
                        f"Scanned {total:,} rows",
                        flush=True
                    )

                if len(row) != len(COLUMNS):

                    counts["malformed_row"] += 1

                    continue

                (
                    rsid, chrom, pos, ea, oa,
                    beta, se, p, hg19_id, pos38
                ) = row

                category = classify(
                    reference, chrom, pos, ea, oa
                )

                kind = variant_type(ea, oa)

                counts[category] += 1

                by_type[kind][category] += 1

                by_chromosome[chrom][category] += 1

                if category != "other_allele_only_matches":

                    if examples[category] < 50:

                        writer.writerow(
                            row + [category]
                        )

                        examples[category] += 1

                if (
                    not DNA.fullmatch(ea)
                    or not DNA.fullmatch(oa)
                    or ea == oa
                ):

                    continue

                try:

                    a1, a2 = sorted((ea, oa))

                    key = (
                        f"{chrom}:{int(pos)}:{a1}:{a2}"
                    )

                except ValueError:

                    continue

                if key in duplicate_keys:

                    record = dict(zip(COLUMNS, row))

                    record["reference_category"] = category

                    pairs[key].append(record)

    finally:

        reference.close()

    assert total == previous["total_rows"]

    assert sum(counts.values()) == total

    assert set(pairs) == duplicate_keys

    assert sum(map(len, pairs.values())) == 706

    pair_summary = Counter()

    pair_evidence = []

    for key, rows in sorted(pairs.items()):

        categories = sorted(
            row["reference_category"]
            for row in rows
        )

        combination = " + ".join(categories)

        pair_summary[combination] += 1

        pair_evidence.append({
            "variant_key": key,
            "reference_classification": combination,
            "records": rows
        })

    assert sum(pair_summary.values()) == 353

    (
        args.output / "duplicate_reference_evidence.json"
    ).write_text(
        json.dumps(pair_evidence, indent=2) + "\n"
    )

    report = {
        "total_rows": total,

        "input_sha256": source_sha,

        "reference_build": "UCSC hg19 / GRCh37",

        "reference_source": (
            "https://hgdownload.soe.ucsc.edu/"
            "goldenPath/hg19/bigZips/hg19.fa.gz"
        ),

        "reference_archive_md5": digest(
            Path(str(args.reference) + ".gz"),
            "md5"
        ),

        "reference_fasta_sha256": digest(args.reference),

        "reference_index_sha256": digest(
            Path(str(args.reference) + ".fai")
        ),

        "reference_match_counts": {
            name: counts[name]
            for name in CATEGORIES
        },

        "by_variant_type": {
            key: dict(value)
            for key, value in by_type.items()
        },

        "by_chromosome": {
            key: dict(value)
            for key, value in by_chromosome.items()
        },

        "duplicate_groups": len(pairs),

        "duplicate_pair_reference_classification":
            dict(pair_summary),

        "limitations": [
            "Sequence matching is not full variant normalisation.",
            "Both alleles may match an indel reference prefix.",
            "Strand complements are not automatically applied.",
            "Reference matching cannot establish correct effect estimates.",
            "GRCh38 allele mapping remains unverified.",
            "No alleles, betas or p-values were modified.",
            "No variants were removed."
        ]
    }

    assert report["reference_archive_md5"] == (
        "806c02398f5ac5da8ffd6da2d1d5d1a9"
    )

    (
        args.output / "reference_qc_report.json"
    ).write_text(
        json.dumps(report, indent=2) + "\n"
    )

    # Compact terminal report.
    print("\n===== REFERENCE ALLELE QC SUMMARY =====")

    print(json.dumps({
        "total_rows": total,
        "reference_match_counts":
            report["reference_match_counts"],
        "by_variant_type":
            report["by_variant_type"],
        "duplicate_groups":
            report["duplicate_groups"],
        "duplicate_pair_reference_classification":
            report["duplicate_pair_reference_classification"],
        "reference_fasta_sha256":
            report["reference_fasta_sha256"]
    }, indent=2))

    print("\nPASS: Complete reference allele audit.")


if __name__ == "__main__":

    main()
