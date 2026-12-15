#!/usr/bin/env python3

import csv
import os

from pathlib import Path

out = Path(os.environ["IGA_OUTPUT"])
raw = Path(os.environ["IGA_RAW"])

samples = (
    out / "regional_samples.txt"
).read_text().splitlines()

expected = set(
    (raw / "EUR.samples.txt").read_text().splitlines()
)

assert len(samples) == len(set(samples)) == 503
assert set(samples) == expected

with (out / "ptpn22_region_matched.tsv").open() as handle:

    rows = list(
        csv.DictReader(handle, delimiter="\t")
    )

metadata = {
    row["variant_key"]: row for row in rows
}

assert len(metadata) == len(rows)

gt_map = {
    "0|0": 0, "0/0": 0,
    "0|1": 1, "1|0": 1,
    "0/1": 1, "1/0": 1,
    "1|1": 2, "1/1": 2
}

genotypes = {}

with (out / "regional_gt.tsv").open() as handle:

    for line in handle:

        fields = line.rstrip("\n").split("\t")

        key = ":".join(fields[:4])

        assert key in metadata
        assert key not in genotypes

        calls = [gt_map[x] for x in fields[4:]]

        assert len(calls) == 503

        assert sum(calls) == int(
            metadata[key]["reference_alt_count"]
        )

        genotypes[key] = calls

assert set(genotypes) == set(metadata)

with (out / "regional_alt_dosages.tsv").open(
    "w", newline=""
) as handle:

    writer = csv.writer(
        handle, delimiter="\t", lineterminator="\n"
    )

    writer.writerow(["variant_key", *samples])

    for row in rows:

        key = row["variant_key"]

        writer.writerow([key, *genotypes[key]])

print("PASS: All 503 sample identities verified.")

print("PASS: Genotypes encoded as ALT allele counts.")

print("PASS: Allele counts agree with PLINK2 frequency output.")

print("Regional SNPs:", len(rows))

print("Genotype calls verified:", len(rows) * 503)
