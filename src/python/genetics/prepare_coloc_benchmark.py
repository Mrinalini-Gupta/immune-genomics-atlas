import csv
import sys
from pathlib import Path

from coloc_abf import coloc_abf

source = Path(sys.argv[1])
target = Path(sys.argv[2])

scenarios = {}

with source.open() as f:
    for row in csv.DictReader(f, delimiter="\t"):
        a, b = scenarios.setdefault(row["scenario"], ({}, {}))
        key = row["variant"]
        a[key] = (float(row["beta1"]), float(row["se1"]))
        b[key] = (float(row["beta2"]), float(row["se2"]))

assert len(scenarios) == 6

target.parent.mkdir(parents=True, exist_ok=True)

with target.open("w", newline="") as f:

    writer = csv.writer(f, delimiter="\t")
    writer.writerow(["scenario", "variant", "conditional_h4"])

    for scenario, (a, b) in scenarios.items():

        assert len(a) == len(b) == 80

        _, conditional = coloc_abf(a, b)

        for variant, probability in conditional.items():
            writer.writerow([scenario, variant, probability])

print("PASS: 480 conditional SNP probabilities generated.")
