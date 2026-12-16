import csv
import hashlib
import json
import math
import sys
from pathlib import Path

run = Path(sys.argv[1])
lock_path = Path(sys.argv[2])

def read_tsv(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))

def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

synthetic = json.loads(
    (run / "run1/validation_report.json").read_text()
)

assert synthetic["standard_scenarios_passed"] == 5
assert synthetic["prior_sensitivity_configurations"] == 42

posterior = read_tsv(
    run / "official/official_posterior_comparison.tsv"
)

snps = read_tsv(
    run / "official/official_snp_comparison.tsv"
)

assert len(posterior) == 42
assert len(snps) == 3360

assert len({
    (r["scenario"], float(r["p12"]))
    for r in posterior
}) == 42

assert len({
    (r["scenario"], float(r["p12"]), r["variant"])
    for r in snps
}) == 3360

errors = [float(r["hypothesis_error"]) for r in posterior]

snp_errors = [
    abs(float(r["python_conditional_h4"]) -
        float(r["official_conditional_h4"]))
    for r in snps
]

assert all(math.isfinite(x) for x in errors + snp_errors)

assert max(errors) < 1e-8
assert max(snp_errors) < 1e-8

for row in posterior:
    p = [float(row[f"H{i}"]) for i in range(5)]
    assert all(0 <= x <= 1 for x in p)
    assert abs(sum(p) - 1) < 1e-10

expected = json.loads(lock_path.read_text())

observed = json.loads(
    (run / "official/renv.lock").read_text()
)

assert len(expected["Packages"]) == 41

assert {
    k: v["Version"] for k, v in expected["Packages"].items()
} == {
    k: v["Version"] for k, v in observed["Packages"].items()
}

assert expected["Packages"]["coloc"]["Version"] == "5.2.3"

files = [
    run / "run1/synthetic_summary_statistics.tsv",
    run / "run1/hypothesis_validation.tsv",
    run / "run1/prior_sensitivity.tsv",
    run / "run1/validation_report.json",
    run / "official/python_conditional_h4.tsv",
    run / "official/official_posterior_comparison.tsv",
    run / "official/official_snp_comparison.tsv",
    run / "official/renv.lock",
    run / "official/coloc_warnings.txt",
    run / "official/R_session_info.txt"
]

report = {
    "status": "snakemake_coloc_validation_passed",
    "synthetic_scenarios": 6,
    "prior_configurations": 42,
    "hypothesis_probability_comparisons": 210,
    "conditional_snp_probability_comparisons": 3360,
    "maximum_hypothesis_difference": max(errors),
    "maximum_conditional_snp_difference": max(snp_errors),
    "locked_packages": 41,
    "coloc_version": "5.2.3",
    "real_data_colocalisation": "on_hold",
    "output_sha256": {
        str(p.relative_to(run)): digest(p)
        for p in files
    }
}

(run / "validation.json").write_text(
    json.dumps(report, indent=2) + "\n"
)

print(json.dumps(report, indent=2))
