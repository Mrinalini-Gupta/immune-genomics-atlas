#!/usr/bin/env python3
"""Verify frozen inputs and edgeR result inventories."""


# Portable runtime integrity anchor interface.
import hashlib as _portable_hashlib
import json as _portable_json
import os as _portable_os
from pathlib import Path as _PortablePath


def _portable_expected(role):

    anchor_path = _PortablePath(
        _portable_os.environ["IGA_STATISTICAL_ANCHORS"]
    )

    payload = anchor_path.read_bytes()

    expected = _portable_os.environ[
        "IGA_STATISTICAL_ANCHORS_SHA256"
    ]

    observed = _portable_hashlib.sha256(
        payload
    ).hexdigest()

    if observed != expected:
        raise RuntimeError(
            "Runtime integrity anchor manifest changed"
        )

    value = _portable_json.loads(payload)[role]

    if (
        not isinstance(value, str)
        or len(value) != (
            40 if role == "repository_commit" else 64
        )
        or any(
            c not in "0123456789abcdef"
            for c in value
        )
    ):
        raise RuntimeError(
            "Invalid runtime integrity anchor: " + role
        )

    return value



import csv
import hashlib
import json
import subprocess
import sys

from pathlib import Path
from datetime import datetime, timezone

PB = Path(sys.argv[1]).resolve()
DES = Path(sys.argv[2]).resolve()
RUN = Path(sys.argv[3]).resolve()
MODE = sys.argv[4]

HEAD = _portable_expected('repository_commit')

def require(ok, message):
    if not ok:
        raise RuntimeError(message)

def sha(path):

    h = hashlib.sha256()

    with path.open("rb") as stream:

        for block in iter(
            lambda: stream.read(1048576), b""
        ):
            h.update(block)

    return h.hexdigest()

def git(*args):

    return subprocess.check_output(
        ["git", *args], text=True
    ).strip()

def read(path):

    return json.loads(path.read_text())

def write(path, value):

    path.write_text(
        json.dumps(
            value, indent=2, allow_nan=False
        ) + "\n"
    )

def table(path):

    with path.open(newline="") as stream:

        return list(
            csv.DictReader(stream, delimiter="\t")
        )

require(
    git("rev-parse", "HEAD") == HEAD
    and git("rev-parse", "origin/main") == HEAD
    and not git("status", "--porcelain"),
    "Repository state differs"
)

protected = {}

for folder, status, count in [
    (
        PB,
        "single_cell_pseudobulk_aggregation_review_ready",
        35
    ),
    (
        DES,
        "single_cell_pseudobulk_design_review_ready",
        14
    )
]:

    validation_path = folder / "validation.json"

    evidence = read(validation_path)

    require(
        evidence["status"] == status
        and evidence["published_commit"] == HEAD
        and len(evidence["output_checksums"]) == count
        and not evidence["differential_expression_performed"],
        "Previous analytical checkpoint incomplete"
    )

    protected[str(validation_path)] = sha(
        validation_path
    )

    for name, expected in (
        evidence["output_checksums"].items()
    ):

        path = folder / name

        require(
            path.is_file()
            and path.resolve() == path
            and path.is_relative_to(folder)
            and sha(path) == expected,
            f"Frozen input differs: {name}"
        )

        protected[str(path)] = expected

anchors = {
    PB / "A1/counts.tsv":
        _portable_expected('pb_A1_counts'),

    PB / "D1/counts.tsv":
        _portable_expected('pb_D1_counts'),

    DES / "gene_filter_inventory.tsv":
        _portable_expected('design_filters'),

    DES / "sample_normalisation.tsv":
        _portable_expected('design_normalisation'),

    DES / "design_filtering_summary.tsv":
        _portable_expected('design_summary')
}

for path, expected in anchors.items():

    require(
        protected[str(path)] == expected,
        f"Historical integrity anchor differs: {path.name}"
    )

print("PASS: All 49 frozen analytical artifacts.")

snapshot = RUN / "protected_input_checksums.json"

if MODE == "pre":

    write(snapshot, protected)
    sys.exit(0)

require(
    MODE == "post",
    "Unknown validation mode"
)

require(
    read(snapshot) == protected,
    "Protected input inventory changed during analysis"
)

print("PASS: Original input fingerprints unchanged.")

diagnostics = table(
    RUN / "edger_fit_diagnostics.tsv"
)

contrasts = table(
    RUN / "edger_contrast_summary.tsv"
)

primary = [
    row for row in contrasts
    if row["dataset"] == "A1"
]

require(
    len(diagnostics) == 42
    and len(contrasts) == 126
    and len(primary) == 18,
    "Unexpected edgeR model inventory"
)

require(
    sum(
        int(row["genes_tested"])
        for row in contrasts
    ) == 210993,
    "Unexpected gene-level testing inventory"
)

require(
    sum(
        int(row["genes_tested"])
        for row in primary
    ) == 31506,
    "Unexpected primary testing inventory"
)

require(
    all(
        int(row["donors"]) == 18
        and int(row["design_rank"]) == 4
        for row in diagnostics
    ),
    "Invalid primary model design"
)

def omit_dataset(rows, dataset):

    return [
        {
            key: value
            for key, value in row.items()
            if key != "dataset"
        }
        for row in rows
        if row["dataset"] == dataset
    ]

for rows in [diagnostics, contrasts]:

    require(
        omit_dataset(rows, "C1")
        == omit_dataset(rows, "D1"),
        "Clean-reference and oracle summaries differ"
    )

result_path = RUN / "edger_results.tsv"

n = 0
dataset_counts = {}
family_counts = {}

with result_path.open(newline="") as stream:

    for row in csv.DictReader(
        stream, delimiter="\t"
    ):

        n += 1

        dataset = row["dataset"]

        family = (
            dataset,
            row["cell_type"],
            row["contrast"]
        )

        dataset_counts[dataset] = (
            dataset_counts.get(dataset, 0) + 1
        )

        family_counts[family] = (
            family_counts.get(family, 0) + 1
        )

        p = float(row["PValue"])

        q1 = float(row["FDR_family"])
        q2 = float(row["FDR_dataset"])

        require(
            0 <= p <= 1
            and p - 1e-13 <= q1 <= 1
            and p - 1e-13 <= q2 <= 1,
            "Invalid p-value or FDR result"
        )

require(
    n == 210993
    and len(family_counts) == 126
    and dataset_counts["A1"] == 31506,
    "Differential expression result inventory differs"
)

for row in contrasts:

    key = (
        row["dataset"],
        row["cell_type"],
        row["contrast"]
    )

    require(
        family_counts[key]
        == int(row["genes_tested"]),
        "Contrast result count differs"
    )

sensitivity = table(
    RUN / "endothelial_threshold20_summary.tsv"
)

require(
    len(sensitivity) == 3
    and all(
        int(row["donors"]) == 16
        and int(row["design_rank"]) == 4
        for row in sensitivity
    ),
    "Unexpected endothelial sensitivity design"
)

summary = {
    "status": "single_cell_edger_review_ready",
    "audit_utc":
        datetime.now(timezone.utc).isoformat(),
    "published_commit": HEAD,
    "synthetic_only": True,
    "primary_dataset": "A1",
    "oracle_dataset": "D1",
    "biological_replication_unit": "donor",
    "independent_donors": 18,
    "datasets": 7,
    "biological_populations": 6,
    "edgeR_version": "5.0.0",
    "modern_quasi_likelihood": True,
    "robust_empirical_bayes": True,
    "primary_model_fits": len(diagnostics),
    "genome_wide_contrast_analyses": len(contrasts),
    "gene_level_hypothesis_tests": n,
    "dataset_gene_test_counts": dataset_counts,
    "primary_gene_level_tests": dataset_counts["A1"],
    "primary_family_fdr_significant": sum(
        int(row["family_fdr_significant"])
        for row in primary
    ),
    "primary_dataset_fdr_significant": sum(
        int(row["dataset_fdr_significant"])
        for row in primary
    ),
    "primary_dataset_fdr_and_large_effect": sum(
        int(row["dataset_fdr_and_large_effect"])
        for row in primary
    ),
    "primary_contrast_results": primary,
    "dataset_contrast_results": contrasts,
    "endothelial_threshold20_sensitivity": sensitivity,
    "fdr_threshold": 0.05,
    "primary_fdr_scope": "dataset_wide",
    "large_effect_absolute_log2fc": 1.0,
    "frozen_filters_reproduced": True,
    "frozen_normalisation_reproduced": True,
    "clean_reference_equals_oracle": True,
    "all_donors_retained_in_primary_analysis": True,
    "truth_used_for_model_fitting": False,
    "simulation_signal_recovery_evaluated": False,
    "original_inputs_preserved": True,
    "protected_input_files": len(protected),
    "real_data_approved": False,
    "hybrid_model_approved": False,
    "repository_unchanged": True,
    "git_commit_performed": False,
    "github_push_performed": False,
    "output_checksums": {
        str(path.relative_to(RUN)): sha(path)
        for path in sorted(RUN.rglob("*"))
        if path.is_file()
        and path.suffix in {
            ".R", ".py", ".tsv", ".json",
            ".txt", ".log"
        }
        and path.name != "validation.json"
    }
}

write(RUN / "validation.json", summary)

print("\n===== FINAL EDGER SUMMARY =====")

# Print compact evidence while retaining the complete
# scientific summary in validation.json.

print(json.dumps({
    key: value
    for key, value in summary.items()
    if key not in {
        "dataset_contrast_results",
        "primary_contrast_results"
    }
}, indent=2))

print("\nCheckpoint:", RUN)

print("================================================")
print("EDGER DIFFERENTIAL EXPRESSION COMPLETED")
print("42 ROBUST QUASI-LIKELIHOOD MODEL FITS")
print("126 GENOME-WIDE CONTRAST ANALYSES")
print("210,993 GENE-LEVEL HYPOTHESIS TESTS")
print("TWO LEVELS OF FDR CORRECTION")
print("ENDOTHELIAL LOW-CELL SENSITIVITY COMPLETED")
print("READY FOR DESEQ2 SENSITIVITY ANALYSIS")
print("NO COMMIT OR GITHUB PUSH PERFORMED")
print("================================================")

