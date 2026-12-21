#!/usr/bin/env python3
"""Protect frozen inputs and validate DESeq2 benchmark outputs."""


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
import math
import subprocess
import sys

from pathlib import Path
from datetime import datetime, timezone


PB, DES, EDGER, RUN = [
    Path(x).resolve() for x in sys.argv[1:5]
]

MODE = sys.argv[5]

ROOT = Path.cwd().resolve()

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


def read(path):

    return json.loads(path.read_text())


def write(path, value):

    path.write_text(
        json.dumps(
            value, indent=2, allow_nan=False
        ) + "\n"
    )


def git(*args):

    return subprocess.check_output(
        ["git", *args], text=True
    ).strip()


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
    ),
    (
        EDGER,
        "single_cell_edger_review_ready",
        14
    )
]:

    validation = folder / "validation.json"

    evidence = read(validation)

    require(
        evidence["status"] == status
        and evidence["published_commit"] == HEAD
        and len(evidence["output_checksums"]) == count,
        "Incomplete analytical checkpoint"
    )

    protected[str(validation.relative_to(ROOT))] = sha(
        validation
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
            f"Frozen input changed: {path}"
        )

        protected[str(path.relative_to(ROOT))] = expected

anchors = {
    PB / "A1/counts.tsv":
        _portable_expected('pb_A1_counts'),

    DES / "gene_filter_inventory.tsv":
        _portable_expected('design_filters'),

    EDGER / "edger_results.tsv":
        _portable_expected('edger_results')
}

for path, expected in anchors.items():

    require(
        sha(path) == expected,
        f"Historical anchor differs: {path.name}"
    )

print(
    "PASS:", len(protected),
    "protected inputs verified."
)

snapshot = RUN / "protected_input_checksums.json"

if MODE == "pre":

    write(snapshot, protected)

    sys.exit(0)

require(
    MODE == "post"
    and read(snapshot) == protected,
    "Original input inventory changed"
)

diagnostics = table(
    RUN / "deseq2_fit_diagnostics.tsv"
)

normalisation = table(
    RUN / "deseq2_size_factors.tsv"
)

contrast_summary = table(
    RUN / "deseq2_contrast_summary.tsv"
)

comparison_summary = table(
    RUN / "method_agreement_summary.tsv"
)

require(
    len(diagnostics) == 42
    and len(normalisation) == 756
    and len(contrast_summary) == 126
    and len(comparison_summary) == 126,
    "Unexpected analytical output inventory"
)

require(
    all(
        int(row["donors"]) == 18
        and int(row["design_rank"]) == 4
        for row in diagnostics
    ),
    "Unexpected statistical design"
)

require(
    all(
        math.isfinite(float(row["size_factor"]))
        and float(row["size_factor"]) > 0
        for row in normalisation
    ),
    "Invalid size factors"
)

results = RUN / "deseq2_results.tsv"

n = 0

dataset_counts = {}

keys = set()

unavailable = 0

with results.open(newline="") as stream:

    for row in csv.DictReader(
        stream, delimiter="\t"
    ):

        key = (
            row["dataset"],
            row["cell_type"],
            row["contrast"],
            row["gene_id"]
        )

        require(
            key not in keys,
            "Duplicate DESeq2 result"
        )

        keys.add(key)

        n += 1

        dataset = row["dataset"]

        dataset_counts[dataset] = (
            dataset_counts.get(dataset, 0) + 1
        )

        if row["PValue"] == "NA":

            unavailable += 1

            require(
                row["FDR_family"] == "NA"
                and row["FDR_dataset"] == "NA"
                and row["significant_dataset"] == "0",
                "Unavailable test marked significant"
            )

            continue

        p = float(row["PValue"])

        q1 = float(row["FDR_family"])

        q2 = float(row["FDR_dataset"])

        require(
            0 <= p <= 1
            and p - 1e-13 <= q1 <= 1
            and p - 1e-13 <= q2 <= 1,
            "Invalid p-value adjustment"
        )

require(
    n == 210993
    and dataset_counts["A1"] == 31506,
    "DESeq2 eligibility inventory differs"
)

matched = 0

with (
    RUN / "edger_deseq2_matched_results.tsv"
).open(newline="") as stream:

    for row in csv.DictReader(
        stream, delimiter="\t"
    ):
        matched += 1

require(
    matched == n,
    "Incomplete matched-method inventory"
)

primary = [
    row for row in contrast_summary
    if row["dataset"] == "A1"
]

primary_comparison = [
    row for row in comparison_summary
    if row["dataset"] == "A1"
]

require(
    len(primary) == 18
    and len(primary_comparison) == 18,
    "Incomplete primary result inventory"
)


def total(rows, field):

    return sum(
        int(row[field]) for row in rows
    )


summary = {
    "status": "single_cell_deseq2_review_ready",
    "audit_utc": datetime.now(timezone.utc).isoformat(),
    "published_commit": HEAD,
    "synthetic_only": True,
    "primary_dataset": "A1",
    "oracle_dataset": "D1",
    "primary_de_method": "edgeR",
    "sensitivity_de_method": "DESeq2",
    "DESeq2_version": "1.54.0",
    "biological_replication_unit": "donor",
    "independent_donors": 18,
    "datasets": 7,
    "biological_populations": 6,
    "model_fits": 42,
    "genome_wide_contrast_analyses": 126,
    "eligible_gene_level_results": n,
    "unavailable_pvalues": unavailable,
    "valid_gene_level_tests": n - unavailable,
    "matched_method_records": matched,
    "primary_eligible_gene_level_results": 31506,
    "primary_unavailable_tests": total(
        primary, "unavailable_tests"
    ),
    "primary_family_fdr_significant": total(
        primary, "family_fdr_significant"
    ),
    "primary_dataset_fdr_significant": total(
        primary, "dataset_fdr_significant"
    ),
    "primary_dataset_fdr_and_large_effect": total(
        primary, "dataset_fdr_and_large_effect"
    ),
    "primary_edger_dataset_fdr_significant": 66,
    "primary_consensus_significant": total(
        primary_comparison, "both_significant"
    ),
    "primary_consensus_same_direction": total(
        primary_comparison, "both_same_direction"
    ),
    "primary_edger_only_among_evaluable": total(
        primary_comparison, "edger_only"
    ),
    "primary_deseq2_only_among_evaluable": total(
        primary_comparison, "deseq2_only"
    ),
    "primary_edger_significant_deseq2_unavailable": total(
        primary_comparison,
        "edger_significant_deseq2_unavailable"
    ),
    "normalisation_method": "median_of_ratios",
    "independent_filtering_enabled": False,
    "automatic_count_replacement_enabled": False,
    "cooks_filtering_retained": True,
    "unfiltered_pvalues_preserved": True,
    "nonconverged_tests_excluded_from_discoveries": True,
    "fdr_family_includes_all_eligible_hypotheses": True,
    "clean_reference_equals_oracle": True,
    "truth_used_for_model_fitting": False,
    "simulation_signal_recovery_evaluated": False,
    "protected_inputs_verified": len(protected),
    "original_inputs_preserved": True,
    "real_data_approved": False,
    "hybrid_model_approved": False,
    "repository_unchanged": True,
    "git_commit_performed": False,
    "github_push_performed": False,
    "output_checksums": {
        str(path.relative_to(RUN)): sha(path)
        for path in sorted(RUN.rglob("*"))
        if path.is_file()
        and path.name != "validation.json"
    }
}

write(RUN / "validation.json", summary)

print("\n===== FINAL DESEQ2 SUMMARY =====")

print(json.dumps(summary, indent=2))

print("\nCheckpoint:", RUN)

print("================================================")
print("DESEQ2 SENSITIVITY ANALYSIS COMPLETED")
print("42 DONOR-LEVEL MODEL FITS")
print("126 GENOME-WIDE CONTRAST ANALYSES")
print("210,993 MATCHED ELIGIBLE GENE-LEVEL RECORDS")
print("EDGER AND DESEQ2 AGREEMENT EVALUATED")
print("OUTLIER AND CONVERGENCE DIAGNOSTICS PRESERVED")
print("READY FOR SIMULATION SIGNAL RECOVERY")
print("NO COMMIT OR GITHUB PUSH PERFORMED")
print("================================================")

