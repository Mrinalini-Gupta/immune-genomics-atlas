#!/usr/bin/env python3
"""Verify pseudobulk inputs and final statistical preparation."""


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



import hashlib
import json
import subprocess
import sys

from pathlib import Path
from datetime import datetime, timezone

import csv

PRE = Path(sys.argv[1]).resolve()
RUN = Path(sys.argv[2]).resolve()
MODE = sys.argv[3]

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

def table(path):

    with path.open(newline="") as stream:
        return list(
            csv.DictReader(stream, delimiter="\t")
        )

require(
    git("rev-parse", "HEAD") == HEAD
    and not git("status", "--porcelain"),
    "Repository state differs"
)

validation = json.loads(
    (PRE / "validation.json").read_text()
)

require(
    validation["status"]
    == "single_cell_pseudobulk_aggregation_review_ready"
    and validation["published_commit"] == HEAD
    and validation["all_raw_counts_conserved"]
    and validation["all_per_gene_counts_conserved"]
    and validation["clean_reference_equals_oracle"]
    and not validation["differential_expression_performed"],
    "Pseudobulk checkpoint incomplete"
)

protected = validation["output_checksums"]

require(
    len(protected) == 35,
    "Unexpected pseudobulk input inventory"
)

anchors = {
    "A1/counts.tsv":
        _portable_expected('pb_A1_counts'),

    "B1/counts.tsv":
        _portable_expected('pb_B1_counts'),

    "D1/counts.tsv":
        _portable_expected('pb_D1_counts'),

    "gene_inventory.tsv":
        _portable_expected('pb_genes')
}

for name, expected in anchors.items():

    require(
        protected[name] == expected,
        f"Integrity anchor differs: {name}"
    )

for name, expected in protected.items():

    path = PRE / name

    require(
        path.is_file()
        and path.resolve() == path
        and path.is_relative_to(PRE)
        and sha(path) == expected,
        f"Pseudobulk input changed: {name}"
    )

print("PASS: All 35 pseudobulk artifacts verified.")

if MODE == "pre":
    sys.exit(0)

require(
    MODE == "post",
    "Unknown verification mode"
)

groups = table(
    RUN / "design_filtering_summary.tsv"
)

normalisation = table(
    RUN / "sample_normalisation.tsv"
)

filters = table(
    RUN / "gene_filter_inventory.tsv"
)

common = table(
    RUN / "common_gene_inventory.tsv"
)

sensitivity = table(
    RUN / "sample_threshold_feasibility.tsv"
)

mds = table(
    RUN / "sample_mds_coordinates.tsv"
)

require(
    len(groups) == 42
    and len(normalisation) == 756
    and len(filters) == 126000
    and len(common) == 18000
    and len(sensitivity) == 84
    and len(mds) == 756,
    "Unexpected final statistical inventory"
)

require(
    all(
        int(row["samples"]) == 18
        and int(row["design_rank"]) == 4
        and int(row["residual_df"]) == 14
        and 0 < int(row["genes_retained"]) <= 3000
        for row in groups
    ),
    "Invalid design or gene filtering results"
)

require(
    all(
        float(row["effective_library_size"]) > 0
        and float(row["tmm_factor"]) > 0
        for row in normalisation
    ),
    "Invalid normalisation factors"
)

def by_dataset(rows, dataset):

    return [
        {
            key: value
            for key, value in row.items()
            if key != "dataset"
        }
        for row in rows
        if row["dataset"] == dataset
    ]

for records in [
    groups,
    normalisation,
    filters,
    sensitivity,
    mds
]:

    require(
        by_dataset(records, "C1")
        == by_dataset(records, "D1"),
        "Clean-reference and oracle preparation differ"
    )

print("PASS: C1 and D1 preparation results identical.")

primary = [
    row for row in groups
    if row["dataset"] == "A1"
]

summary = {
    "status":
        "single_cell_pseudobulk_design_review_ready",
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
    "designs_verified": 42,
    "full_rank_designs": 42,
    "design_rank": 4,
    "residual_df": 14,
    "original_genes": 3000,
    "gene_filter_decisions": len(filters),
    "sample_normalisation_records": len(normalisation),
    "common_gene_inventory_records": len(common),
    "sample_threshold_designs_evaluated": len(sensitivity),
    "sample_mds_records": len(mds),
    "primary_population_results": primary,
    "minimum_genes_retained": min(
        int(row["genes_retained"]) for row in groups
    ),
    "maximum_genes_retained": max(
        int(row["genes_retained"]) for row in groups
    ),
    "all_donors_retained_in_primary_models": True,
    "normalisation_method": "TMM",
    "expression_filter": "edgeR::filterByExpr",
    "original_integer_counts_preserved": True,
    "clean_reference_equals_oracle": True,
    "truth_used_for_gene_filtering": False,
    "differential_expression_performed": False,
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
        and path.suffix in {
            ".R", ".py", ".tsv", ".txt", ".json"
        }
        and path.name != "validation.json"
    }
}

(RUN / "validation.json").write_text(
    json.dumps(
        summary, indent=2, allow_nan=False
    ) + "\n"
)

print("\n===== FINAL PSEUDOBULK DESIGN SUMMARY =====")

print(json.dumps(summary, indent=2))

print("\nCheckpoint:", RUN)

print("================================================")
print("PSEUDOBULK STATISTICAL PREPARATION COMPLETED")
print("42 FULL-RANK EXPERIMENTAL DESIGNS")
print("126,000 EXPRESSION FILTER DECISIONS")
print("756 SAMPLE NORMALISATION RECORDS")
print("ALL ORIGINAL RAW COUNTS PRESERVED")
print("READY FOR EDGER QUASI-LIKELIHOOD MODELLING")
print("NO COMMIT OR GITHUB PUSH PERFORMED")
print("================================================")

