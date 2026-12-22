import gc
import hashlib
import json
import subprocess
import sys
import time

from pathlib import Path
from datetime import datetime, timezone

import numpy as np
import pandas as pd

from scipy import sparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


ROOT = Path.cwd().resolve()
SCRATCH = ROOT / "scratch"
RUN = Path(sys.argv[1]).resolve()

POP = SCRATCH / "real-synovial-population-evaluation-yysbRZKN"
DES = SCRATCH / "real-synovial-statistical-design-efQu5mBo"
NORM = SCRATCH / "real-synovial-atlas-normalisation-96Wqqw7Q"

HEAD = "d5ea58003751d3cc5bc9e145f0b1cdbd21d5f122"

ARMS = [
    "A1", "A2", "A3",
    "B1", "B2", "B3", "B4", "B5"
]

PRIMARY = [
    "Fibroblast",
    "Endothelial",
    "Myeloid"
]

NG = 33538
N3 = 190846
N4 = 127173

UNKNOWN = "Unresolved"
ABSENT = "Not_in_population"

MIN_PROFILES = 20
MIN_COUNTS = 10000

started = time.monotonic()
protected = {}


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def sha(path):
    h = hashlib.sha256()

    with Path(path).open("rb") as stream:
        for block in iter(
            lambda: stream.read(4194304), b""
        ):
            h.update(block)

    return h.hexdigest()


def read(path):
    return json.loads(Path(path).read_text())


def write(path, value):
    path = Path(path)

    temporary = path.with_suffix(
        path.suffix + ".tmp"
    )

    temporary.write_text(
        json.dumps(
            value,
            indent=2,
            sort_keys=True,
            allow_nan=False
        ) + "\n"
    )

    temporary.replace(path)


def table(path):
    return pd.read_csv(
        path,
        sep="\t",
        keep_default_na=False
    )


def save(frame, path):
    frame.to_csv(
        path,
        sep="\t",
        index=False
    )


def boolean(series):
    values = series.astype(str).str.lower()

    require(
        values.isin(["true", "false"]).all(),
        "Unexpected Boolean values"
    )

    return values == "true"


def git(*args):
    return subprocess.check_output(
        ["git", *args],
        text=True
    ).strip()


def guard():
    require(
        git("branch", "--show-current") == "main"
        and git("rev-parse", "HEAD") == HEAD
        and git("rev-parse", "origin/main") == HEAD
        and not git("status", "--porcelain"),
        "Repository state changed"
    )


def checkpoint(folder, status):
    path = folder / "validation.json"
    report = read(path)

    require(
        report["status"] == status
        and report["published_commit"] == HEAD
        and not report.get(
            "human_data_inference_approved", False
        ),
        f"Unexpected source checkpoint: {folder}"
    )

    protected[path] = sha(path)

    return report


def verified(folder, report, name):
    path = folder / name

    require(
        path.is_file()
        and path.resolve() == path
        and path.is_relative_to(folder),
        f"Invalid source path: {path}"
    )

    expected = report["output_checksums"][name]

    require(
        sha(path) == expected,
        f"Source checksum differs: {path}"
    )

    protected[path] = expected

    return path


guard()

require(
    RUN.is_relative_to(SCRATCH)
    and not (RUN / "validation.json").exists(),
    "Invalid or already completed checkpoint"
)


print("\n===== 1. VERIFY SOURCE CHECKPOINTS =====")

pe = checkpoint(
    POP,
    "real_synovial_analytical_population_review_ready"
)

de = checkpoint(
    DES,
    "real_synovial_statistical_design_review_ready"
)

ne = checkpoint(
    NORM,
    "real_synovial_exploratory_atlas_review_ready"
)

gate = read(
    verified(
        DES, de,
        "statistical_design_gate.json"
    )
)

require(
    pe["analytical_arms"] == 8
    and pe["S3_profiles"] == N3
    and pe["S4_profiles"] == N4
    and de["population_specific_designs"] == 85
    and de["candidate_designs_passing_screen"] == 28
    and gate["raw_pseudobulk_construction_permitted"]
    and not gate["human_data_inference_approved"]
    and not gate["differential_expression_modelling_approved"],
    "Unexpected statistical approval state"
)

membership_path = verified(
    POP, pe,
    "analytical_population_memberships.tsv.gz"
)

profiles = table(membership_path)

composition = table(
    verified(
        POP, pe,
        "sample_population_composition.tsv"
    )
)

inventory = table(
    verified(
        POP, pe,
        "sample_inventory.tsv"
    )
)

designs = table(
    verified(
        DES, de,
        "population_specific_design_review.tsv"
    )
)

design_memberships = table(
    verified(
        DES, de,
        "candidate_pseudobulk_design_memberships.tsv"
    )
)

samples = table(
    verified(
        NORM, ne,
        "sample_atlas_inventory.tsv"
    )
)

genes = table(
    verified(
        NORM, ne,
        "common_gene_inventory.tsv"
    )
)

require(
    len(profiles) == N3
    and profiles["droplet_key"].is_unique
    and len(composition) == 1302
    and len(inventory) == 14
    and inventory["sample_accession"].is_unique
    and len(designs) == 85
    and len(design_memberships) == 85 * 9
    and len(samples) == 14
    and samples["sample_accession"].is_unique
    and len(genes) == NG
    and genes["original_feature_id"].is_unique
    and genes["candidate_common_row"].astype(int).tolist()
        == list(range(1, NG+1)),
    "Source dimensions differ"
)

require(
    not composition.duplicated(
        ["arm", "sample_accession", "annotation"]
    ).any()
    and not designs.duplicated(
        ["arm", "annotation"]
    ).any()
    and not design_memberships.duplicated(
        ["arm", "annotation", "sample_accession"]
    ).any(),
    "Duplicate source records"
)

require(
    set(samples["sample_accession"])
        == set(inventory["sample_accession"])
        == set(profiles["sample_accession"]),
    "Sample identities differ"
)

require(
    inventory["disease_group"].value_counts().to_dict()
        == {"PsA": 5, "HC": 5, "RA": 4},
    "Disease group inventory differs"
)

for field in ["disease_group", "series"]:

    expected = inventory.set_index(
        "sample_accession"
    )[field]

    require(
        profiles["sample_accession"].map(
            expected
        ).tolist() == profiles[field].tolist(),
        f"Profile metadata differs: {field}"
    )

require(
    profiles["S4_no_retention"].astype(int).sum() == N4
    and profiles["total_expression_counts"].sum()
        == 394153971
    and profiles.loc[
        profiles["S4_no_retention"].astype(int) == 1,
        "total_expression_counts"
    ].sum() == 318630951,
    "Original profile or count totals differ"
)

designs["screen_pass"] = boolean(
    designs["minimum_sample_review_pass"]
)

designs["primary_candidate"] = boolean(
    designs["candidate_primary_analysis"]
)

design_memberships["eligible"] = boolean(
    design_memberships["candidate_pseudobulk_eligible"]
)

composition["previous_eligible"] = boolean(
    composition["pseudobulk_minimum_review_pass"]
)

require(
    designs["screen_pass"].sum() == 28
    and designs["primary_candidate"].sum() == 3
    and not boolean(
        designs["formal_inference_approved"]
    ).any(),
    "Design approval inventory differs"
)

gene_ids = genes[
    "original_feature_id"
].astype(str).to_numpy()

gene_symbols = genes[
    "candidate_gene_label"
].astype(str).to_numpy()

print("PASS: Population, gene and sample inventories.")
print("PASS: All 85 candidate statistical designs.")
print("PASS: Raw-count construction is permitted.")
print("PASS: Formal inference remains blocked.")


print("\n===== 2. FREEZE AGGREGATION CONFIGURATION =====")

groups = composition[[
    "arm", "annotation"
]].drop_duplicates().sort_values(
    ["arm", "annotation"]
).reset_index(drop=True)

groups["group_index"] = np.arange(
    len(groups)
)

require(
    len(groups) == 93
    and len(groups[groups["arm"] == "B5"]) == 16,
    "Annotation group inventory differs"
)

group_lookup = {
    (r.arm, r.annotation): int(r.group_index)
    for r in groups.itertuples()
}

arm_rows = {
    arm: groups.loc[
        groups["arm"] == arm,
        "group_index"
    ].to_numpy(dtype=np.int64)
    for arm in ARMS
}

sample_names = sorted(
    inventory["sample_accession"]
)

sample_lookup = {
    name: i
    for i, name in enumerate(sample_names)
}

config = {
    "source_program_sha256": sha(Path(__file__)),
    "membership_sha256": sha(membership_path),
    "source_checkpoints": {
        "population": sha(POP/"validation.json"),
        "design": sha(DES/"validation.json"),
        "normalisation": sha(NORM/"validation.json")
    },
    "arms": ARMS,
    "gene_features": NG,
    "samples": sample_names,
    "annotation_groups": 93,
    "count_dtype": "int64",
    "minimum_profiles": MIN_PROFILES,
    "minimum_counts": MIN_COUNTS,
    "unresolved_included_in_conservation": True,
    "unresolved_used_as_biological_target": False,
    "count_aggregation": "raw_integer_sum",
    "formal_inference_approved": False
}

config_path = RUN / "configuration.json"

if config_path.exists():

    require(
        read(config_path) == config,
        "Resume configuration differs"
    )

else:

    write(config_path, config)

config_sha = sha(config_path)

save(groups, RUN/"pseudobulk_group_index.tsv")

save(
    pd.DataFrame({
        "original_feature_row": np.arange(1, NG+1),
        "gene_id": gene_ids,
        "gene_symbol": gene_symbols
    }),
    RUN/"gene_inventory.tsv"
)


def aggregate(raw, assignment):

    result = (
        assignment
        @ raw.astype(np.int64, copy=False)
    ).toarray()

    require(
        result.dtype == np.int64
        and np.all(result >= 0),
        "Invalid aggregate count values"
    )

    return result


# Synthetic numerical fixture:
# 3 profiles, 3 genes, 2 groups.

fixture = sparse.csr_matrix(
    [
        [1, 0, 2],
        [0, 3, 1],
        [4, 0, 2]
    ],
    dtype=np.int32
)

assignment = sparse.csr_matrix(
    [
        [1, 0, 1],
        [0, 1, 0]
    ],
    dtype=np.int64
)

np.testing.assert_array_equal(
    aggregate(fixture, assignment),
    [
        [5, 0, 4],
        [0, 3, 1]
    ]
)

print("PASS: Exact raw-count aggregation fixture.")


print("\n===== 3. CONSTRUCT ALL SAMPLE PSEUDOBULKS =====")

sample_sources = samples.set_index(
    "sample_accession"
)

sample_count_totals = []

for number, gsm in enumerate(
    sample_names, 1
):

    print(
        f"\n--- SAMPLE {number}/14: {gsm} ---"
    )

    sample = sample_sources.loc[gsm]

    raw_path = verified(
        NORM, ne, sample["raw_matrix"]
    )

    meta_path = verified(
        NORM, ne,
        f"samples/{gsm}/S3_cell_metadata.tsv"
    )

    meta = table(meta_path)

    local = profiles[
        profiles["sample_accession"] == gsm
    ].copy()

    require(
        meta["droplet_key"].is_unique
        and len(meta) == len(local)
        and set(meta["droplet_key"])
            == set(local["droplet_key"]),
        f"Raw matrix profile identities differ: {gsm}"
    )

    # Align membership data exactly to original
    # full-transcriptome matrix row order.

    local = local.set_index(
        "droplet_key"
    ).loc[
        meta["droplet_key"]
    ].reset_index()

    require(
        meta["S3_matrix_row"].astype(int).tolist()
            == list(range(1, len(meta)+1))
        and local["droplet_key"].tolist()
            == meta["droplet_key"].tolist(),
        "Raw matrix row correspondence differs"
    )

    s4 = (
        local["S4_no_retention"]
        .astype(int).to_numpy() == 1
    )

    np.testing.assert_array_equal(
        s4.astype(int),
        meta["S4_no_retention"].astype(int)
    )

    expected_totals = local[
        "total_expression_counts"
    ].to_numpy(dtype=np.int64)

    np.testing.assert_array_equal(
        expected_totals,
        meta["total_expression_counts"]
        .to_numpy(dtype=np.int64)
    )

    expected = composition[
        composition["sample_accession"] == gsm
    ].set_index(
        ["arm", "annotation"]
    ).loc[
        pd.MultiIndex.from_frame(
            groups[["arm", "annotation"]]
        )
    ].reset_index()

    expected_sizes = expected[
        "profiles"
    ].to_numpy(dtype=np.int64)

    expected_counts = expected[
        "expression_counts"
    ].to_numpy(dtype=np.int64)

    output = (
        RUN/"sample_aggregates"/f"{gsm}.npz"
    )

    manifest = (
        RUN/"sample_aggregates"/f"{gsm}.json"
    )

    if manifest.exists():

        saved = read(manifest)

        require(
            saved["configuration_sha256"] == config_sha
            and saved["raw_matrix_sha256"]
                == protected[raw_path]
            and saved["metadata_sha256"]
                == protected[meta_path]
            and saved["output_sha256"] == sha(output)
            and saved["gene_conservation_verified"],
            "Saved sample checkpoint differs"
        )

        with np.load(
            output, allow_pickle=False
        ) as old:

            counts = old["counts"]
            sizes = old["profile_counts"]

            require(
                old["gene_ids"].tolist()
                    == gene_ids.tolist()
                and old["arms"].tolist()
                    == groups["arm"].tolist()
                and old["annotations"].tolist()
                    == groups["annotation"].tolist(),
                "Saved sample identities differ"
            )

        print("PASS: Completed sample aggregate reused.")

    else:

        raw = sparse.load_npz(raw_path)

        require(
            raw.shape == (len(local), NG)
            and raw.format == "csr"
            and raw.has_canonical_format
            and np.issubdtype(
                raw.dtype, np.integer
            )
            and np.all(raw.data > 0),
            "Invalid original raw matrix"
        )

        actual_totals = np.asarray(
            raw.sum(axis=1, dtype=np.int64)
        ).ravel()

        np.testing.assert_array_equal(
            actual_totals, expected_totals
        )

        row_parts = []
        col_parts = []

        for arm in ARMS:

            labels = local[arm].astype(str)

            included = (
                labels.to_numpy() != ABSENT
            )

            correct_membership = (
                np.ones(len(local), dtype=bool)
                if arm.startswith("A")
                else s4
            )

            np.testing.assert_array_equal(
                included, correct_membership
            )

            mapping = {
                annotation: index
                for (a, annotation), index
                in group_lookup.items()
                if a == arm
            }

            selected = labels[included].map(
                mapping
            )

            require(
                selected.notna().all(),
                f"Unmapped annotation: {arm}"
            )

            row_parts.append(
                selected.to_numpy(dtype=np.int64)
            )

            col_parts.append(
                np.flatnonzero(included)
            )

        rr = np.concatenate(row_parts)
        cc = np.concatenate(col_parts)

        assignment = sparse.csr_matrix(
            (
                np.ones(len(rr), dtype=np.int64),
                (rr, cc)
            ),
            shape=(93, len(local))
        )

        require(
            assignment.nnz == len(rr)
            and np.all(assignment.data == 1),
            "Duplicate profile-to-group assignment"
        )

        sizes = np.asarray(
            assignment.sum(axis=1)
        ).ravel()

        np.testing.assert_array_equal(
            sizes, expected_sizes
        )

        np.testing.assert_array_equal(
            np.asarray(
                assignment.sum(axis=0)
            ).ravel(),
            3 + 5*s4.astype(int)
        )

        counts = aggregate(raw, assignment)

        # Independent full-gene conservation check.
        # Each S3 arm must reproduce the complete
        # original sample transcriptome.
        # Each S4 arm must reproduce the S4 subset.

        raw_s3 = np.asarray(
            raw.sum(axis=0, dtype=np.int64)
        ).ravel()

        raw_s4 = np.asarray(
            raw[s4].sum(axis=0, dtype=np.int64)
        ).ravel()

        for arm in ARMS:

            reference = (
                raw_s3
                if arm.startswith("A")
                else raw_s4
            )

            np.testing.assert_array_equal(
                counts[arm_rows[arm]].sum(
                    axis=0, dtype=np.int64
                ),
                reference
            )

        np.testing.assert_array_equal(
            counts.sum(axis=1),
            expected_counts
        )

        # Independently check the complete primary
        # B2 gene vectors using direct row sums.

        for label in PRIMARY:

            direct = np.asarray(
                raw[
                    local["B2"].to_numpy() == label
                ].sum(axis=0, dtype=np.int64)
            ).ravel()

            np.testing.assert_array_equal(
                counts[group_lookup[("B2", label)]],
                direct
            )

        temporary = output.with_suffix(
            ".temporary.npz"
        )

        np.savez_compressed(
            temporary,
            counts=counts,
            profile_counts=sizes,
            gene_ids=gene_ids.astype(str),
            arms=groups["arm"].to_numpy(dtype=str),
            annotations=groups[
                "annotation"
            ].to_numpy(dtype=str)
        )

        temporary.replace(output)

        with np.load(
            output, allow_pickle=False
        ) as restored:

            np.testing.assert_array_equal(
                restored["counts"], counts
            )

            np.testing.assert_array_equal(
                restored["profile_counts"], sizes
            )

            require(
                restored["gene_ids"].tolist()
                    == gene_ids.tolist(),
                "Saved pseudobulk gene identities differ"
            )

        write(
            manifest,
            {
                "sample_accession": gsm,
                "configuration_sha256": config_sha,
                "raw_matrix_sha256": protected[raw_path],
                "metadata_sha256": protected[meta_path],
                "output_sha256": sha(output),
                "gene_conservation_verified": True,
                "primary_B2_direct_sums_verified": True,
                "S3_profiles": len(local),
                "S4_profiles": int(s4.sum()),
                "S3_expression_counts":
                    int(raw_s3.sum()),
                "S4_expression_counts":
                    int(raw_s4.sum()),
                "library_records": len(sizes)
            }
        )

        del raw, assignment, raw_s3, raw_s4
        gc.collect()

    require(
        counts.shape == (93, NG)
        and counts.dtype == np.int64
        and np.all(counts >= 0),
        "Saved pseudobulk dimensions invalid"
    )

    np.testing.assert_array_equal(
        sizes, expected_sizes
    )

    np.testing.assert_array_equal(
        counts.sum(axis=1), expected_counts
    )

    sample_count_totals.append({
        "sample_accession": gsm,
        "S3_profiles": len(local),
        "S4_profiles": int(s4.sum()),
        "S3_expression_counts":
            int(expected_totals.sum()),
        "S4_expression_counts":
            int(expected_totals[s4].sum())
    })

    print("S3 profiles:", len(local))
    print("S4 profiles:", int(s4.sum()))
    print("Pseudobulk library records:", len(sizes))
    print(
        "Nonempty libraries:",
        int((sizes > 0).sum())
    )

    print("PASS: Exact sample-level count conservation.")

    del counts, sizes, local, meta
    gc.collect()


print("\n===== 4. RECONCILE COMPLETE COHORT =====")

cohort = pd.DataFrame(
    sample_count_totals
)

require(
    cohort["S3_profiles"].sum() == N3
    and cohort["S4_profiles"].sum() == N4
    and cohort["S3_expression_counts"].sum()
        == 394153971
    and cohort["S4_expression_counts"].sum()
        == 318630951,
    "Cohort-wide count conservation failed"
)

save(
    cohort,
    RUN/"cohort_count_conservation.tsv"
)

print("PASS: 394,153,971 original S3 counts.")
print("PASS: 318,630,951 original S4 counts.")
print("PASS: All 14 sample aggregates verified.")


print("\n===== 5. PSEUDOBULK LIBRARY QUALITY CONTROL =====")

# Approximately 350 MB of int64 counts.
# Raw matrices have already been released.

cube = np.empty(
    (14, 93, NG),
    dtype=np.int64
)

qc_rows = []

for gsm in sample_names:

    sample_i = sample_lookup[gsm]

    path = (
        RUN/"sample_aggregates"/f"{gsm}.npz"
    )

    manifest = read(
        RUN/"sample_aggregates"/f"{gsm}.json"
    )

    require(
        manifest["output_sha256"] == sha(path),
        "Sample aggregate changed"
    )

    with np.load(
        path, allow_pickle=False
    ) as data:

        cube[sample_i] = data["counts"]

        sizes = data["profile_counts"]

    for row in groups.itertuples():

        i = int(row.group_index)

        values = cube[sample_i, i]

        total = int(values.sum())

        detected = int(
            np.count_nonzero(values)
        )

        n = int(sizes[i])

        require(
            (n == 0 and total == 0 and detected == 0)
            or (n > 0 and total > 0 and detected > 0),
            "Inconsistent empty-library status"
        )

        top10 = (
            np.partition(values, -10)[-10:].sum()
            if total > 0
            else 0
        )

        qc_rows.append({
            "sample_accession": gsm,
            "arm": row.arm,
            "annotation": row.annotation,
            "profiles": n,
            "library_size": total,
            "detected_genes": detected,
            "mean_counts_per_profile":
                total/n if n else np.nan,
            "top10_gene_count_fraction":
                float(top10/total) if total else np.nan,
            "zero_library": total == 0,
            "minimum_review_pass": bool(
                row.annotation != UNKNOWN
                and n >= MIN_PROFILES
                and total >= MIN_COUNTS
            )
        })

qc = pd.DataFrame(qc_rows)

qc = qc.merge(
    inventory,
    on="sample_accession",
    validate="many_to_one"
)

require(
    len(qc) == 1302,
    "Pseudobulk QC record count differs"
)

comparison = qc.merge(
    composition,
    on=[
        "arm", "sample_accession", "annotation"
    ],
    suffixes=("_new", "_previous"),
    validate="one_to_one"
)

np.testing.assert_array_equal(
    comparison["profiles_new"],
    comparison["profiles_previous"]
)

np.testing.assert_array_equal(
    comparison["library_size"],
    comparison["expression_counts"]
)

np.testing.assert_array_equal(
    comparison["minimum_review_pass"],
    comparison["previous_eligible"]
)

save(
    qc,
    RUN/"pseudobulk_library_QC.tsv"
)

print("Libraries:", len(qc))
print(
    "Nonempty libraries:",
    int((~qc["zero_library"]).sum())
)
print(
    "Empty libraries:",
    int(qc["zero_library"].sum())
)
print(
    "Libraries passing minimum review:",
    int(qc["minimum_review_pass"].sum())
)

print("PASS: All 1,302 libraries independently reconciled.")


print("\n===== 6. VERIFY ALL 85 POPULATION DESIGNS =====")

design_qc_rows = []
design_records = []
eligible_samples = {}

for design in designs.itertuples():

    arm = design.arm
    label = design.annotation

    local = qc[
        (qc["arm"] == arm)
        & (qc["annotation"] == label)
        & qc["disease_group"].isin(
            ["RA", "PsA"]
        )
    ].copy()

    previous = design_memberships[
        (design_memberships["arm"] == arm)
        & (design_memberships["annotation"] == label)
    ].copy()

    require(
        len(local) == len(previous) == 9,
        "Candidate design membership differs"
    )

    joined = local.merge(
        previous,
        on=["sample_accession", "disease_group"],
        suffixes=("_new", "_previous"),
        validate="one_to_one"
    )

    np.testing.assert_array_equal(
        joined["profiles_new"],
        joined["profiles_previous"]
    )

    np.testing.assert_array_equal(
        joined["library_size"],
        joined["expression_counts"]
    )

    np.testing.assert_array_equal(
        joined["minimum_review_pass"],
        joined["eligible"]
    )

    selected = local[
        local["minimum_review_pass"]
    ].sort_values("sample_accession")

    n_ra = int(
        (selected["disease_group"] == "RA").sum()
    )

    n_psa = int(
        (selected["disease_group"] == "PsA").sum()
    )

    n = len(selected)

    X = np.column_stack([
        np.ones(n),
        (selected["disease_group"] == "RA")
        .astype(int)
    ])

    rank = (
        int(np.linalg.matrix_rank(X))
        if n else 0
    )

    passes = (
        n_ra >= 3
        and n_psa >= 3
        and rank == 2
    )

    require(
        n_ra == design.eligible_RA_samples
        and n_psa == design.eligible_PsA_samples
        and rank == design.design_rank
        and n-rank == design.nominal_residual_df
        and passes == design.screen_pass,
        "Reconstructed statistical design differs"
    )

    design_id = f"{arm}__{label}"

    design_qc_rows.append({
        "design_id": design_id,
        "arm": arm,
        "annotation": label,
        "RA_samples": n_ra,
        "PsA_samples": n_psa,
        "design_rank": rank,
        "nominal_residual_df": n-rank,
        "minimum_sample_review_pass": passes,
        "primary_candidate":
            bool(design.primary_candidate),
        "formal_inference_approved": False
    })

    if not passes:
        continue

    names = selected[
        "sample_accession"
    ].tolist()

    eligible_samples[(arm, label)] = set(names)

    column_indices = [
        sample_lookup[gsm]
        for gsm in names
    ]

    group_i = group_lookup[(arm, label)]

    # R-ready orientation: genes x samples.

    matrix = cube[
        column_indices,
        group_i,
        :
    ].T.copy()

    require(
        matrix.shape == (NG, n)
        and np.all(matrix >= 0)
        and np.issubdtype(matrix.dtype, np.integer)
        and np.all(matrix.sum(axis=0) > 0),
        "Invalid eligible expression matrix"
    )

    np.testing.assert_array_equal(
        matrix.sum(axis=0),
        selected["library_size"]
    )

    folder = (
        RUN/"expression_designs"/design_id
    )

    folder.mkdir(exist_ok=True)

    frame = pd.DataFrame(
        matrix,
        columns=names
    )

    frame.insert(
        0, "gene_id", gene_ids
    )

    counts_path = (
        folder/"raw_counts.tsv.gz"
    )

    frame.to_csv(
        counts_path,
        sep="\t",
        index=False,
        compression={
            "method": "gzip",
            "compresslevel": 4,
            "mtime": 0
        }
    )

    sample_sheet = selected[[
        "sample_accession",
        "disease_group",
        "series",
        "profiles",
        "library_size",
        "detected_genes"
    ]].copy()

    sample_sheet["intercept"] = 1

    sample_sheet["RA_indicator"] = (
        sample_sheet["disease_group"] == "RA"
    ).astype(int)

    sample_sheet[
        "formal_inference_approved"
    ] = False

    save(
        sample_sheet,
        folder/"sample_metadata.tsv"
    )

    save(
        sample_sheet[[
            "sample_accession",
            "intercept",
            "RA_indicator"
        ]],
        folder/"design_matrix.tsv"
    )

    # Exact export round-trip verification.

    restored = table(counts_path)

    require(
        restored["gene_id"].tolist()
            == gene_ids.tolist()
        and restored.columns[1:].tolist()
            == names,
        "Exported gene or sample order differs"
    )

    np.testing.assert_array_equal(
        restored[names].to_numpy(dtype=np.int64),
        matrix
    )

    restored_metadata = table(
        folder/"sample_metadata.tsv"
    )

    require(
        restored_metadata["sample_accession"].tolist()
            == names,
        "Exported sample metadata order differs"
    )

    design_records.append({
        "design_id": design_id,
        "arm": arm,
        "annotation": label,
        "gene_features": NG,
        "sample_columns": n,
        "RA_samples": n_ra,
        "PsA_samples": n_psa,
        "nominal_residual_df": n-rank,
        "primary_candidate":
            bool(design.primary_candidate),
        "matrix_path": str(
            counts_path.relative_to(RUN)
        ),
        "matrix_sha256": sha(counts_path),
        "sample_metadata_path": str(
            (folder/"sample_metadata.tsv")
            .relative_to(RUN)
        ),
        "total_expression_counts":
            int(matrix.sum()),
        "genes_detected_in_any_sample":
            int((matrix.sum(axis=1) > 0).sum()),
        "genes_detected_in_all_samples":
            int((matrix > 0).all(axis=1).sum()),
        "minimum_library_size":
            int(matrix.sum(axis=0).min()),
        "maximum_library_size":
            int(matrix.sum(axis=0).max()),
        "export_verified": True,
        "formal_inference_approved": False
    })

    print(
        f"PASS: {design_id} | "
        f"{NG} genes | "
        f"{n_ra} RA + {n_psa} PsA"
    )

    del matrix, frame, restored
    gc.collect()

design_qc = pd.DataFrame(
    design_qc_rows
)

export_inventory = pd.DataFrame(
    design_records
)

require(
    len(design_qc) == 85
    and len(export_inventory) == 28
    and export_inventory[
        "primary_candidate"
    ].sum() == 3
    and export_inventory[
        "export_verified"
    ].all(),
    "Incomplete expression design export"
)

save(
    design_qc,
    RUN/"all_population_design_QC.tsv"
)

save(
    export_inventory,
    RUN/"expression_design_inventory.tsv"
)

print("PASS: All 28 eligible matrices exported.")


print("\n===== 7. MATCHED-SAMPLE SENSITIVITY REVIEW =====")

# Annotation changes can alter eligible samples.
# Record the common sample set across all seven
# broad-lineage arms for each primary lineage.

matched_rows = []
matched_memberships = []

sample_disease = inventory.set_index(
    "sample_accession"
)["disease_group"].to_dict()

for label in PRIMARY:

    sets = [
        eligible_samples[(arm, label)]
        for arm in ARMS[:-1]
    ]

    common = sorted(
        set.intersection(*sets)
    )

    n_ra = sum(
        sample_disease[gsm] == "RA"
        for gsm in common
    )

    n_psa = sum(
        sample_disease[gsm] == "PsA"
        for gsm in common
    )

    rank = (
        2 if n_ra and n_psa
        else 1 if common else 0
    )

    matched_rows.append({
        "annotation": label,
        "analytical_arms": 7,
        "common_RA_samples": n_ra,
        "common_PsA_samples": n_psa,
        "common_total_samples": len(common),
        "design_rank": rank,
        "nominal_residual_df":
            len(common)-rank,
        "minimum_sample_review_pass":
            n_ra >= 3 and n_psa >= 3,
        "sample_accessions":
            ";".join(common),
        "formal_inference_approved": False
    })

    for gsm in common:

        matched_memberships.append({
            "annotation": label,
            "sample_accession": gsm,
            "disease_group": sample_disease[gsm]
        })

matched = pd.DataFrame(matched_rows)

save(
    matched,
    RUN/"matched_sample_sensitivity_designs.tsv"
)

save(
    pd.DataFrame(matched_memberships),
    RUN/"matched_sample_sensitivity_memberships.tsv"
)

print(matched.to_string(index=False))

# Matrices already exported can be subset to
# these common samples during later modelling.

del cube
gc.collect()


print("\n===== 8. GENERATE PSEUDOBULK QC FIGURES =====")

primary_qc = qc[
    (qc["arm"] == "B2")
    & qc["annotation"].isin(PRIMARY)
].copy()

fig, ax = plt.subplots(
    figsize=(12, 7)
)

for lineage, frame in primary_qc.groupby(
    "annotation"
):

    ax.scatter(
        np.log10(1 + frame["profiles"]),
        np.log10(1 + frame["library_size"]),
        label=lineage,
        alpha=.8,
        s=45
    )

ax.set_xlabel(
    "log10(1 + candidate profiles)"
)

ax.set_ylabel(
    "log10(1 + raw library counts)"
)

ax.set_title(
    "Primary B2 pseudobulk library size"
)

ax.legend()

fig.tight_layout()

fig.savefig(
    RUN/"figures"/"primary_pseudobulk_library_QC.png",
    dpi=200
)

plt.close(fig)


matrix = qc[
    (qc["arm"] == "B2")
    & qc["annotation"].isin(PRIMARY)
].pivot(
    index="sample_accession",
    columns="annotation",
    values="detected_genes"
).reindex(columns=PRIMARY)

fig, ax = plt.subplots(
    figsize=(9, 8)
)

image = ax.imshow(
    matrix.to_numpy(),
    aspect="auto",
    cmap="viridis"
)

ax.set_xticks(
    range(len(matrix.columns)),
    matrix.columns,
    rotation=30,
    ha="right"
)

ax.set_yticks(
    range(len(matrix.index)),
    matrix.index
)

ax.set_title(
    "Detected genes in strict S4 pseudobulk libraries"
)

fig.colorbar(
    image, ax=ax,
    label="Genes with positive raw counts"
)

fig.tight_layout()

fig.savefig(
    RUN/"figures"/"pseudobulk_gene_detection_QC.png",
    dpi=200
)

plt.close(fig)

print("PASS: Two scientific QC figures generated.")


print("\n===== 9. FREEZE DOWNSTREAM STATISTICAL GATE =====")

updated_gate = {
    "status": "pseudobulk_constructed_inference_blocked",

    "raw_integer_pseudobulk_counts_constructed": True,
    "gene_count_conservation_verified": True,
    "sample_population_count_conservation_verified": True,
    "eligible_expression_designs": 28,
    "primary_candidate_designs": 3,

    "candidate_primary_arm": "B2",
    "candidate_primary_contrast": "RA_minus_PsA",

    "RA_PsA_documentary_patient_support": True,
    "clinical_donor_independence_verified": False,
    "clinical_covariates_verified": False,

    "HC_series_adjusted_contrasts_estimable": False,

    "gene_filtering_performed": False,
    "TMM_normalisation_performed": False,
    "formal_abundance_modelling_approved": False,
    "differential_expression_modelling_approved": False,
    "human_data_inference_approved": False,

    "next_required_review": [
        "Review pseudobulk library quality",
        "Approve documentary one-sample-per-patient assumption",
        "Approve exploratory analysis populations",
        "Freeze contrast and gene-testing families"
    ]
}

write(
    RUN/"statistical_design_gate.json",
    updated_gate
)


print("\n===== 10. FINAL RESEARCH INTEGRITY =====")

for path, digest in protected.items():

    require(
        sha(path) == digest,
        f"Protected input changed: {path}"
    )

guard()

write(
    RUN/"protected_input_checksums.json",
    {
        str(path.relative_to(ROOT)): digest
        for path, digest in protected.items()
    }
)

report = {
    "status":
        "real_synovial_pseudobulk_review_ready",

    "audit_utc":
        datetime.now(timezone.utc).isoformat(),

    "published_commit": HEAD,
    "milestone": 5,

    "analytical_arms": 8,
    "samples_processed": 14,

    "original_gene_features": NG,

    "S3_profiles": N3,
    "S4_profiles": N4,

    "S3_expression_counts_verified":
        int(cohort["S3_expression_counts"].sum()),

    "S4_expression_counts_verified":
        int(cohort["S4_expression_counts"].sum()),

    "pseudobulk_library_records": len(qc),

    "nonempty_pseudobulk_libraries":
        int((~qc["zero_library"]).sum()),

    "empty_pseudobulk_libraries":
        int(qc["zero_library"].sum()),

    "libraries_passing_minimum_review":
        int(qc["minimum_review_pass"].sum()),

    "sample_aggregate_files": 14,

    "population_designs_verified": len(design_qc),

    "eligible_expression_matrices":
        len(export_inventory),

    "primary_expression_matrices":
        int(
            export_inventory["primary_candidate"].sum()
        ),

    "matched_sample_sensitivity_designs":
        len(matched),

    "total_exported_sample_columns":
        int(export_inventory["sample_columns"].sum()),

    "all_expression_exports_verified": True,

    "gene_level_count_conservation_verified": True,
    "raw_integer_counts_preserved": True,
    "unresolved_libraries_preserved": True,
    "unresolved_used_for_differential_expression": False,

    "raw_pseudobulk_counts_constructed": True,
    "gene_filtering_performed": False,
    "normalisation_performed": False,
    "differential_abundance_performed": False,
    "differential_expression_performed": False,

    "clinical_donor_independence_verified": False,
    "human_data_inference_approved": False,
    "human_data_uploaded_to_github": False,

    "scientific_figures_generated": 2,
    "protected_input_files": len(protected),

    "repository_unchanged": True,
    "git_commit_performed": False,
    "github_push_performed": False,

    "elapsed_seconds":
        round(time.monotonic()-started, 3),

    "output_checksums": {
        str(path.relative_to(RUN)): sha(path)
        for path in sorted(RUN.rglob("*"))
        if path.is_file()
        and path != RUN/"validation.json"
        and path.name != "execution.log"
        and "matplotlib_cache"
            not in path.relative_to(RUN).parts
    }
}

write(
    RUN/"validation.json",
    report
)

print("\n===== PRIMARY EXPRESSION DESIGN INVENTORY =====")

print(
    export_inventory[
        export_inventory["primary_candidate"]
    ][[
        "design_id",
        "gene_features",
        "RA_samples",
        "PsA_samples",
        "nominal_residual_df",
        "minimum_library_size",
        "maximum_library_size",
        "genes_detected_in_all_samples"
    ]].to_string(index=False)
)

print("\n===== FINAL PSEUDOBULK SUMMARY =====")

print(json.dumps({
    key: value
    for key, value in report.items()
    if key != "output_checksums"
}, indent=2))

print("\nCheckpoint:", RUN)

print("================================================")
print("COMPLETE CODE 18N PASSED")
print("ALL EIGHT ANALYTICAL ARMS AGGREGATED")
print("ALL 1,302 PSEUDOBULK LIBRARIES VERIFIED")
print("ALL 28 ELIGIBLE EXPRESSION MATRICES EXPORTED")
print("ORIGINAL INTEGER EXPRESSION COUNTS PRESERVED")
print("NO FORMAL STATISTICAL INFERENCE PERFORMED")
print("READY FOR CODE 18O")
print("================================================")

