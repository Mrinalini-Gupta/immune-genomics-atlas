
import json
import platform
import resource
import sys
import time

from pathlib import Path
from collections import Counter

import anndata as ad
import numpy as np
import pandas as pd

from scipy import sparse

CLEAN = Path(sys.argv[1])
RUN = Path(sys.argv[2])
PREFIX = Path(sys.argv[3])

START = time.perf_counter()

SEED = 180402

rng = np.random.default_rng(SEED)


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


require(
    Path(sys.prefix).resolve() == PREFIX.resolve(),
    "Unexpected Python environment"
)

require(
    platform.machine() == "arm64",
    "Unexpected host architecture"
)


print("\n===== CHALLENGE A: LOAD VALIDATED CLEAN COUNTS =====")

adata = ad.read_h5ad(
    CLEAN / "synthetic_clean.h5ad"
)

truth = pd.read_csv(
    CLEAN / "cell_ground_truth.tsv",
    sep="\t",
    keep_default_na=False
)

X = adata.X

require(
    sparse.isspmatrix_csr(X)
    and X.dtype == np.int32
    and X.shape == (9000, 3000),
    "Unexpected clean sparse count matrix"
)

require(
    X.has_canonical_format
    and np.all(X.data > 0),
    "Invalid clean count matrix"
)

require(
    int(X.sum(dtype=np.int64)) == 6842328,
    "Original count total differs"
)

require(
    truth["cell_id"].tolist()
    == adata.obs_names.tolist(),
    "Ground-truth cell ordering differs"
)

require(
    truth["donor_id"].tolist()
    == adata.obs["donor_id"].astype(str).tolist(),
    "Ground-truth donor assignments differ"
)

require(
    not truth["true_doublet"].astype(str)
        .str.lower().eq("true").any(),
    "Unexpected doublets in clean cohort"
)

require(
    not truth["artificial_low_quality"].astype(str)
        .str.lower().eq("true").any(),
    "Unexpected low-quality cells in clean cohort"
)

types = truth["true_cell_type"].to_numpy(dtype=str)

donors = adata.obs["donor_id"].astype(str).to_numpy()

donor_ids = sorted(set(donors))

require(
    len(donor_ids) == 18,
    "Unexpected donor count"
)

mt_indices = np.flatnonzero(
    adata.var["mt"].to_numpy(dtype=bool)
)

require(
    len(mt_indices) == 20,
    "Unexpected mitochondrial gene inventory"
)

original_ids = adata.obs_names.to_numpy(dtype=str)

n_cells, n_genes = X.shape

print("PASS: Original 9,000-cell sparse cohort loaded.")
print("PASS: Ground-truth alignment verified.")


print("\n===== CHALLENGE B: ALLOCATE QC ABNORMALITIES =====")

classes = np.full(
    n_cells,
    "clean_singlet",
    dtype=object
)

retention = np.full(n_cells, np.nan)

mt_target = np.full(n_cells, np.nan)

mt_added = np.zeros(n_cells, dtype=np.int64)

pairs = []

for donor in donor_ids:

    members = np.flatnonzero(donors == donor)

    require(
        len(members) == 500,
        "Unexpected clean donor size"
    )

    selected = rng.choice(
        members,
        size=25,
        replace=False
    )

    low_depth = selected[:15]
    high_mt = selected[15:]

    classes[low_depth] = "low_depth"
    classes[high_mt] = "high_mitochondrial"

    retention[low_depth] = rng.uniform(
        0.15, 0.30, size=15
    )

    mt_target[high_mt] = rng.uniform(
        0.15, 0.30, size=10
    )

    # Doublet parents are clean cells from the
    # same donor. A parent may be used only once.

    pool = sorted(
        set(members.tolist()) - set(selected.tolist())
    )

    for kind, number in [
        ("heterotypic_doublet", 20),
        ("homotypic_doublet", 10)
    ]:

        for _ in range(number):

            available = np.asarray(
                pool, dtype=np.int64
            )

            available_types = types[available]

            type_counts = Counter(available_types)

            if kind == "homotypic_doublet":

                eligible = available[
                    np.asarray([
                        type_counts[t] >= 2
                        for t in available_types
                    ])
                ]

            else:

                eligible = available[
                    np.asarray([
                        type_counts[t] < len(available)
                        for t in available_types
                    ])
                ]

            require(
                len(eligible) > 0,
                "Cannot construct requested doublet"
            )

            a = int(rng.choice(eligible))

            if kind == "homotypic_doublet":

                candidates = available[
                    (available != a)
                    & (available_types == types[a])
                ]

            else:

                candidates = available[
                    available_types != types[a]
                ]

            require(
                len(candidates) > 0,
                "No eligible second doublet parent"
            )

            b = int(rng.choice(candidates))

            pool.remove(a)
            pool.remove(b)

            pairs.append({
                "parent_a": a,
                "parent_b": b,
                "donor": donor,
                "class": kind
            })

    print(
        donor,
        "| Low depth: 15",
        "| High mitochondrial: 10",
        "| Heterotypic: 20",
        "| Homotypic: 10"
    )


require(
    Counter(classes) == {
        "clean_singlet": 8550,
        "low_depth": 270,
        "high_mitochondrial": 180
    },
    "Unexpected singlet class allocation"
)

require(
    len(pairs) == 540,
    "Unexpected doublet allocation"
)

all_parents = [
    item[key]
    for item in pairs
    for key in ["parent_a", "parent_b"]
]

require(
    len(set(all_parents)) == 1080,
    "Doublet parent reuse detected"
)

require(
    all(
        classes[parent] == "clean_singlet"
        for parent in all_parents
    ),
    "Abnormal singlets used as doublet parents"
)

print("PASS: Balanced QC challenge allocated.")
print("PASS: All doublet parents are distinct clean cells.")


print("\n===== CHALLENGE C: SIMULATE LOW-DEPTH CELLS =====")

modified = X.copy()

low_idx = np.flatnonzero(
    classes == "low_depth"
)

for i in low_idx:

    start = modified.indptr[i]
    stop = modified.indptr[i + 1]

    modified.data[start:stop] = rng.binomial(
        modified.data[start:stop],
        retention[i]
    ).astype(np.int32)

modified.eliminate_zeros()

before_total = np.asarray(
    X.sum(axis=1, dtype=np.int64)
).ravel()

after_thinning = np.asarray(
    modified.sum(axis=1, dtype=np.int64)
).ravel()

require(
    np.all(after_thinning[low_idx] > 0),
    "Unexpected empty low-depth cell"
)

require(
    np.all(
        after_thinning[low_idx]
        < before_total[low_idx]
    ),
    "Low-depth simulation did not reduce counts"
)

thinning_delta = (
    X[low_idx] - modified[low_idx]
).tocsr()

require(
    np.all(thinning_delta.data >= 0),
    "Thinning increased an expression count"
)

removed_counts = int(
    thinning_delta.sum(dtype=np.int64)
)

print("Low-depth cells generated:", len(low_idx))
print("Expression counts removed:", removed_counts)
print("PASS: Binomial thinning validated.")


print("\n===== CHALLENGE D: SIMULATE MITOCHONDRIAL ENRICHMENT =====")

high_mt_idx = np.flatnonzero(
    classes == "high_mitochondrial"
)

original_mt = np.asarray(
    X[:, mt_indices].sum(
        axis=1, dtype=np.int64
    )
).ravel()

row_entries = []
col_entries = []
values = []

for i in high_mt_idx:

    total = int(before_total[i])
    mito = int(original_mt[i])
    target = float(mt_target[i])

    additional = int(np.ceil(
        (target * total - mito)
        / (1.0 - target)
    ))

    require(
        additional > 0,
        "Unexpected mitochondrial target"
    )

    allocation = rng.multinomial(
        additional,
        np.full(
            len(mt_indices),
            1.0 / len(mt_indices)
        )
    )

    for gene, count in zip(
        mt_indices, allocation
    ):

        if count > 0:

            row_entries.append(int(i))
            col_entries.append(int(gene))
            values.append(int(count))

    mt_added[i] = additional

addition = sparse.csr_matrix(
    (
        np.asarray(values, dtype=np.int32),
        (row_entries, col_entries)
    ),
    shape=X.shape
)

modified = (modified + addition).tocsr()

modified.sum_duplicates()
modified.sort_indices()
modified.eliminate_zeros()

modified_total = np.asarray(
    modified.sum(axis=1, dtype=np.int64)
).ravel()

modified_mt = np.asarray(
    modified[:, mt_indices].sum(
        axis=1, dtype=np.int64
    )
).ravel()

achieved_mt = modified_mt / modified_total

require(
    np.all(
        achieved_mt[high_mt_idx]
        >= mt_target[high_mt_idx] - 1e-12
    ),
    "Mitochondrial target not achieved"
)

non_mt = np.flatnonzero(
    ~adata.var["mt"].to_numpy(dtype=bool)
)

require(
    (
        modified[high_mt_idx][:, non_mt]
        != X[high_mt_idx][:, non_mt]
    ).nnz == 0,
    "Mitochondrial enrichment changed nuclear genes"
)

require(
    np.array_equal(
        modified_total[high_mt_idx]
        - before_total[high_mt_idx],
        mt_added[high_mt_idx]
    ),
    "Mitochondrial count accounting differs"
)

added_counts = int(mt_added.sum())

print(
    "Mitochondrial-enriched cells:",
    len(high_mt_idx)
)

print(
    "Additional mitochondrial counts:",
    added_counts
)

print(
    "Achieved mitochondrial percentage range:",
    round(
        100 * achieved_mt[high_mt_idx].min(), 3
    ),
    "to",
    round(
        100 * achieved_mt[high_mt_idx].max(), 3
    )
)

print("PASS: Mitochondrial enrichment validated.")


print("\n===== CHALLENGE E: GENERATE ARTIFICIAL DOUBLETS =====")

parents_a = np.asarray([
    item["parent_a"]
    for item in pairs
])

parents_b = np.asarray([
    item["parent_b"]
    for item in pairs
])

doublets = (
    X[parents_a] + X[parents_b]
).tocsr()

doublets.sum_duplicates()
doublets.sort_indices()
doublets.eliminate_zeros()

require(
    doublets.shape == (540, 3000),
    "Unexpected doublet matrix dimensions"
)

require(
    np.array_equal(
        donors[parents_a],
        donors[parents_b]
    ),
    "Cross-donor doublet detected"
)

doublet_labels = np.asarray([
    item["class"]
    for item in pairs
])

same_type = (
    types[parents_a] == types[parents_b]
)

require(
    np.array_equal(
        same_type,
        doublet_labels == "homotypic_doublet"
    ),
    "Doublet type does not match parent cell types"
)

doublet_totals = np.asarray(
    doublets.sum(axis=1, dtype=np.int64)
).ravel()

require(
    np.array_equal(
        doublet_totals,
        before_total[parents_a]
        + before_total[parents_b]
    ),
    "Doublet count totals differ from parent sums"
)

# Independently check every generated doublet row.

for j, (a, b) in enumerate(
    zip(parents_a, parents_b)
):

    require(
        (doublets[j] != X[a] + X[b]).nnz == 0,
        "Doublet gene-level count mismatch"
    )

doublet_count_total = int(
    doublet_totals.sum(dtype=np.int64)
)

print("Heterotypic doublets:", int((~same_type).sum()))
print("Homotypic doublets:", int(same_type.sum()))
print("Doublet expression counts:", doublet_count_total)
print("PASS: Every doublet matches its parent count sum.")


print("\n===== CHALLENGE F: VERIFY UNMODIFIED CELLS =====")

clean_idx = np.flatnonzero(
    classes == "clean_singlet"
)

require(
    (modified[clean_idx] != X[clean_idx]).nnz == 0,
    "Unmodified singlet counts changed"
)

require(
    len(clean_idx) == 8550,
    "Unexpected clean singlet count"
)

print("PASS: All 8,550 unmodified singlets preserved.")


print("\n===== CHALLENGE G: ASSEMBLE BLINDED ANALYTICAL OBJECT =====")

combined = sparse.vstack(
    [modified, doublets],
    format="csr",
    dtype=np.int32
)

combined.sum_duplicates()
combined.sort_indices()
combined.eliminate_zeros()

require(
    combined.shape == (9540, 3000)
    and np.all(combined.data > 0),
    "Invalid combined sparse expression matrix"
)

require(
    combined.dtype == np.int32,
    "Combined counts lost integer dtype"
)

expected_total = (
    6842328
    - removed_counts
    + added_counts
    + doublet_count_total
)

require(
    int(combined.sum(dtype=np.int64))
    == expected_total,
    "Combined expression count accounting failed"
)

parent_metadata = adata.obs.iloc[
    parents_a
].copy()

obs = pd.concat(
    [
        adata.obs.copy(),
        parent_metadata
    ],
    ignore_index=True
)

truth_rows = []

for i in range(n_cells):

    truth_rows.append({
        "source_cell_id": original_ids[i],
        "donor_id": donors[i],
        "true_cell_type": types[i],
        "qc_class": classes[i],
        "true_doublet": False,
        "artificial_low_quality":
            classes[i] != "clean_singlet",
        "parent_a": "",
        "parent_b": "",
        "parent_a_cell_type": "",
        "parent_b_cell_type": "",
        "retention_probability": (
            float(retention[i])
            if np.isfinite(retention[i])
            else ""
        ),
        "target_mitochondrial_fraction": (
            float(mt_target[i])
            if np.isfinite(mt_target[i])
            else ""
        ),
        "added_mitochondrial_counts":
            int(mt_added[i])
    })

for item in pairs:

    a = item["parent_a"]
    b = item["parent_b"]

    truth_rows.append({
        "source_cell_id": "",
        "donor_id": item["donor"],
        "true_cell_type": "Doublet",
        "qc_class": item["class"],
        "true_doublet": True,
        "artificial_low_quality": False,
        "parent_a": original_ids[a],
        "parent_b": original_ids[b],
        "parent_a_cell_type": types[a],
        "parent_b_cell_type": types[b],
        "retention_probability": "",
        "target_mitochondrial_fraction": "",
        "added_mitochondrial_counts": 0
    })

challenge_truth = pd.DataFrame(truth_rows)

# Randomise row order and assign neutral identifiers.
# Identifiers must not encode the QC class.

permutation = rng.permutation(9540)

combined = combined[permutation].tocsr()

obs = obs.iloc[
    permutation
].reset_index(drop=True)

challenge_truth = challenge_truth.iloc[
    permutation
].reset_index(drop=True)

neutral_ids = [
    f"SYN_DROPLET_{i + 1:06d}"
    for i in range(9540)
]

obs.index = pd.Index(
    neutral_ids,
    name="cell_id"
)

challenge_truth.insert(
    0, "cell_id", neutral_ids
)

for field in [
    "donor_id",
    "disease_group",
    "technical_batch"
]:

    obs[field] = pd.Categorical(obs[field])

challenge = ad.AnnData(
    X=combined,
    obs=obs,
    var=adata.var.copy()
)

challenge.uns["synthetic_data"] = True
challenge.uns["challenge_seed"] = SEED

require(
    set(challenge.obs.columns) == {
        "donor_id",
        "disease_group",
        "technical_batch"
    },
    "Ground-truth labels leaked into analysis metadata"
)

require(
    set(challenge.var.columns) == {"mt"},
    "Ground-truth gene labels leaked into analysis metadata"
)

require(
    challenge.obs_names.is_unique
    and challenge.var_names.is_unique,
    "Duplicate analytical identifiers"
)

require(
    challenge_truth["cell_id"].tolist()
    == challenge.obs_names.tolist(),
    "Challenge ground truth not aligned"
)

require(
    challenge_truth["donor_id"].tolist()
    == challenge.obs["donor_id"].astype(str).tolist(),
    "Challenge donor identities differ"
)

print("PASS: Neutral droplet identifiers assigned.")
print("PASS: Cell-type and QC truth remain separate.")
print("PASS: Combined count accounting verified.")


print("\n===== CHALLENGE H: VALIDATE PER-DONOR DESIGN =====")

expected_classes = {
    "clean_singlet": 475,
    "low_depth": 15,
    "high_mitochondrial": 10,
    "heterotypic_doublet": 20,
    "homotypic_doublet": 10
}

design = pd.crosstab(
    challenge_truth["donor_id"],
    challenge_truth["qc_class"]
)

require(
    design.shape == (18, 5),
    "Unexpected challenge design dimensions"
)

for name, expected in expected_classes.items():

    require(
        (design[name] == expected).all(),
        f"Incorrect donor-level allocation: {name}"
    )

require(
    (
        challenge.obs.groupby(
            "donor_id",
            observed=True
        ).size() == 530
    ).all(),
    "Incorrect droplet count per donor"
)

group_counts = challenge.obs.groupby(
    "disease_group",
    observed=True
).size()

require(
    (group_counts == 3180).all(),
    "Disease-group allocation differs"
)

print(design.to_string())

print("PASS: All eighteen donors have 530 droplets.")
print("PASS: QC challenge is balanced across disease groups.")


print("\n===== CHALLENGE I: SAVE EXPRESSION AND TRUTH SEPARATELY =====")

challenge.write_h5ad(
    RUN / "synthetic_challenge.h5ad",
    compression="gzip"
)

challenge_truth.to_csv(
    RUN / "challenge_ground_truth.tsv",
    sep="\t",
    index=False
)

design.to_csv(
    RUN / "challenge_design.tsv",
    sep="\t"
)

specification = {
    "synthetic_only": True,
    "seed": SEED,
    "original_singlets": 9000,
    "modified_existing_singlets": 450,
    "unmodified_singlets": 8550,
    "low_depth_per_donor": 15,
    "low_depth_retention_range": [0.15, 0.30],
    "high_mitochondrial_per_donor": 10,
    "mitochondrial_target_range": [0.15, 0.30],
    "heterotypic_doublets_per_donor": 20,
    "homotypic_doublets_per_donor": 10,
    "doublets_generated_by_raw_count_sum": True,
    "doublet_parents_from_same_donor": True,
    "doublet_parent_reuse_allowed": False,
    "doublet_parents_retained_as_singlets": True,
    "neutral_identifiers": True,
    "row_order_randomised": True,
    "ground_truth_in_analysis_object": False,
    "qc_thresholds_optimised_against_truth": False,
    "real_data_used": False
}

(RUN / "challenge_specification.json").write_text(
    json.dumps(specification, indent=2) + "\n"
)


print("\n===== CHALLENGE J: INDEPENDENT FILE READ-BACK =====")

restored = ad.read_h5ad(
    RUN / "synthetic_challenge.h5ad"
)

require(
    sparse.isspmatrix_csr(restored.X)
    and restored.X.dtype == np.int32,
    "Sparse integer count representation lost"
)

require(
    restored.shape == (9540, 3000),
    "Persisted matrix dimensions differ"
)

require(
    restored.obs_names.equals(challenge.obs_names)
    and restored.var_names.equals(challenge.var_names),
    "Persisted cell or gene identifiers differ"
)

require(
    (restored.X != combined).nnz == 0,
    "Persisted count matrix differs"
)

restored_truth = pd.read_csv(
    RUN / "challenge_ground_truth.tsv",
    sep="\t",
    keep_default_na=False
)

require(
    restored_truth["cell_id"].tolist()
    == restored.obs_names.tolist(),
    "Persisted ground truth not aligned"
)

require(
    restored_truth["qc_class"].tolist()
    == challenge_truth["qc_class"].tolist(),
    "Persisted QC classes differ"
)

require(
    set(restored.obs.columns)
    == {"donor_id", "disease_group", "technical_batch"},
    "Ground-truth metadata leaked after serialisation"
)

print("PASS: Exact sparse H5AD round-trip.")
print("PASS: Separate ground-truth alignment verified.")


print("\n===== CHALLENGE K: DESCRIPTIVE QC BENCHMARK =====")

totals = np.asarray(
    restored.X.sum(axis=1, dtype=np.int64)
).ravel()

detected = restored.X.getnnz(axis=1)

mito = np.asarray(
    restored.X[:, mt_indices].sum(
        axis=1,
        dtype=np.int64
    )
).ravel()

mt_percent = 100 * mito / totals

summary_by_class = {}

for name in expected_classes:

    selected = (
        restored_truth["qc_class"].to_numpy()
        == name
    )

    summary_by_class[name] = {
        "droplets": int(selected.sum()),
        "median_total_counts":
            float(np.median(totals[selected])),
        "median_detected_genes":
            float(np.median(detected[selected])),
        "median_mitochondrial_percent":
            float(np.median(mt_percent[selected])),
        "minimum_total_counts":
            int(totals[selected].min()),
        "maximum_total_counts":
            int(totals[selected].max())
    }

    print(
        name,
        "|",
        json.dumps(summary_by_class[name])
    )

require(
    int(totals.sum(dtype=np.int64))
    == expected_total,
    "Persisted count accounting differs"
)

require(
    np.all(totals > 0),
    "Unexpected zero-count droplet"
)

report = {
    "status": "synthetic_qc_challenge_generation_passed",
    "seed": SEED,
    "synthetic_only": True,
    "droplets": 9540,
    "genes": 3000,
    "donors": 18,
    "droplets_per_donor": 530,
    "clean_singlets": 8550,
    "low_depth_singlets": 270,
    "high_mitochondrial_singlets": 180,
    "heterotypic_doublets": 360,
    "homotypic_doublets": 180,
    "total_doublets": 540,
    "doublet_fraction": 540 / 9540,
    "total_abnormal_droplets": 990,
    "abnormal_fraction": 990 / 9540,
    "original_count_total": 6842328,
    "counts_removed_by_thinning": removed_counts,
    "mitochondrial_counts_added": added_counts,
    "doublet_counts_added": doublet_count_total,
    "final_count_total": expected_total,
    "count_accounting_verified": True,
    "unmodified_singlet_counts_preserved": True,
    "all_doublet_parent_sums_verified": True,
    "doublet_parent_reuse_detected": False,
    "balanced_donor_design_verified": True,
    "exact_sparse_roundtrip": True,
    "ground_truth_separated": True,
    "neutral_cell_identifiers": True,
    "summary_by_qc_class": summary_by_class,
    "matrix_nonzero_entries": int(restored.X.nnz),
    "matrix_density": float(
        restored.X.nnz / (9540 * 3000)
    ),
    "sparse_matrix_mib": round(
        (
            restored.X.data.nbytes
            + restored.X.indices.nbytes
            + restored.X.indptr.nbytes
        ) / 1024**2,
        3
    ),
    "peak_process_rss_mib": round(
        resource.getrusage(
            resource.RUSAGE_SELF
        ).ru_maxrss / 1024**2,
        2
    ),
    "elapsed_seconds": round(
        time.perf_counter() - START, 3
    ),
    "qc_filtering_performed": False,
    "doublet_detection_performed": False,
    "qc_accuracy_established": False,
    "real_biological_data_used": False
}

(RUN / "challenge_results.json").write_text(
    json.dumps(report, indent=2, allow_nan=False) + "\n"
)

print("\n===== SYNTHETIC QC CHALLENGE RESULTS =====")

print(json.dumps(report, indent=2))

print("PASS: Synthetic QC challenge generation completed.")
