import gc
import hashlib
import json
import shutil
import subprocess
import sys
import time

from datetime import datetime, timezone
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt


ROOT = Path.cwd().resolve()

QC, SCRUB, DBL, RUN = [
    Path(p).resolve() for p in sys.argv[1:5]
]

HEAD = "d5ea58003751d3cc5bc9e145f0b1cdbd21d5f122"

NG = 33538
NQ1 = 214339
NS3 = 190846
NS4 = 127173
NHVG = 2000
TARGET = 10000.0
BLOCK = 512

started = time.monotonic()
protected = {}

sc.settings.n_jobs = 1
sc.settings.verbosity = 2


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(4194304), b""):
            h.update(block)
    return h.hexdigest()


def read(path):
    return json.loads(Path(path).read_text())


def write(path, obj):
    Path(path).write_text(
        json.dumps(
            obj,
            indent=2,
            sort_keys=True,
            allow_nan=False
        ) + "\n"
    )


def table(path):
    return pd.read_csv(
        path,
        sep="\t",
        dtype=str,
        keep_default_na=False
    )


def save_table(frame, path):
    frame.to_csv(path, sep="\t", index=False)


def git(*args):
    return subprocess.check_output(
        ["git", *args], text=True
    ).strip()


def guard():
    require(
        git("branch", "--show-current") == "main"
        and git("rev-parse", "HEAD") == HEAD
        and git("rev-parse", "origin/main") == HEAD
        and not git("status", "--porcelain"),
        "Repository state changed"
    )


def verified(folder, evidence, relative):
    path = folder / relative
    expected = evidence["output_checksums"][relative]

    require(
        path.is_file()
        and path.resolve() == path
        and path.is_relative_to(folder)
        and sha(path) == expected,
        f"Protected input differs: {path}"
    )

    protected[path] = expected
    return path


def row_totals(x):
    return np.asarray(
        x.sum(axis=1, dtype=np.int64)
    ).ravel()


def same_sparse(a, b):
    return (
        a.shape == b.shape
        and np.array_equal(a.indptr, b.indptr)
        and np.array_equal(a.indices, b.indices)
        and np.array_equal(a.data, b.data)
    )


guard()

require(
    RUN.is_relative_to(ROOT / "scratch")
    and not (RUN / "validation.json").exists(),
    "Invalid output checkpoint"
)

require(
    shutil.disk_usage(RUN).free >= 8 * 1024**3,
    "At least 8 GiB free disk space required"
)

print("\n===== 1. VERIFY PREPROCESSING CHECKPOINTS =====")

q = read(QC / "validation.json")
s = read(SCRUB / "validation.json")
d = read(DBL / "validation.json")

require(
    q["status"] == "real_synovial_cellular_qc_review_ready"
    and q["Q1_retained_candidates"] == NQ1
    and q["Q1_retained_expression_counts"] == 496084862,
    "QC checkpoint differs"
)

require(
    s["status"] == "real_synovial_doublet_detection_review_ready"
    and s["D1_predicted_doublets"] == 2321
    and s["D1_unresolved"] == 0,
    "Scrublet checkpoint differs"
)

require(
    d["status"] == "real_synovial_doublet_method_comparison_ready"
    and d["samples_processed"] == 14
    and d["Q1_candidates"] == NQ1
    and d["scDblFinder_doublets"] == 22857
    and d["either_doublet"] == 23493
    and d["both_candidate_singlets"] == NS3
    and d["both_Q6_candidate_singlets"] == NS4
    and not d["final_singlet_set_approved"],
    "Doublet comparison checkpoint differs"
)

for folder, evidence in [(QC, q), (SCRUB, s), (DBL, d)]:
    require(
        evidence["published_commit"] == HEAD,
        "Source checkpoint commit differs"
    )
    path = folder / "validation.json"
    protected[path] = sha(path)

samples = table(
    verified(QC, q, "Q1_sparse_matrix_inventory.tsv")
)

genes_path = verified(
    QC, q, "common_gene_inventory.tsv"
)

genes = table(genes_path)

comparison = table(
    verified(DBL, d, "cohort_method_comparison.tsv")
).set_index("sample_accession")

require(
    len(samples) == 14
    and samples["sample_accession"].is_unique
    and comparison.index.is_unique
    and len(genes) == NG
    and genes["original_feature_id"].is_unique
    and genes["candidate_common_row"].astype(int).tolist()
        == list(range(1, NG + 1)),
    "Source sample or feature inventory differs"
)

require(
    set(samples["sample_accession"]) == set(comparison.index),
    "Sample accessions differ"
)

gene_ids = genes["original_feature_id"].to_numpy()
gene_symbols = genes["candidate_gene_label"].to_numpy()

mt = (
    genes["putative_mitochondrial_symbol"]
    .astype(int).to_numpy() == 1
)

require(mt.sum() == 13, "MT-prefix inventory differs")

shutil.copy2(
    genes_path, RUN / "common_gene_inventory.tsv"
)

print("PASS: Three completed preprocessing checkpoints.")
print("PASS: 190,846 S3 candidate singlets.")
print("PASS: 127,173 S4 sensitivity candidates.")
print("PASS: All 33,538 source gene features.")


print("\n===== 2. FREEZE ATLAS CONFIGURATION =====")

configuration = {
    "primary_population": "S3",
    "sensitivity_population": "S4",
    "normalisation_target": TARGET,
    "transformation": "natural_log1p",
    "normalise_before_feature_selection": True,
    "HVG_flavor": "seurat",
    "HVG_top_per_sample": NHVG,
    "common_HVG_count": NHVG,
    "minimum_feature_prevalence_per_sample": 3,
    "minimum_valid_sample_support": 2,
    "HVG_ranking": [
        "descending_number_of_sample_top_lists",
        "ascending_mean_percentile_rank",
        "ascending_original_feature_row"
    ],
    "missing_sample_rank": 1.0,
    "exclude_MT_prefix_from_HVG": True,
    "normalised_dtype": "float32",
    "count_dtype": "int32",
    "sample_weighting": "equal_in_HVG_ranking",
    "combined_atlas_contains_only_HVG": True,
    "all_gene_counts_preserved_sample_wise": True,
    "batch_correction_performed": False,
    "ambient_RNA_correction_performed": False,
    "final_biological_cell_set_approved": False,
    "human_data_inference_approved": False,
    "scanpy_version": sc.__version__,
    "program_sha256": sha(Path(__file__))
}

write(RUN / "atlas_configuration.json", configuration)


def normalise_log(raw):
    """Normalise complete libraries without dense conversion."""

    totals = row_totals(raw)

    require(
        np.all(totals > 0),
        "Zero expression library"
    )

    norm = raw.astype(np.float32, copy=True)

    factors = (
        TARGET / totals
    ).astype(np.float32)

    maximum_error = 0.0

    for start in range(0, raw.shape[0], BLOCK):

        end = min(start + BLOCK, raw.shape[0])

        left = raw.indptr[start]
        right = raw.indptr[end]

        repeats = np.diff(
            raw.indptr[start:end + 1]
        )

        norm.data[left:right] *= np.repeat(
            factors[start:end], repeats
        )

        # Check normalisation before log transform.

        sums = np.add.reduceat(
            norm.data[left:right],
            raw.indptr[start:end] - left,
            dtype=np.float64
        )

        maximum_error = max(
            maximum_error,
            float(np.max(np.abs(sums - TARGET)))
        )

        np.log1p(
            norm.data[left:right],
            out=norm.data[left:right]
        )

    require(
        maximum_error <= 0.02,
        "Library-size normalisation differs from target"
    )

    require(
        np.all(np.isfinite(norm.data))
        and np.all(norm.data > 0)
        and np.array_equal(raw.indices, norm.indices)
        and np.array_equal(raw.indptr, norm.indptr),
        "Invalid normalised sparse representation"
    )

    return norm, maximum_error


def verify_saved_matrix(path, expected):
    restored = sparse.load_npz(path)

    require(
        restored.format == "csr"
        and restored.has_canonical_format
        and restored.dtype == expected.dtype
        and same_sparse(restored, expected),
        f"Saved matrix verification failed: {path}"
    )

    del restored


# Small numerical test using artificial counts.

fixture = sparse.csr_matrix(
    [[1, 2, 0], [0, 4, 6]],
    dtype=np.int32
)

fixture_norm, _ = normalise_log(fixture)

reference = np.log1p(
    10000.0 * fixture.toarray()
    / np.array([[3], [10]])
)

np.testing.assert_allclose(
    fixture_norm.toarray(),
    reference,
    rtol=1e-6,
    atol=1e-6
)

print("PASS: Sparse normalisation reference test.")


print("\n===== 3. BUILD SAMPLE-WISE S3 MATRICES =====")

sample_summaries = []
population_rows = []
rank_profiles = []
top_profiles = []
valid_profiles = []
sample_names = []

total_q1 = 0
total_q1_counts = 0
total_s3 = 0
total_s4 = 0

for number, (_, sample) in enumerate(
    samples.iterrows(), 1
):

    gsm = sample["sample_accession"]
    group = sample["disease_group"]

    print("\n" + "=" * 48)
    print(f"SAMPLE {number}/14: {gsm} | {group}")
    print("=" * 48)

    folder = RUN / "samples" / gsm
    folder.mkdir(mode=0o700)

    matrix_path = verified(
        QC, q, sample["matrix_file"]
    )

    original_path = verified(
        QC, q, sample["membership_file"]
    )

    scrub_path = verified(
        SCRUB, s,
        f"samples/{gsm}/doublet_membership.tsv"
    )

    comparison_path = verified(
        DBL, d,
        f"{gsm}_method_membership.tsv"
    )

    scdbl_path = verified(
        DBL, d,
        f"samples/{gsm}/scDblFinder_scores.tsv"
    )

    original = table(original_path)

    original = original[
        original["Q1_primary"] == "1"
    ].copy()

    original["_order"] = original[
        "Q1_matrix_column"
    ].astype(int)

    original = original.sort_values(
        "_order"
    ).drop(columns="_order").reset_index(drop=True)

    baseline = table(scrub_path)
    membership = table(comparison_path)
    second = table(scdbl_path)

    n = int(sample["candidate_droplets"])

    require(
        len(original) == len(baseline)
        == len(membership) == len(second) == n
        and original["droplet_key"].is_unique
        and original["Q1_matrix_column"].astype(int).tolist()
            == list(range(1, n + 1))
        and original.equals(baseline[original.columns])
        and baseline.equals(membership[baseline.columns])
        and membership["droplet_key"].tolist()
            == second["droplet_key"].tolist(),
        "Original candidate identity or order differs"
    )

    a = (
        baseline["D1_primary_doublet_call"]
        .astype(int).to_numpy()
    )

    require(
        set(np.unique(a)).issubset({0, 1})
        and set(second["scDblFinder_class"]).issubset(
            {"singlet", "doublet"}
        ),
        "Unexpected doublet classification"
    )

    b = (
        second["scDblFinder_class"]
        .to_numpy() == "doublet"
    )

    require(
        np.array_equal(
            b.astype(int),
            membership["scDblFinder_doublet"].astype(int)
        ),
        "scDblFinder membership differs"
    )

    np.testing.assert_allclose(
        membership["scDblFinder_score"].astype(float),
        second["scDblFinder_score"].astype(float),
        rtol=0,
        atol=1e-14
    )

    q6 = (
        membership["Q6_no_retention"]
        .to_numpy() == "1"
    )

    populations = {
        "S0_Q1": np.ones(n, dtype=bool),
        "S1_Scrublet": a == 0,
        "S2_scDblFinder": ~b,
        "S3_both_methods": (a == 0) & ~b,
        "S4_no_retention": (a == 0) & ~b & q6
    }

    keep = populations["S3_both_methods"]
    s4 = populations["S4_no_retention"]

    require(
        int(keep.sum())
            == int(comparison.loc[gsm, "both_candidate_singlets"])
        and int(s4.sum())
            == int(comparison.loc[gsm, "both_Q6_candidate_singlets"])
        and np.array_equal(
            keep.astype(int),
            membership["both_methods_candidate_singlet"].astype(int)
        )
        and np.array_equal(
            s4.astype(int),
            membership["both_methods_Q6_candidate_singlet"].astype(int)
        ),
        "Exploratory population membership differs"
    )

    for name, mask in populations.items():
        membership[name] = mask.astype(np.int8)

    membership["S3_matrix_row"] = 0

    membership.loc[keep, "S3_matrix_row"] = np.arange(
        1, int(keep.sum()) + 1
    )

    save_table(
        membership,
        folder / "population_membership.tsv"
    )

    x = sparse.load_npz(matrix_path)

    require(
        x.shape == (NG, n)
        and x.format == "csc"
        and x.has_canonical_format
        and np.issubdtype(x.data.dtype, np.integer)
        and np.all(x.data > 0)
        and x.nnz == int(sample["sparse_coordinates"])
        and x.data.max() <= np.iinfo(np.int32).max,
        "Invalid original Q1 matrix"
    )

    q1_totals = np.asarray(
        x.sum(axis=0, dtype=np.int64)
    ).ravel()

    require(
        np.array_equal(
            q1_totals,
            membership["total_expression_counts"].astype(
                np.int64
            ).to_numpy()
        )
        and q1_totals.sum() == int(sample["expression_counts"]),
        "Original Q1 expression totals differ"
    )

    q1_counts = int(q1_totals.sum())

    for name, mask in populations.items():
        population_rows.append({
            "sample_accession": gsm,
            "disease_group": group,
            "population": name,
            "candidate_droplets": int(mask.sum()),
            "expression_counts": int(
                q1_totals[mask].sum(dtype=np.int64)
            )
        })

    raw = sparse.csr_matrix(
        x[:, keep].T,
        dtype=np.int32
    )

    del x
    gc.collect()

    n3 = int(keep.sum())
    n4 = int(s4.sum())

    totals = row_totals(raw)

    require(
        raw.shape == (n3, NG)
        and raw.has_canonical_format
        and np.array_equal(totals, q1_totals[keep]),
        "S3 expression extraction failed"
    )

    retained_counts = int(totals.sum())

    excluded_counts = int(
        q1_totals[~keep].sum()
    )

    require(
        retained_counts + excluded_counts == q1_counts,
        "S3 retained/excluded count partition differs"
    )

    obs = membership.loc[keep].copy().reset_index(drop=True)

    require(
        obs["S3_matrix_row"].astype(int).tolist()
            == list(range(1, n3 + 1))
        and np.array_equal(
            np.diff(raw.indptr),
            obs["detected_genes"].astype(int)
        ),
        "S3 expression complexity or order differs"
    )

    save_table(
        obs, folder / "S3_cell_metadata.tsv"
    )

    raw_path = folder / "S3_raw_counts.npz"

    sparse.save_npz(
        raw_path, raw, compressed=False
    )

    verify_saved_matrix(raw_path, raw)

    prevalence = np.bincount(
        raw.indices, minlength=NG
    )

    norm, max_error = normalise_log(raw)

    norm_path = folder / "S3_log_normalised.npz"

    sparse.save_npz(
        norm_path, norm, compressed=False
    )

    verify_saved_matrix(norm_path, norm)

    print("S3 candidates:", n3)
    print("S4 candidates:", n4)
    print("Retained expression counts:", retained_counts)
    print("Maximum library-size error:", max_error)
    print("PASS: Raw and normalised sparse matrices verified.")

    del raw
    gc.collect()


    print("\n===== SAMPLE-WISE VARIABLE GENE SELECTION =====")

    eligible = np.flatnonzero(
        (prevalence >= 3) & ~mt
    )

    require(
        len(eligible) >= NHVG,
        "Insufficient eligible variable features"
    )

    hvg = ad.AnnData(
        sparse.csr_matrix(norm[:, eligible])
    )

    hvg.var_names = gene_ids[eligible]

    sc.pp.highly_variable_genes(
        hvg,
        flavor="seurat",
        n_top_genes=NHVG,
        inplace=True
    )

    dispersion = hvg.var[
        "dispersions_norm"
    ].to_numpy(dtype=np.float64)

    raw_dispersion = hvg.var[
        "dispersions"
    ].to_numpy(dtype=np.float64)

    valid = np.flatnonzero(
        np.isfinite(dispersion)
        & np.isfinite(raw_dispersion)
    )

    require(
        len(valid) >= NHVG,
        "Insufficient finite dispersion estimates"
    )

    order = valid[
        np.lexsort((
            eligible[valid],
            -dispersion[valid]
        ))
    ]

    ranked_genes = eligible[order]

    # Percentile rank: 0 = strongest.
    # Missing or ineligible genes receive rank 1.

    rank = np.ones(NG, dtype=np.float64)

    rank[ranked_genes] = (
        np.arange(len(order), dtype=np.float64)
        / max(1, len(order) - 1)
    )

    top = np.zeros(NG, dtype=np.int8)
    top[ranked_genes[:NHVG]] = 1

    valid_flag = np.zeros(NG, dtype=np.int8)
    valid_flag[ranked_genes] = 1

    profile = pd.DataFrame({
        "original_feature_row": np.arange(1, NG + 1),
        "gene_id": gene_ids,
        "gene_symbol": gene_symbols,
        "detected_candidates": prevalence,
        "valid_dispersion": valid_flag,
        "percentile_rank": rank,
        "sample_top_2000": top
    })

    save_table(
        profile,
        folder / "sample_HVG_ranking.tsv"
    )

    rank_profiles.append(rank)
    top_profiles.append(top)
    valid_profiles.append(valid_flag)
    sample_names.append(gsm)

    sample_summaries.append({
        "sample_accession": gsm,
        "disease_group": group,
        "series": sample["series"],
        "Q1_candidates": n,
        "S3_candidates": n3,
        "S4_candidates": n4,
        "S3_retention_dependent": n3 - n4,
        "Q1_expression_counts": q1_counts,
        "S3_expression_counts": retained_counts,
        "S3_excluded_expression_counts": excluded_counts,
        "S3_sparse_coordinates": int(norm.nnz),
        "eligible_HVG_features": int(len(eligible)),
        "valid_HVG_features": int(len(valid)),
        "sample_top_HVG": int(top.sum()),
        "maximum_normalisation_error": max_error,
        "raw_matrix": str(raw_path.relative_to(RUN)),
        "normalised_matrix": str(norm_path.relative_to(RUN)),
        "raw_matrix_sha256": sha(raw_path),
        "normalised_matrix_sha256": sha(norm_path)
    })

    total_q1 += n
    total_q1_counts += q1_counts
    total_s3 += n3
    total_s4 += n4

    save_table(
        pd.DataFrame(sample_summaries),
        RUN / "sample_atlas_inventory.tsv"
    )

    save_table(
        pd.DataFrame(population_rows),
        RUN / "population_summary.tsv"
    )

    del norm, hvg, profile, membership, baseline
    del original, second, obs

    gc.collect()

    print("Selected sample HVGs:", int(top.sum()))
    print("PASS: Sample expression and feature ranking preserved.")


require(
    len(sample_summaries) == 14
    and total_q1 == NQ1
    and total_q1_counts == 496084862
    and total_s3 == NS3
    and total_s4 == NS4,
    "Complete exploratory cohort differs"
)

print("\nPASS: All 14 sample matrices completed.")


print("\n===== 4. SELECT 2,000 COMMON VARIABLE FEATURES =====")

ranks = np.vstack(rank_profiles)

top_matrix = np.vstack(top_profiles)

valid_matrix = np.vstack(valid_profiles)

top_support = top_matrix.sum(axis=0)

valid_support = valid_matrix.sum(axis=0)

mean_rank = ranks.mean(axis=0)

candidate_genes = np.flatnonzero(
    (valid_support >= 2) & ~mt
)

require(
    len(candidate_genes) >= NHVG,
    "Insufficient common variable gene candidates"
)

ordered = candidate_genes[
    np.lexsort((
        candidate_genes,
        mean_rank[candidate_genes],
        -top_support[candidate_genes]
    ))
]

# Use original source feature order in the matrix.

chosen = np.sort(ordered[:NHVG])

require(
    len(chosen) == NHVG
    and len(np.unique(chosen)) == NHVG
    and not mt[chosen].any(),
    "Common HVG selection differs"
)

selected_flag = np.zeros(NG, dtype=np.int8)
selected_flag[chosen] = 1

consensus_rank = np.zeros(NG, dtype=np.int32)

consensus_rank[ordered] = np.arange(
    1, len(ordered) + 1
)

hvg_inventory = pd.DataFrame({
    "original_feature_row": np.arange(1, NG + 1),
    "gene_id": gene_ids,
    "gene_symbol": gene_symbols,
    "samples_with_valid_dispersion": valid_support,
    "samples_selecting_top_2000": top_support,
    "mean_sample_percentile_rank": mean_rank,
    "consensus_rank": consensus_rank,
    "mt_prefix_feature": mt.astype(np.int8),
    "selected_common_HVG": selected_flag
})

save_table(
    hvg_inventory,
    RUN / "common_HVG_inventory.tsv"
)

save_table(
    hvg_inventory.iloc[chosen],
    RUN / "selected_2000_HVG.tsv"
)

for j, gsm in enumerate(sample_names):
    hvg_inventory[gsm + "_top"] = top_matrix[j]
    hvg_inventory[gsm + "_rank"] = ranks[j]

save_table(
    hvg_inventory,
    RUN / "sample_HVG_consensus_details.tsv"
)

print("Common HVGs:", len(chosen))

print(
    "Common HVGs selected by all 14 samples:",
    int(np.count_nonzero(top_support[chosen] == 14))
)

print(
    "Median sample support:",
    float(np.median(top_support[chosen]))
)


print("\n===== 5. CONSTRUCT COMBINED HVG ANNDATA =====")

parts = []
obs_frames = []
row_mapping = []

offset = 0

for sample in sample_summaries:

    gsm = sample["sample_accession"]
    folder = RUN / "samples" / gsm

    norm = sparse.load_npz(
        RUN / sample["normalised_matrix"]
    )

    reduced = sparse.csr_matrix(
        norm[:, chosen],
        dtype=np.float32
    )

    del norm
    gc.collect()

    meta = table(
        folder / "S3_cell_metadata.tsv"
    )

    require(
        reduced.shape == (len(meta), NHVG)
        and reduced.shape[0] == sample["S3_candidates"]
        and reduced.has_canonical_format,
        "HVG matrix or metadata differs"
    )

    reduced_path = folder / "S3_HVG_log_normalised.npz"

    sparse.save_npz(
        reduced_path, reduced, compressed=False
    )

    # Preserve the original local and cohort row identities.

    meta["atlas_row"] = np.arange(
        offset + 1,
        offset + len(meta) + 1,
        dtype=np.int64
    )

    row_mapping.append(meta[[
        "atlas_row",
        "sample_accession",
        "droplet_key",
        "S3_matrix_row",
        "Q1_matrix_column",
        "original_barcode_column"
    ]].copy())

    offset += len(meta)

    obs_frames.append(meta)
    parts.append(reduced)

combined = sparse.vstack(
    parts, format="csr", dtype=np.float32
)

del parts
gc.collect()

obs = pd.concat(obs_frames, ignore_index=True)

del obs_frames
gc.collect()

require(
    combined.shape == (NS3, NHVG)
    and combined.has_canonical_format
    and obs["droplet_key"].is_unique
    and len(obs) == NS3,
    "Combined atlas shape or identity differs"
)

# Explicit numeric metadata conversion.
# All previous QC and doublet decisions are retained.

integer_fields = [
    "atlas_row",
    "S3_matrix_row",
    "Q1_matrix_column",
    "source_compact_column",
    "original_barcode_column",
    "total_expression_counts",
    "detected_genes",
    "mt_prefix_counts",
    "retention_dependent",
    "significant_without_retention",
    "stable_across_all_boundaries",
    "S3_both_methods",
    "S4_no_retention"
]

for field in integer_fields:
    obs[field] = obs[field].astype(np.int64)

for field in [
    "mt_prefix_percentage",
    "scrublet_score",
    "scDblFinder_score"
]:
    obs[field] = obs[field].astype(np.float64)

for field in [
    "sample_accession",
    "series",
    "disease_group",
    "provisional_donor_id"
]:
    obs[field] = obs[field].astype("category")

obs.index = pd.Index(
    obs["droplet_key"].astype(str),
    name="droplet_key_index"
)

var = hvg_inventory.iloc[chosen][[
    "original_feature_row",
    "gene_id",
    "gene_symbol",
    "samples_with_valid_dispersion",
    "samples_selecting_top_2000",
    "mean_sample_percentile_rank",
    "consensus_rank"
]].copy()

var.index = pd.Index(
    var["gene_id"].astype(str),
    name="gene_id_index"
)

var["highly_variable"] = True

atlas = ad.AnnData(
    X=combined,
    obs=obs,
    var=var
)

atlas.uns["log1p"] = {"base": None}

atlas.uns["atlas_governance"] = {
    "population": "S3_exploratory",
    "normalisation_target": TARGET,
    "full_gene_counts_stored_separately": True,
    "source_QC_checkpoint": QC.name,
    "source_doublet_checkpoint": DBL.name,
    "final_biological_cell_set_approved": False,
    "human_data_inference_approved": False,
    "batch_correction_performed": False,
    "ambient_RNA_correction_performed": False
}

require(
    atlas.n_obs == NS3
    and atlas.n_vars == NHVG
    and int(atlas.obs["S4_no_retention"].sum()) == NS4
    and atlas.obs["sample_accession"].nunique() == 14
    and sparse.isspmatrix_csr(atlas.X),
    "AnnData inventory differs"
)

save_table(
    pd.concat(row_mapping, ignore_index=True),
    RUN / "atlas_row_mapping.tsv"
)

save_table(
    atlas.obs.reset_index(drop=True),
    RUN / "atlas_cell_metadata.tsv"
)

atlas_path = RUN / "S3_exploratory_HVG_atlas.h5ad"

atlas.write_h5ad(
    atlas_path, compression="lzf"
)

atlas_shape = list(atlas.shape)
atlas_nnz = int(atlas.X.nnz)
atlas_ids = atlas.obs_names.tolist()
atlas_genes = atlas.var_names.tolist()

del combined, atlas, obs, row_mapping
gc.collect()


print("\n===== 6. INDEPENDENT BACKED ANNDATA VERIFICATION =====")

restored = ad.read_h5ad(
    atlas_path, backed="r"
)

try:

    require(
        list(restored.shape) == [NS3, NHVG]
        and restored.obs_names.tolist() == atlas_ids
        and restored.var_names.tolist() == atlas_genes
        and int(restored.obs["S4_no_retention"].sum()) == NS4,
        "Saved AnnData metadata differs"
    )

    offset = 0
    checked_nnz = 0

    for sample in sample_summaries:

        gsm = sample["sample_accession"]
        folder = RUN / "samples" / gsm

        expected = sparse.load_npz(
            folder / "S3_HVG_log_normalised.npz"
        )

        for start in range(0, expected.shape[0], 2048):

            end = min(
                start + 2048, expected.shape[0]
            )

            actual = sparse.csr_matrix(
                restored.X[offset + start:offset + end, :]
            )

            reference = expected[start:end, :]

            require(
                same_sparse(actual, reference),
                f"Saved AnnData expression differs: {gsm}"
            )

            checked_nnz += actual.nnz

        offset += expected.shape[0]

        del expected
        gc.collect()

    require(
        offset == NS3 and checked_nnz == atlas_nnz,
        "Complete backed verification differs"
    )

finally:

    restored.file.close()

print("PASS: Saved AnnData observations verified.")
print("PASS: Saved AnnData feature ordering verified.")
print("PASS: Every saved sparse HVG entry verified.")


print("\n===== 7. GENERATE SCIENTIFIC FIGURES =====")

summary = pd.DataFrame(sample_summaries)

positions = np.arange(len(summary))

labels = (
    summary["sample_accession"]
    + "\n"
    + summary["disease_group"]
)

fig, ax = plt.subplots(figsize=(14, 6))

ax.bar(
    positions,
    summary["S4_candidates"],
    label="S4: significant without knee retention"
)

ax.bar(
    positions,
    summary["S3_retention_dependent"],
    bottom=summary["S4_candidates"],
    label="Additional S3 candidates"
)

ax.set_xticks(
    positions,
    labels=labels,
    rotation=45,
    ha="right"
)

ax.set_ylabel("Candidate singlet profiles")
ax.set_title("Exploratory atlas population by sample")
ax.legend()

fig.tight_layout()

fig.savefig(
    RUN / "figures/S3_S4_population_inventory.png",
    dpi=200
)

plt.close(fig)


fig, ax = plt.subplots(figsize=(10, 5))

ax.hist(
    top_support[chosen],
    bins=np.arange(-0.5, 15.5, 1),
    edgecolor="white"
)

ax.set_xticks(range(15))
ax.set_xlabel("Samples selecting gene in their top 2,000")
ax.set_ylabel("Selected common HVGs")
ax.set_title("Cross-sample support for consensus HVGs")

fig.tight_layout()

fig.savefig(
    RUN / "figures/common_HVG_sample_support.png",
    dpi=200
)

plt.close(fig)


# Sample-wise HVG overlap.

jaccard = np.zeros((14, 14), dtype=np.float64)

for i in range(14):
    for j in range(14):

        a = top_matrix[i].astype(bool)
        b = top_matrix[j].astype(bool)

        jaccard[i, j] = (
            np.count_nonzero(a & b)
            / np.count_nonzero(a | b)
        )

save_table(
    pd.DataFrame(
        jaccard,
        columns=sample_names
    ).assign(sample_accession=sample_names),
    RUN / "sample_HVG_jaccard.tsv"
)

fig, ax = plt.subplots(figsize=(11, 10))

image = ax.imshow(
    jaccard,
    vmin=0,
    vmax=1,
    cmap="viridis"
)

ax.set_xticks(
    positions,
    labels=sample_names,
    rotation=90
)

ax.set_yticks(
    positions,
    labels=sample_names
)

fig.colorbar(image, ax=ax, label="Jaccard similarity")

ax.set_title("Sample-wise highly variable gene overlap")

fig.tight_layout()

fig.savefig(
    RUN / "figures/sample_HVG_overlap.png",
    dpi=200
)

plt.close(fig)


print("\n===== 8. RECONCILE COMPLETE ATLAS =====")

population_summary = pd.DataFrame(population_rows)

population_totals = population_summary.groupby(
    "population", as_index=False
)[[
    "candidate_droplets",
    "expression_counts"
]].sum()

expected_populations = {
    "S0_Q1": 214339,
    "S1_Scrublet": 212018,
    "S2_scDblFinder": 191482,
    "S3_both_methods": 190846,
    "S4_no_retention": 127173
}

require(
    dict(zip(
        population_totals["population"],
        population_totals["candidate_droplets"]
    )) == expected_populations,
    "Exploratory population totals differ"
)

save_table(
    population_totals,
    RUN / "cohort_population_totals.tsv"
)

group_summary = summary.groupby(
    "disease_group", as_index=False
)[[
    "Q1_candidates",
    "S3_candidates",
    "S4_candidates",
    "S3_retention_dependent",
    "S3_expression_counts"
]].sum()

save_table(
    group_summary,
    RUN / "group_atlas_summary.tsv"
)

require(
    dict(zip(
        group_summary["disease_group"],
        group_summary["S3_candidates"]
    )) == {
        "RA": 32737,
        "PsA": 125617,
        "HC": 32492
    },
    "S3 disease group totals differ"
)

require(
    dict(zip(
        group_summary["disease_group"],
        group_summary["S4_candidates"]
    )) == {
        "RA": 31912,
        "PsA": 63256,
        "HC": 32005
    },
    "S4 disease group totals differ"
)

print(group_summary.to_string(index=False))


print("\n===== 9. VERIFY ORIGINAL RESEARCH INPUTS =====")

for path, digest in protected.items():

    require(
        sha(path) == digest,
        f"Protected input changed: {path}"
    )

guard()

write(
    RUN / "protected_input_checksums.json",
    {
        str(path.relative_to(ROOT)): digest
        for path, digest in protected.items()
    }
)

report = {
    "status": "real_synovial_exploratory_atlas_review_ready",
    "audit_utc": datetime.now(timezone.utc).isoformat(),
    "published_commit": HEAD,
    "milestone": 5,
    "samples_processed": 14,
    "original_Q1_candidates": NQ1,
    "S3_candidate_singlets": NS3,
    "S4_sensitivity_candidates": NS4,
    "S3_retention_dependent_candidates": NS3 - NS4,
    "original_gene_features": NG,
    "common_HVG_features": NHVG,
    "S3_expression_counts": int(
        summary["S3_expression_counts"].sum()
    ),
    "S3_sparse_coordinates": int(
        summary["S3_sparse_coordinates"].sum()
    ),
    "full_gene_raw_matrices_verified": 14,
    "full_gene_normalised_matrices_verified": 14,
    "sample_HVG_rankings_generated": 14,
    "sample_HVG_overlap_comparisons": 91,
    "HVG_support_median": float(
        np.median(top_support[chosen])
    ),
    "maximum_library_normalisation_error": float(
        summary["maximum_normalisation_error"].max()
    ),
    "normalisation_target": TARGET,
    "combined_HVG_atlas_shape": atlas_shape,
    "combined_HVG_atlas_sparse_coordinates": atlas_nnz,
    "combined_HVG_atlas_file": atlas_path.name,
    "combined_HVG_atlas_sha256": sha(atlas_path),
    "combined_HVG_atlas_verified": True,
    "all_original_counts_preserved": True,
    "all_QC_and_doublet_memberships_preserved": True,
    "all_five_population_memberships_preserved": True,
    "all_original_gene_features_preserved": True,
    "full_gene_count_layer_in_combined_H5AD": False,
    "batch_correction_performed": False,
    "ambient_RNA_correction_performed": False,
    "PCA_performed": False,
    "UMAP_performed": False,
    "clustering_performed": False,
    "final_biological_cell_set_approved": False,
    "raw_UMI_count_semantics_verified": False,
    "clinical_donor_independence_verified": False,
    "human_data_inference_approved": False,
    "human_data_uploaded_to_github": False,
    "protected_input_files": len(protected),
    "repository_unchanged": True,
    "git_commit_performed": False,
    "github_push_performed": False,
    "elapsed_seconds": round(
        time.monotonic() - started, 3
    ),
    "output_checksums": {
        str(path.relative_to(RUN)): sha(path)
        for path in sorted(RUN.rglob("*"))
        if path.is_file()
        and path.name not in {
            "validation.json", "execution.log"
        }
        and "matplotlib_cache"
            not in path.relative_to(RUN).parts
    }
}

write(RUN / "validation.json", report)

print("\n===== FINAL ATLAS SUMMARY =====")

print(json.dumps(
    {
        key: value
        for key, value in report.items()
        if key != "output_checksums"
    },
    indent=2
))

print("\nCheckpoint:", RUN)

print("================================================")
print("REAL HUMAN EXPLORATORY ATLAS CONSTRUCTED")
print("190,846 PRIMARY CANDIDATE SINGLETS PRESERVED")
print("127,173 SENSITIVITY CANDIDATES PRESERVED")
print("14 FULL-GENE RAW MATRICES VERIFIED")
print("14 FULL-GENE NORMALISED MATRICES VERIFIED")
print("2,000 COMMON VARIABLE GENES SELECTED")
print("COMBINED SPARSE ANNDATA VERIFIED")
print("READY FOR PCA, UMAP AND LEIDEN CLUSTERING")
print("NO FINAL BIOLOGICAL CELL SET APPROVED")
print("NO HUMAN DATA UPLOADED TO GITHUB")
print("================================================")

