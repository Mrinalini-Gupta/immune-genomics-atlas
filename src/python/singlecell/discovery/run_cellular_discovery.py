#!/usr/bin/env python3
"""Synthetic cellular discovery benchmark without cell-type labels."""

import gc
import hashlib
import itertools
import json
import resource
import subprocess
import sys
import time

from pathlib import Path
from datetime import datetime, timezone

import anndata as ad
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

from scipy import sparse
from sklearn.metrics import adjusted_rand_score
from threadpoolctl import threadpool_limits

ROOT = Path.cwd().resolve()
RUN = Path(sys.argv[1]).resolve()
PREFIX = Path(sys.prefix).resolve()

HEAD = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()

INDEPENDENT = Path(sys.argv[2]).resolve()

# Historical publication checkpoint is not required.

SEED = 180431
SEEDS = [180431, 180432, 180433]
RESOLUTIONS = [0.3, 0.5, 0.8, 1.0]

sc.settings.n_jobs = 2

def require(ok, message):
    if not ok:
        raise RuntimeError(message)

def sha(path):
    h = hashlib.sha256()

    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(1048576), b""):
            h.update(block)

    return h.hexdigest()

def read(path):
    return json.loads(Path(path).read_text())

def write(path, obj):
    Path(path).write_text(
        json.dumps(obj, indent=2, allow_nan=False) + "\n"
    )

def git(*args):
    return subprocess.check_output(
        ["git", *args], cwd=ROOT
    ).decode().strip()


def guard():

    require(
        git("rev-parse", "--show-toplevel") == str(ROOT)
        and git("rev-parse", "HEAD") == HEAD
        and not git("status", "--porcelain"),
        "Repository must remain clean at the initial commit"
    )

def sparse_equal(a, b):

    return (
        sparse.issparse(a)
        and sparse.issparse(b)
        and a.shape == b.shape
        and (a != b).nnz == 0
    )



# ============================================================
# Scoped sparse graph compatibility adapter.
# No installed package files are modified.
# ============================================================

def compute_compatible_neighbors(adata, **kwargs):

    import importlib

    from unittest.mock import patch

    module = importlib.import_module("scanpy.neighbors")

    original_extractor = (
        module._get_indices_distances_from_sparse_matrix
    )

    def compatible_extractor(distances, *args, **options):

        if isinstance(distances, sparse.csr_array):

            converted = sparse.csr_matrix(
                distances, copy=False
            )

            if not (
                np.array_equal(
                    converted.indptr, distances.indptr
                )
                and np.array_equal(
                    converted.indices, distances.indices
                )
                and np.array_equal(
                    converted.data, distances.data
                )
            ):
                raise RuntimeError(
                    "CSR conversion changed graph contents"
                )

            distances = converted

        return original_extractor(
            distances, *args, **options
        )

    # Restrict the adapter to this individual Scanpy call.
    # The original function is restored afterwards.

    with patch.object(
        module,
        "_get_indices_distances_from_sparse_matrix",
        compatible_extractor
    ):

        sc.pp.neighbors(
            adata,
            transformer="sklearn",
            **kwargs
        )

    for key in ["distances", "connectivities"]:

        graph = adata.obsp[key]

        if not sparse.issparse(graph):
            raise RuntimeError(
                f"Unexpected dense graph: {key}"
            )

        adata.obsp[key] = sparse.csr_matrix(
            graph, copy=False
        )

    distances = adata.obsp["distances"]
    connectivity = adata.obsp["connectivities"]

    if not np.all(
        np.diff(distances.indptr) == 14
    ):
        raise RuntimeError(
            "Unexpected nearest-neighbour inventory"
        )

    if not np.all(
        np.diff(connectivity.indptr) > 0
    ):
        raise RuntimeError(
            "Disconnected graph rows detected"
        )

    adata.uns["neighbor_search_backend"] = (
        "sklearn_exact_brute_force"
    )

    adata.uns["sparse_graph_compatibility"] = (
        "process_local_csr_matrix_adapter"
    )


def graph_compatibility_smoke_test():

    print("\n===== SPARSE GRAPH COMPATIBILITY SMOKE TEST =====")

    rng = np.random.default_rng(180430)

    fixture = ad.AnnData(
        sparse.csr_matrix(
            (256, 30), dtype=np.float32
        )
    )

    fixture.obsm["X_pca"] = rng.normal(
        size=(256, 30)
    ).astype(np.float32)

    with threadpool_limits(limits=2):

        compute_compatible_neighbors(
            fixture,
            n_neighbors=15,
            n_pcs=30,
            use_rep="X_pca",
            metric="euclidean",
            random_state=180431
        )

        sc.tl.umap(
            fixture,
            min_dist=0.3,
            random_state=180431
        )

        sc.tl.leiden(
            fixture,
            resolution=0.5,
            random_state=180431,
            flavor="leidenalg",
            directed=False,
            n_iterations=2,
            key_added="smoke_cluster"
        )

    require(
        sparse.isspmatrix_csr(
            fixture.obsp["distances"]
        ),
        "Smoke-test distance format differs"
    )

    require(
        sparse.isspmatrix_csr(
            fixture.obsp["connectivities"]
        ),
        "Smoke-test connectivity format differs"
    )

    require(
        fixture.obsm["X_umap"].shape == (256, 2)
        and np.all(
            np.isfinite(fixture.obsm["X_umap"])
        ),
        "Invalid smoke-test UMAP"
    )

    require(
        len(fixture.obs["smoke_cluster"]) == 256,
        "Incomplete smoke-test clustering"
    )

    result = {
        "status": "sparse_graph_smoke_test_passed",
        "observations": 256,
        "principal_components": 30,
        "neighbors": 15,
        "nonself_distance_entries_per_row": 14,
        "distance_graph_nnz": int(
            fixture.obsp["distances"].nnz
        ),
        "connectivity_graph_nnz": int(
            fixture.obsp["connectivities"].nnz
        ),
        "umap_dimensions": 2,
        "leiden_clusters": int(
            fixture.obs["smoke_cluster"].nunique()
        ),
        "graph_backend": "sklearn_exact_brute_force",
        "installed_packages_modified": False
    }

    write(
        RUN / "graph_compatibility_smoke_test.json",
        result
    )

    print(json.dumps(result, indent=2))

    print("PASS: Exact sparse neighbour graph.")
    print("PASS: UMAP compatibility.")
    print("PASS: Leiden compatibility.")

    del fixture

    gc.collect()


print("============================================================")
print("IMMUNEGENOMICS ATLAS")
print("CODE 18D.4A")
print("SYNTHETIC CELLULAR DISCOVERY")
print("THREE ANALYTICAL ARMS")
print("============================================================")

guard()


print("\n===== 1. VERIFY REPOSITORY EXECUTION CONTEXT =====")
guard()

require(
    (ROOT / "environments/singlecell-package-inventory.json").is_file(),
    "Published single-cell environment inventory missing"
)

print("PASS: Clean repository execution context.")

print("\n===== 2. VERIFY INDEPENDENT SYNTHETIC INPUTS =====")

anchors = read(Path(sys.argv[3]).resolve())
require(set(anchors) == set(['challenge/synthetic_challenge.h5ad', 'clean/synthetic_clean.h5ad', 'model/frozen_candidate_specification.json', 'model/independent_evaluation.json', 'model/independent_predictions.tsv', 'qc/qc_predictions.tsv', 'qc/synthetic_qc_filtered.h5ad']), "Unexpected independent input manifest")

def verify_inputs():

    for name, expected in anchors.items():

        path = INDEPENDENT / name

        require(
            path.is_file()
            and path.resolve() == path
            and sha(path) == expected,
            f"Input checksum differs: {name}"
        )

verify_inputs()

print("PASS: Seven protected input fingerprints.")

print("\n===== 3. VERIFY COMPUTATIONAL ENVIRONMENT =====")

expected_packages = read(
    ROOT / "environments/singlecell-package-inventory.json"
)

def packages():

    records = [
        read(p)
        for p in (PREFIX / "conda-meta").glob("*.json")
    ]

    result = {
        r["name"]: {
            "version": r["version"],
            "build": r["build"],
            "platform": r["subdir"]
        }
        for r in records
    }

    require(
        len(records) == len(result),
        "Duplicate package metadata"
    )

    return result

require(
    packages() == expected_packages
    and len(expected_packages) == 171,
    "Locked package inventory differs"
)

def environments():

    return set(json.loads(
        subprocess.check_output(
            ["conda", "env", "list", "--json"],
            text=True
        )
    )["envs"])

envs_before = environments()

require(
    bool(envs_before),
    "Unexpected environment inventory"
)

histories = {
    Path(p) / "conda-meta/history":
        sha(Path(p) / "conda-meta/history")
    for p in envs_before
}

print("PASS: 171 package builds verified.")
print("PASS: Existing environment histories recorded.")

graph_compatibility_smoke_test()

configuration = {
    "synthetic_only": True,
    "published_commit": HEAD,
    "cohort_seed": 180411,
    "challenge_seed": 180412,
    "target_counts": 10000,
    "normalisation": "library_size",
    "transformation": "log1p",
    "hvg_flavor": "seurat",
    "n_highly_variable_genes": 1500,
    "mitochondrial_genes_excluded_from_pca": True,
    "n_pcs": 30,
    "pca_solver": "arpack",
    "n_neighbors": 15,
    "distance_metric": "euclidean",
    "neighbor_search_backend": "sklearn_exact_brute_force",
    "sparse_graph_adapter": "process_local_csr_matrix",
    "primary_seed": SEED,
    "leiden_seeds": SEEDS,
    "leiden_resolutions": RESOLUTIONS,
    "primary_resolution": 0.5,
    "leiden_iterations": 2,
    "batch_correction": False,
    "raw_counts_layer": "counts",
    "ground_truth_used_for_clustering": False,
    "real_data_approved": False,
    "threads": 2
}

write(RUN / "discovery_configuration.json", configuration)

print("\n===== 4. LOAD FROZEN QC DECISIONS =====")

pred = pd.read_csv(
    INDEPENDENT / "model/independent_predictions.tsv",
    sep="\t",
    float_precision="round_trip"
).set_index("cell_id")

baseline_pred = pd.read_csv(
    INDEPENDENT / "qc/qc_predictions.tsv",
    sep="\t",
    float_precision="round_trip"
).set_index("cell_id")

require(
    len(pred) == len(baseline_pred) == 9540
    and pred.index.is_unique
    and baseline_pred.index.is_unique
    and set(pred.index) == set(baseline_pred.index),
    "Invalid frozen prediction inventory"
)

for name in ["retain", "hybrid_retain"]:

    require(
        pred[name].dtype.kind == "b",
        f"Invalid Boolean field: {name}"
    )

require(
    baseline_pred["retain"].dtype.kind == "b"
    and pred["retain"].equals(
        baseline_pred.loc[pred.index, "retain"]
    ),
    "Baseline retention decisions differ"
)

require(
    int(pred["retain"].sum()) == 9001
    and int(pred["hybrid_retain"].sum()) == 8321,
    "Unexpected analytical arm sizes"
)

print("PASS: Baseline and hybrid QC calls preserved.")

print("\n===== 5. DEFINE ANALYTICAL ARMS =====")

metadata = [
    "donor_id", "disease_group", "technical_batch"
]

raw = ad.read_h5ad(
    INDEPENDENT / "challenge/synthetic_challenge.h5ad"
)

require(
    raw.shape == (9540, 3000)
    and raw.obs_names.is_unique
    and raw.var_names.is_unique
    and set(raw.obs_names) == set(pred.index)
    and sparse.issparse(raw.X)
    and raw.X.dtype.kind in "iu"
    and int(raw.X.sum()) == 6600308
    and set(raw.obs.columns) == set(metadata),
    "Unexpected challenge matrix"
)

pred = pred.loc[raw.obs_names]

for name in metadata:

    require(
        np.array_equal(
            raw.obs[name].astype(str).to_numpy(),
            pred[name].astype(str).to_numpy()
        ),
        f"Metadata differs: {name}"
    )

baseline_mask = pred["retain"].to_numpy(dtype=bool)
hybrid_mask = pred["hybrid_retain"].to_numpy(dtype=bool)

baseline_saved = ad.read_h5ad(
    INDEPENDENT / "qc/synthetic_qc_filtered.h5ad"
)

require(
    baseline_saved.obs_names.equals(
        raw.obs_names[baseline_mask]
    )
    and baseline_saved.var_names.equals(raw.var_names)
    and sparse_equal(
        baseline_saved.X,
        raw.X[baseline_mask]
    ),
    "Baseline matrix differs from frozen decisions"
)

del baseline_saved
gc.collect()

print("PASS: Baseline matrix equals frozen raw-count subset.")

arms = [
    ("A_baseline_qc", 9001),
    ("B_hybrid_qc", 8321),
    ("C_clean_reference", 9000)
]

results = {}

def cluster_column(resolution, seed):

    return (
        f"leiden_r{str(resolution).replace('.', 'p')}"
        f"_s{seed}"
    )

primary = cluster_column(0.5, SEED)

def analyse_arm(name, expected_cells, a):

    start = time.perf_counter()

    folder = RUN / name
    folder.mkdir()

    print("\n============================================")
    print("ANALYTICAL ARM:", name)
    print("============================================")

    require(
        a.shape == (expected_cells, 3000)
        and a.obs["donor_id"].nunique() == 18
        and a.obs_names.is_unique
        and a.var_names.is_unique,
        "Unexpected analytical arm dimensions"
    )

    require(
        set(a.obs.columns) == set(metadata),
        "Unexpected cell metadata"
    )

    require(
        sparse.issparse(a.X)
        and a.X.dtype.kind in "iu"
        and np.all(a.X.data >= 0),
        "Invalid raw count matrix"
    )

    counts = a.X.tocsr().astype(np.int32, copy=True)

    raw_total = int(counts.sum())

    require(
        np.all(
            np.asarray(counts.sum(axis=1)).ravel() > 0
        ),
        "Zero-count droplets detected"
    )

    print("Cells:", a.n_obs)
    print("Genes:", a.n_vars)
    print("Raw counts:", raw_total)
    print("Donors:", a.obs["donor_id"].nunique())

    # Preserve original integer counts separately.
    a.X = counts.astype(np.float32)

    print("\n--- Normalisation and log transformation ---")

    sc.pp.normalize_total(a, target_sum=10000)

    totals = np.asarray(a.X.sum(axis=1)).ravel()

    require(
        np.allclose(
            totals, 10000, rtol=1e-5, atol=0.02
        ),
        "Library-size normalisation failed"
    )

    max_normalisation_error = float(
        np.max(np.abs(totals - 10000))
    )

    sc.pp.log1p(a)

    require(
        sparse.issparse(a.X)
        and np.all(np.isfinite(a.X.data)),
        "Invalid log-normalised matrix"
    )

    print("PASS: Sparse normalisation and log1p.")

    print("\n--- Highly variable genes ---")

    require(
        "mt" in a.var.columns
        and a.var["mt"].dtype.kind == "b",
        "Mitochondrial annotation missing"
    )

    mt = a.var["mt"].to_numpy()

    require(int(mt.sum()) == 20, "Unexpected mitochondrial inventory")

    hvg = a[:, ~mt].copy()

    sc.pp.highly_variable_genes(
        hvg,
        flavor="seurat",
        n_top_genes=1500
    )

    selected = hvg.var.loc[
        hvg.var["highly_variable"]
    ].copy()

    require(
        len(selected) >= 1500,
        "Insufficient highly variable genes"
    )

    # Deterministic tie handling if HVG selection returns
    # additional genes tied at the selection boundary.
    selected["gene_identifier"] = selected.index

    selected = selected.sort_values(
        ["dispersions_norm", "gene_identifier"],
        ascending=[False, True],
        kind="stable"
    ).head(1500)

    a.var["highly_variable"] = a.var_names.isin(
        selected.index
    )

    require(
        int(a.var["highly_variable"].sum()) == 1500
        and not np.any(
            a.var["highly_variable"].to_numpy() & mt
        ),
        "HVG selection invariant failed"
    )

    selected.to_csv(
        folder / "highly_variable_genes.tsv",
        sep="\t",
        index_label="gene_id"
    )

    del hvg, selected
    gc.collect()

    a.layers["counts"] = counts

    print("PASS: 1,500 non-mitochondrial HVGs selected.")

    print("\n--- Principal component analysis ---")

    sc.pp.pca(
        a,
        n_comps=30,
        mask_var="highly_variable",
        svd_solver="arpack",
        random_state=SEED,
        zero_center=True
    )

    require(
        a.obsm["X_pca"].shape == (expected_cells, 30)
        and np.all(np.isfinite(a.obsm["X_pca"])),
        "Invalid PCA representation"
    )

    variance = np.asarray(
        a.uns["pca"]["variance_ratio"]
    )

    pd.DataFrame({
        "PC": np.arange(1, 31),
        "explained_variance_ratio": variance,
        "cumulative_explained_variance": np.cumsum(variance)
    }).to_csv(
        folder / "pca_explained_variance.tsv",
        sep="\t",
        index=False
    )

    print("PASS: 30 principal components.")

    print("\n--- Nearest-neighbour graph ---")

    compute_compatible_neighbors(
        a,
        n_neighbors=15,
        n_pcs=30,
        use_rep="X_pca",
        metric="euclidean",
        random_state=SEED
    )

    graph = a.obsp["connectivities"]

    require(
        sparse.issparse(graph)
        and graph.shape == (expected_cells, expected_cells)
        and np.all(np.isfinite(graph.data))
        and np.all(graph.data >= 0)
        and np.all(graph.getnnz(axis=1) > 0),
        "Invalid neighbour graph"
    )

    print("PASS: Sparse neighbour graph.")
    print("Graph nonzero entries:", graph.nnz)

    print("\n--- UMAP embedding ---")

    sc.tl.umap(
        a,
        min_dist=0.3,
        random_state=SEED
    )

    require(
        a.obsm["X_umap"].shape == (expected_cells, 2)
        and np.all(np.isfinite(a.obsm["X_umap"])),
        "Invalid UMAP embedding"
    )

    print("PASS: Two-dimensional UMAP.")

    print("\n--- Leiden resolution and seed analysis ---")

    cluster_rows = []
    stability_rows = []
    all_keys = []

    for resolution in RESOLUTIONS:

        keys = []

        for seed in SEEDS:

            key = cluster_column(resolution, seed)

            sc.tl.leiden(
                a,
                resolution=resolution,
                random_state=seed,
                key_added=key,
                flavor="leidenalg",
                directed=False,
                n_iterations=2
            )

            labels = a.obs[key].astype(str)

            sizes = labels.value_counts()

            require(
                len(labels) == expected_cells
                and int(sizes.sum()) == expected_cells,
                "Incomplete clustering"
            )

            keys.append(key)
            all_keys.append(key)

            cluster_rows.append({
                "resolution": resolution,
                "seed": seed,
                "cluster_count": int(len(sizes)),
                "smallest_cluster": int(sizes.min()),
                "largest_cluster": int(sizes.max())
            })

            print(
                "Resolution:", resolution,
                "| Seed:", seed,
                "| Clusters:", len(sizes)
            )

        for first, second in itertools.combinations(keys, 2):

            ari = adjusted_rand_score(
                a.obs[first].astype(str),
                a.obs[second].astype(str)
            )

            stability_rows.append({
                "resolution": resolution,
                "first_partition": first,
                "second_partition": second,
                "adjusted_rand_index": float(ari)
            })

    require(
        len(cluster_rows) == 12
        and len(stability_rows) == 12,
        "Unexpected clustering inventory"
    )

    clusters = pd.DataFrame(cluster_rows)
    stability = pd.DataFrame(stability_rows)

    clusters.to_csv(
        folder / "clustering_summary.tsv",
        sep="\t",
        index=False
    )

    stability.to_csv(
        folder / "clustering_seed_stability.tsv",
        sep="\t",
        index=False
    )

    stability_summary = stability.groupby(
        "resolution"
    )["adjusted_rand_index"].agg(
        ["min", "mean", "max"]
    )

    stability_summary.to_csv(
        folder / "resolution_stability_summary.tsv",
        sep="\t"
    )

    print("\nResolution stability:")
    print(stability_summary.round(4).to_string())

    labels = a.obs[primary].astype(str)

    a.obs["primary_cluster"] = pd.Categorical(labels)

    assignments = a.obs[
        metadata + all_keys + ["primary_cluster"]
    ].copy()

    assignments.to_csv(
        folder / "cluster_assignments.tsv",
        sep="\t",
        index_label="cell_id"
    )

    coordinates = pd.DataFrame(
        a.obsm["X_umap"],
        index=a.obs_names,
        columns=["UMAP1", "UMAP2"]
    )

    coordinates.to_csv(
        folder / "umap_coordinates.tsv",
        sep="\t",
        index_label="cell_id"
    )

    pd.crosstab(
        a.obs["donor_id"],
        a.obs["primary_cluster"]
    ).to_csv(
        folder / "primary_cluster_by_donor.tsv",
        sep="\t"
    )

    pd.crosstab(
        a.obs["disease_group"],
        a.obs["primary_cluster"]
    ).to_csv(
        folder / "primary_cluster_by_disease_group.tsv",
        sep="\t"
    )

    pd.crosstab(
        a.obs["technical_batch"],
        a.obs["primary_cluster"]
    ).to_csv(
        folder / "primary_cluster_by_batch.tsv",
        sep="\t"
    )

    print("\n--- Save UMAP visualisation ---")

    fig, ax = plt.subplots(figsize=(8, 6))

    for cluster in sorted(
        labels.unique(), key=lambda x: int(x)
    ):

        mask = labels.to_numpy() == cluster

        ax.scatter(
            a.obsm["X_umap"][mask, 0],
            a.obsm["X_umap"][mask, 1],
            s=5,
            alpha=0.65,
            label=f"Cluster {cluster}",
            rasterized=True
        )

    ax.set_title(
        f"{name}\nLeiden resolution 0.5"
    )

    ax.set_xlabel("UMAP 1")
    ax.set_ylabel("UMAP 2")

    ax.legend(
        loc="best",
        fontsize=8,
        markerscale=2
    )

    fig.tight_layout()

    fig.savefig(
        folder / "umap_primary_clusters.png",
        dpi=180
    )

    plt.close(fig)

    print("\n--- Verify and preserve raw counts ---")

    require(
        sparse_equal(a.layers["counts"], counts)
        and int(a.layers["counts"].sum()) == raw_total
        and a.layers["counts"].dtype.kind in "iu",
        "Raw count conservation failed"
    )

    a.uns["synthetic_only"] = True
    a.uns["analytical_arm"] = name
    a.uns["primary_leiden_resolution"] = 0.5
    a.uns["ground_truth_used_for_clustering"] = False

    output = folder / "discovery_processed.h5ad"

    a.write_h5ad(output, compression="gzip")

    replay = ad.read_h5ad(output)

    require(
        replay.shape == a.shape
        and replay.obs_names.equals(a.obs_names)
        and replay.var_names.equals(a.var_names)
        and sparse_equal(replay.layers["counts"], counts)
        and sparse_equal(replay.X, a.X)
        and np.array_equal(
            replay.obsm["X_pca"], a.obsm["X_pca"]
        )
        and np.array_equal(
            replay.obsm["X_umap"], a.obsm["X_umap"]
        )
        and sparse_equal(
            replay.obsp["connectivities"],
            a.obsp["connectivities"]
        )
        and replay.obs["primary_cluster"].astype(str).equals(
            a.obs["primary_cluster"].astype(str)
        ),
        "Processed H5AD roundtrip differs"
    )

    del replay

    print("PASS: Exact sparse count and embedding roundtrip.")

    result = {
        "analytical_arm": name,
        "cells": expected_cells,
        "genes": int(a.n_vars),
        "donors": int(a.obs["donor_id"].nunique()),
        "raw_count_total": raw_total,
        "normalisation_max_absolute_error":
            max_normalisation_error,
        "highly_variable_genes": 1500,
        "principal_components": 30,
        "pca_variance_explained": float(variance.sum()),
        "neighbour_graph_nnz": int(graph.nnz),
        "primary_resolution": 0.5,
        "primary_seed": SEED,
        "primary_clusters": int(labels.nunique()),
        "primary_cluster_sizes": {
            str(k): int(v)
            for k, v in labels.value_counts().items()
        },
        "primary_resolution_mean_seed_ari": float(
            stability_summary.loc[0.5, "mean"]
        ),
        "primary_resolution_minimum_seed_ari": float(
            stability_summary.loc[0.5, "min"]
        ),
        "leiden_partitions_evaluated": 12,
        "seed_stability_comparisons": 12,
        "raw_counts_preserved": True,
        "exact_processed_roundtrip": True,
        "ground_truth_loaded": False,
        "elapsed_seconds": round(
            time.perf_counter() - start, 3
        )
    }

    write(folder / "discovery_results.json", result)

    print("\nARM SUMMARY:")
    print(json.dumps(result, indent=2))

    return result

try:

    print("\n===== 6. EXECUTE CELLULAR DISCOVERY =====")

    with threadpool_limits(limits=2):

        for name, expected_cells in arms:

            if name == "A_baseline_qc":

                a = raw[baseline_mask].copy()

            elif name == "B_hybrid_qc":

                a = raw[hybrid_mask].copy()

            else:

                a = ad.read_h5ad(
                    INDEPENDENT / "clean/synthetic_clean.h5ad"
                )

                require(
                    int(a.X.sum()) == 5986618
                    and a.var_names.equals(raw.var_names),
                    "Unexpected clean-reference input"
                )

            results[name] = analyse_arm(
                name, expected_cells, a
            )

            del a
            gc.collect()

    del raw
    gc.collect()

    print("\n===== 7. VERIFY ORIGINAL STATE PRESERVED =====")

    verify_inputs()

    require(
        packages() == expected_packages
        and environments() == envs_before,
        "Computational environments changed"
    )

    for path, expected in histories.items():

        require(
            sha(path) == expected,
            "Environment history changed"
        )

    guard()

    print("PASS: All original inputs preserved.")
    print("PASS: Existing computational environments preserved.")
    print("PASS: Published repository unchanged.")

    print("\n===== 8. FREEZE DISCOVERY OUTPUTS =====")

    checksums = {}

    for path in sorted(RUN.rglob("*")):

        if not path.is_file():
            continue

        relative = path.relative_to(RUN)

        if relative.parts[0] == "cache":
            continue

        if relative.name == "execution.log":
            continue

        checksums[str(relative)] = sha(path)

    write(
        RUN / "frozen_discovery_checksums.json",
        checksums
    )

    summary = {
        "status": "single_cell_discovery_predictions_frozen",
        "audit_utc": datetime.now(timezone.utc).isoformat(),
        "published_commit": HEAD,
        "synthetic_only": True,
        "analytical_arms": 3,
        "total_arm_cell_records": sum(
            r["cells"] for r in results.values()
        ),
        "leiden_partitions_evaluated": 36,
        "seed_stability_comparisons": 36,
        "arm_results": results,
        "all_raw_counts_preserved": True,
        "all_donors_preserved": True,
        "ground_truth_loaded": False,
        "cell_type_recovery_evaluated": False,
        "cluster_annotations_completed": False,
        "primary_resolution_frozen": 0.5,
        "primary_seed_frozen": SEED,
        "peak_memory_mib": round(
            resource.getrusage(
                resource.RUSAGE_SELF
            ).ru_maxrss / 1024**2,
            2
        ),
        "frozen_artifacts": len(checksums),
        "frozen_manifest_sha256": sha(
            RUN / "frozen_discovery_checksums.json"
        ),
        "real_data_approved": False,
        "hybrid_model_approved": False,
        "repository_unchanged": True,
        "git_commit_performed": False,
        "github_push_performed": False
    }

    write(RUN / "validation.json", summary)

    print("\n===== FINAL CELLULAR DISCOVERY SUMMARY =====")
    print(json.dumps(summary, indent=2))

    print("\nDiscovery checkpoint:", RUN.relative_to(ROOT))

except Exception as error:

    write(
        RUN / "failure_report.json",
        {
            "status": "cellular_discovery_review_required",
            "error": str(error)
        }
    )

    print("Diagnostic checkpoint:", RUN.relative_to(ROOT))
    raise

print("\n============================================================")
print("SYNTHETIC CELLULAR DISCOVERY COMPLETED")
print("THREE ANALYTICAL ARMS PROCESSED")
print("36 LEIDEN PARTITIONS EVALUATED")
print("RAW INTEGER COUNTS PRESERVED")
print("PCA AND UMAP EMBEDDINGS SAVED")
print("CLUSTER PREDICTIONS FROZEN")
print("GROUND TRUTH NOT USED")
print("INDEPENDENT CELL-TYPE RECOVERY EVALUATION REQUIRED")
print("NO TRACKED FILES MODIFIED")
print("NO COMMIT OR GITHUB PUSH PERFORMED")
print("============================================================")

