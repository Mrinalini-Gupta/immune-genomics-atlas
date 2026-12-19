
import hashlib
import importlib
import importlib.metadata
import json
import os
import platform
import resource
import sys
import time

from pathlib import Path
from collections import Counter

RUN = Path(sys.argv[1]).resolve()
PREFIX = Path(sys.argv[2]).resolve()

START = time.perf_counter()

checks = {}
versions = {}
warnings_record = []


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def passed(name):
    checks[name] = True
    print("PASS:", name, flush=True)


require(
    Path(sys.prefix).resolve() == PREFIX,
    "Unexpected Python environment"
)

require(
    platform.machine() == "arm64",
    "Unexpected Python architecture"
)

require(
    sys.version_info[:2] == (3, 12),
    "Unexpected Python runtime"
)

passed("native_arm64_python_runtime")


print("\n===== RUNTIME TEST A: PACKAGE IMPORTS =====", flush=True)

modules = {
    "scanpy": "scanpy",
    "anndata": "anndata",
    "numpy": "numpy",
    "scipy": "scipy",
    "pandas": "pandas",
    "h5py": "h5py",
    "scikit-learn": "sklearn",
    "scikit-image": "skimage",
    "numba": "numba",
    "llvmlite": "llvmlite",
    "umap-learn": "umap",
    "igraph": "igraph",
    "leidenalg": "leidenalg",
    "statsmodels": "statsmodels",
    "matplotlib": "matplotlib",
    "seaborn": "seaborn",
    "psutil": "psutil",
    "threadpoolctl": "threadpoolctl",
    "openpyxl": "openpyxl",
    "PyYAML": "yaml",
    "pytest": "pytest",
    "pip": "pip"
}

for distribution, module_name in modules.items():

    print("IMPORT:", module_name, flush=True)

    module = importlib.import_module(module_name)

    if getattr(module, "__file__", None):

        require(
            Path(module.__file__).resolve().is_relative_to(PREFIX),
            f"Package imported from outside target environment: {module_name}"
        )

    versions[distribution] = importlib.metadata.version(
        distribution
    )

    print(
        distribution,
        "=",
        versions[distribution],
        flush=True
    )

passed("all_22_python_package_imports")


import anndata as ad
import scanpy as sc
import numpy as np
import pandas as pd
import numba
import h5py
import psutil
import igraph
import leidenalg
import statsmodels.api as sm

from scipy import sparse

from threadpoolctl import (
    threadpool_limits,
    threadpool_info
)

from openpyxl import Workbook, load_workbook

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt

sc.settings.n_jobs = 2
numba.set_num_threads(2)

rng = np.random.default_rng(1803)

print("\n===== RUNTIME TEST B: NUMBA JIT =====", flush=True)


@numba.njit
def square_sum(values):

    result = 0

    for value in values:
        result += value * value

    return result


require(
    square_sum(
        np.arange(1, 6, dtype=np.int64)
    ) == 55,
    "Numba numerical result differs"
)

passed("numba_native_jit_compilation")


print("\n===== RUNTIME TEST C: SYNTHETIC SPARSE COUNTS =====", flush=True)

N_CELLS = 600
N_GENES = 400

truth = np.repeat(
    ["population_A", "population_B", "population_C"],
    N_CELLS // 3
)

# A small dense array is used only to generate this
# bounded synthetic fixture. Real expression matrices
# must not be converted to dense form.

rates = np.broadcast_to(
    rng.uniform(0.08, 0.9, N_GENES),
    (N_CELLS, N_GENES)
).copy()

for group in range(3):

    selected = (
        truth == [
            "population_A",
            "population_B",
            "population_C"
        ][group]
    )

    start = 20 + 40 * group

    rates[
        selected,
        start:start + 40
    ] += 3.5

rates *= rng.lognormal(
    mean=0,
    sigma=0.25,
    size=(N_CELLS, 1)
)

dense_fixture = rng.poisson(
    rates
).astype(np.int32)

counts = sparse.csr_matrix(
    dense_fixture
)

expected_totals = dense_fixture.sum(
    axis=1,
    dtype=np.int64
)

expected_detected = np.count_nonzero(
    dense_fixture,
    axis=1
)

expected_mitochondrial = dense_fixture[
    :, :12
].sum(axis=1)

require(
    np.all(expected_totals > 0),
    "Unexpected empty synthetic cells"
)

require(
    np.array_equal(
        np.asarray(counts.sum(axis=1)).ravel(),
        expected_totals
    ),
    "Sparse row sums differ"
)

require(
    np.array_equal(
        counts.getnnz(axis=1),
        expected_detected
    ),
    "Sparse detected-gene counts differ"
)

require(
    counts.dtype == np.int32
    and np.all(counts.data >= 0),
    "Invalid raw count values"
)

raw_total = int(counts.sum())

density = counts.nnz / (
    N_CELLS * N_GENES
)

del dense_fixture, rates

passed("sparse_integer_count_operations")


print("\n===== RUNTIME TEST D: ANNDATA CONSTRUCTION =====", flush=True)

gene_names = (
    [f"MT-SYN{i:03d}" for i in range(12)]
    +
    [
        f"SYN_GENE_{i:04d}"
        for i in range(12, N_GENES)
    ]
)

obs = pd.DataFrame(
    {
        "synthetic_population": pd.Categorical(truth),
        "synthetic_donor": pd.Categorical(
            [
                f"D{i % 6 + 1}"
                for i in range(N_CELLS)
            ]
        )
    },
    index=[
        f"SYN_CELL_{i:05d}"
        for i in range(N_CELLS)
    ]
)

var = pd.DataFrame(
    index=gene_names
)

var["mt"] = var.index.str.startswith("MT-")

adata = ad.AnnData(
    X=counts.copy(),
    obs=obs,
    var=var
)

adata.layers["counts"] = counts.copy()

require(
    adata.shape == (N_CELLS, N_GENES),
    "Unexpected AnnData dimensions"
)

require(
    adata.obs_names.is_unique
    and adata.var_names.is_unique,
    "Duplicate synthetic identifiers"
)

passed("anndata_sparse_construction")


print("\n===== RUNTIME TEST E: QUALITY CONTROL METRICS =====", flush=True)

sc.pp.calculate_qc_metrics(
    adata,
    qc_vars=["mt"],
    percent_top=None,
    log1p=False,
    inplace=True
)

require(
    np.array_equal(
        adata.obs["total_counts"].to_numpy(),
        expected_totals
    ),
    "QC total counts differ"
)

require(
    np.array_equal(
        adata.obs["n_genes_by_counts"].to_numpy(),
        expected_detected
    ),
    "QC detected-gene counts differ"
)

require(
    np.allclose(
        adata.obs["pct_counts_mt"].to_numpy(),
        100 * expected_mitochondrial / expected_totals,
        rtol=1e-5,
        atol=1e-6
    ),
    "QC mitochondrial percentages differ"
)

passed("independently_verified_qc_metrics")


print("\n===== RUNTIME TEST F: HDF5 ROUND-TRIP =====", flush=True)

raw_path = RUN / "synthetic_raw.h5ad"

adata.write_h5ad(
    raw_path,
    compression="gzip"
)

restored = ad.read_h5ad(raw_path)

require(
    restored.shape == adata.shape,
    "Round-trip matrix dimensions differ"
)

require(
    sparse.issparse(restored.X),
    "Sparse representation lost"
)

require(
    restored.X.dtype == counts.dtype,
    "Raw count dtype changed"
)

require(
    (restored.X != counts).nnz == 0,
    "Round-trip expression counts differ"
)

require(
    (restored.layers["counts"] != counts).nnz == 0,
    "Round-trip count layer differs"
)

require(
    restored.obs_names.equals(adata.obs_names)
    and restored.var_names.equals(adata.var_names),
    "Round-trip identifiers differ"
)

with h5py.File(raw_path, "r") as handle:

    require(
        "X" in handle
        and "layers" in handle,
        "Expected HDF5 groups missing"
    )

del restored

passed("lossless_sparse_h5ad_roundtrip")


print("\n===== RUNTIME TEST G: SCANPY PREPROCESSING =====", flush=True)

with threadpool_limits(limits=2):

    sc.pp.normalize_total(
        adata,
        target_sum=10000
    )

    normalised_totals = np.asarray(
        adata.X.sum(axis=1)
    ).ravel()

    require(
        np.allclose(
            normalised_totals,
            10000,
            rtol=1e-5,
            atol=0.1
        ),
        "Library-size normalisation differs"
    )

    require(
        sparse.issparse(adata.X),
        "Normalisation lost sparse representation"
    )

    passed("library_size_normalisation")

    sc.pp.log1p(adata)

    require(
        sparse.issparse(adata.X)
        and np.all(np.isfinite(adata.X.data)),
        "Invalid log-normalised expression"
    )

    require(
        (adata.layers["counts"] != counts).nnz == 0,
        "Original integer counts changed"
    )

    passed("log_transformation_and_raw_count_preservation")

    sc.pp.highly_variable_genes(
        adata,
        flavor="seurat",
        n_top_genes=150,
        subset=False
    )

    n_hvg = int(
        adata.var["highly_variable"].sum()
    )

    require(
        20 < n_hvg <= N_GENES,
        "Unexpected highly variable gene inventory"
    )

    print(
        "Highly variable genes:",
        n_hvg,
        flush=True
    )

    passed("highly_variable_gene_selection")


    print("\n===== RUNTIME TEST H: PCA =====", flush=True)

    sc.pp.pca(
        adata,
        n_comps=20,
        mask_var="highly_variable",
        zero_center=True,
        svd_solver="arpack",
        random_state=1803
    )

    require(
        adata.obsm["X_pca"].shape
        == (N_CELLS, 20),
        "Unexpected PCA dimensions"
    )

    require(
        np.all(
            np.isfinite(adata.obsm["X_pca"])
        ),
        "Nonfinite PCA coordinates"
    )

    passed("pca_runtime")


    print("\n===== RUNTIME TEST I: NEIGHBOURHOOD GRAPH =====", flush=True)

    sc.pp.neighbors(
        adata,
        n_neighbors=15,
        n_pcs=20,
        random_state=1803
    )

    graph = adata.obsp["connectivities"]

    require(
        sparse.issparse(graph),
        "Connectivity graph is not sparse"
    )

    require(
        graph.shape == (N_CELLS, N_CELLS)
        and graph.nnz > 0,
        "Invalid connectivity graph"
    )

    require(
        np.all(np.isfinite(graph.data))
        and np.all(graph.data >= 0),
        "Invalid connectivity graph values"
    )

    passed("sparse_neighbourhood_graph")


    print("\n===== RUNTIME TEST J: UMAP =====", flush=True)

    sc.tl.umap(
        adata,
        random_state=1803
    )

    require(
        adata.obsm["X_umap"].shape
        == (N_CELLS, 2),
        "Unexpected UMAP dimensions"
    )

    require(
        np.all(
            np.isfinite(adata.obsm["X_umap"])
        ),
        "Nonfinite UMAP coordinates"
    )

    passed("umap_embedding_runtime")


    print("\n===== RUNTIME TEST K: LEIDEN =====", flush=True)

    sc.tl.leiden(
        adata,
        resolution=0.5,
        random_state=1803,
        flavor="leidenalg",
        directed=False,
        n_iterations=2,
        key_added="leiden"
    )

    require(
        len(adata.obs["leiden"]) == N_CELLS,
        "Incomplete cluster assignment"
    )

    require(
        not adata.obs["leiden"].isna().any(),
        "Missing cluster labels"
    )

    n_clusters = int(
        adata.obs["leiden"].nunique()
    )

    require(
        1 <= n_clusters <= N_CELLS,
        "Invalid number of clusters"
    )

    print(
        "Leiden clusters:",
        n_clusters,
        flush=True
    )

    passed("leiden_clustering_runtime")


    print("\n===== RUNTIME TEST L: INTEGRATED SCRUBLET =====", flush=True)

    # Scrublet receives original counts, not log-normalised data.

    doublet_input = ad.AnnData(
        X=counts.copy(),
        obs=obs.copy(),
        var=var.copy()
    )

    sc.pp.scrublet(
        doublet_input,
        expected_doublet_rate=0.06,
        sim_doublet_ratio=2.0,
        n_prin_comps=10,
        use_approx_neighbors=False,
        threshold=0.2,
        random_state=1803,
        verbose=True
    )

    scores = doublet_input.obs[
        "doublet_score"
    ].to_numpy(dtype=float)

    predictions = doublet_input.obs[
        "predicted_doublet"
    ].to_numpy()

    require(
        scores.shape == (N_CELLS,),
        "Unexpected Scrublet score inventory"
    )

    require(
        np.all(np.isfinite(scores)),
        "Nonfinite Scrublet scores"
    )

    require(
        np.all(
            (scores >= 0) & (scores <= 1)
        ),
        "Scrublet scores outside expected range"
    )

    require(
        predictions.dtype.kind == "b",
        "Scrublet predictions are not Boolean"
    )

    adata.obs["doublet_score"] = scores
    adata.obs["predicted_doublet"] = predictions

    predicted_doublets = int(
        predictions.sum()
    )

    print(
        "Synthetic predicted doublets:",
        predicted_doublets,
        flush=True
    )

    print(
        "This verifies execution, not detection accuracy.",
        flush=True
    )

    del doublet_input

    passed("integrated_scrublet_runtime")


    print("\n===== RUNTIME TEST M: STATISTICAL LIBRARY =====", flush=True)

    x = np.arange(
        1, 11,
        dtype=float
    )

    y = 2 + 3 * x

    fitted = sm.OLS(
        y,
        sm.add_constant(x)
    ).fit()

    require(
        np.allclose(
            fitted.params,
            [2.0, 3.0],
            rtol=1e-8,
            atol=1e-8
        ),
        "Unexpected statistical model coefficients"
    )

    passed("statsmodels_numerical_runtime")


    print("\n===== RUNTIME TEST N: PSEUDOBULK SUM SMOKE TEST =====", flush=True)

    donor_labels = np.asarray(
        adata.obs["synthetic_donor"].astype(str)
    )

    pseudobulk = []

    for donor in sorted(set(donor_labels)):

        selected = donor_labels == donor

        donor_counts = np.asarray(
            adata.layers["counts"][selected].sum(
                axis=0,
                dtype=np.int64
            )
        ).ravel()

        pseudobulk.append(donor_counts)

    pseudobulk = np.stack(pseudobulk)

    require(
        pseudobulk.shape == (6, N_GENES),
        "Unexpected synthetic pseudobulk dimensions"
    )

    require(
        np.array_equal(
            pseudobulk.sum(axis=0),
            np.asarray(
                counts.sum(axis=0, dtype=np.int64)
            ).ravel()
        ),
        "Pseudobulk count conservation failure"
    )

    passed("synthetic_donor_count_conservation")

    observed_threadpools = threadpool_info()


print("\n===== RUNTIME TEST O: WORKBOOK SUPPORT =====", flush=True)

workbook_path = RUN / "synthetic_inventory.xlsx"

workbook = Workbook()

sheet = workbook.active

sheet.append(
    ["synthetic_sample", "synthetic_group"]
)

sheet.append(
    ["SYN001", "A"]
)

workbook.save(workbook_path)
workbook.close()

loaded = load_workbook(
    workbook_path,
    read_only=True,
    data_only=True
)

rows = list(
    loaded.active.values
)

loaded.close()

require(
    rows == [
        ("synthetic_sample", "synthetic_group"),
        ("SYN001", "A")
    ],
    "Synthetic workbook round-trip differs"
)

passed("openpyxl_workbook_roundtrip")


print("\n===== RUNTIME TEST P: HEADLESS VISUALISATION =====", flush=True)

figure, axes = plt.subplots(
    1, 2,
    figsize=(10, 4)
)

coordinates = adata.obsm["X_umap"]

for population in sorted(set(truth)):

    selected = truth == population

    axes[0].scatter(
        coordinates[selected, 0],
        coordinates[selected, 1],
        s=8,
        alpha=0.75,
        label=population
    )

axes[0].set_title(
    "Synthetic population structure"
)

axes[0].set_xlabel("UMAP 1")
axes[0].set_ylabel("UMAP 2")
axes[0].legend(fontsize=7)

cluster_labels = adata.obs[
    "leiden"
].astype(str).to_numpy()

for cluster in sorted(set(cluster_labels)):

    selected = cluster_labels == cluster

    axes[1].scatter(
        coordinates[selected, 0],
        coordinates[selected, 1],
        s=8,
        alpha=0.75,
        label=cluster
    )

axes[1].set_title(
    "Synthetic Leiden clusters"
)

axes[1].set_xlabel("UMAP 1")
axes[1].set_ylabel("UMAP 2")
axes[1].legend(fontsize=7)

figure.suptitle(
    "ImmuneGenomics Atlas — Runtime Smoke Test"
)

figure.tight_layout()

figure_path = RUN / "synthetic_runtime_umap.png"

figure.savefig(
    figure_path,
    dpi=160,
    bbox_inches="tight"
)

plt.close(figure)

require(
    figure_path.is_file()
    and figure_path.stat().st_size > 1000,
    "Synthetic figure generation failed"
)

passed("headless_scientific_visualisation")


print("\n===== RUNTIME TEST Q: FINAL COUNT PROTECTION =====", flush=True)

require(
    sparse.issparse(adata.X),
    "Final normalised matrix is not sparse"
)

require(
    (adata.layers["counts"] != counts).nnz == 0,
    "Raw expression layer changed"
)

require(
    int(adata.layers["counts"].sum()) == raw_total,
    "Raw expression count total changed"
)

final_path = RUN / "synthetic_processed.h5ad"

adata.write_h5ad(
    final_path,
    compression="gzip"
)

final = ad.read_h5ad(final_path)

require(
    final.shape == adata.shape,
    "Processed H5AD dimensions differ"
)

require(
    sparse.issparse(final.X),
    "Processed sparse representation lost"
)

require(
    (final.layers["counts"] != counts).nnz == 0,
    "Processed count layer differs"
)

require(
    np.allclose(
        final.obsm["X_umap"],
        adata.obsm["X_umap"]
    ),
    "Processed UMAP persistence failed"
)

require(
    final.obs["leiden"].astype(str).tolist()
    == adata.obs["leiden"].astype(str).tolist(),
    "Processed cluster assignments differ"
)

passed("processed_h5ad_and_raw_count_preservation")


print("\n===== RUNTIME TEST R: RESOURCE REPORT =====", flush=True)

process = psutil.Process()

# On macOS ru_maxrss is reported in bytes.
peak_rss = resource.getrusage(
    resource.RUSAGE_SELF
).ru_maxrss

threadpool_summary = [
    {
        "internal_api": item.get("internal_api"),
        "user_api": item.get("user_api"),
        "num_threads": item.get("num_threads")
    }
    for item in observed_threadpools
]

report = {
    "status": "single_cell_analytical_smoke_test_passed",
    "synthetic_data_only": True,
    "python_version": sys.version.split()[0],
    "architecture": platform.machine(),
    "imported_package_versions": versions,
    "successful_checks": len(checks),
    "checks": checks,
    "synthetic_cells": N_CELLS,
    "synthetic_genes": N_GENES,
    "synthetic_donors": 6,
    "synthetic_populations": 3,
    "raw_total_counts": raw_total,
    "matrix_density": float(density),
    "highly_variable_genes": n_hvg,
    "pca_components": 20,
    "neighbourhood_graph_nonzeros": int(graph.nnz),
    "umap_dimensions": 2,
    "leiden_clusters": n_clusters,
    "scrublet_predicted_doublets": predicted_doublets,
    "scrublet_accuracy_established": False,
    "scrublet_threshold_is_synthetic_only": True,
    "requested_threads": 2,
    "numba_threads": numba.get_num_threads(),
    "observed_threadpools": threadpool_summary,
    "peak_process_rss_mib": round(
        peak_rss / 1024**2, 2
    ),
    "final_process_rss_mib": round(
        process.memory_info().rss / 1024**2, 2
    ),
    "elapsed_seconds": round(
        time.perf_counter() - START, 3
    ),
    "full_real_data_memory_validated": False,
    "biological_analysis_performed": False,
    "disease_inference_approved": False
}

(RUN / "runtime_results.json").write_text(
    json.dumps(
        report,
        indent=2,
        allow_nan=False
    ) + "\n",
    encoding="utf-8"
)

print(json.dumps(report, indent=2), flush=True)

print(
    "PASS: All analytical runtime smoke tests completed.",
    flush=True
)
