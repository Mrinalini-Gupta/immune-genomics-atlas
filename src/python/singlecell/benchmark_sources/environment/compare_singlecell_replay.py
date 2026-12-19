
import json
import sys

from pathlib import Path

import anndata as ad
import numpy as np

from scipy import sparse
from sklearn.metrics import adjusted_rand_score

original = Path(sys.argv[1])
replay = Path(sys.argv[2])
destination = Path(sys.argv[3])

checks = {}


def require(condition, message):

    if not condition:
        raise RuntimeError(message)


def passed(name):

    checks[name] = True
    print("PASS:", name, flush=True)


def sparse_equal(a, b):

    return (
        sparse.issparse(a)
        and sparse.issparse(b)
        and a.shape == b.shape
        and (a != b).nnz == 0
    )


def sparse_max_difference(a, b):

    require(
        sparse.issparse(a)
        and sparse.issparse(b)
        and a.shape == b.shape,
        "Incompatible sparse matrices"
    )

    delta = (a - b).tocsr()

    if delta.nnz == 0:
        return 0.0

    require(
        np.all(np.isfinite(delta.data)),
        "Nonfinite matrix difference"
    )

    return float(
        np.max(np.abs(delta.data))
    )


a = ad.read_h5ad(
    original / "synthetic_raw.h5ad"
)

b = ad.read_h5ad(
    replay / "synthetic_raw.h5ad"
)

require(
    a.shape == b.shape == (600, 400),
    "Synthetic raw matrix dimensions differ"
)

passed("raw_matrix_dimensions")


require(
    a.obs_names.equals(b.obs_names)
    and a.var_names.equals(b.var_names),
    "Cell or gene identifiers differ"
)

passed("cell_and_gene_identifiers")


require(
    a.X.dtype == b.X.dtype
    and sparse_equal(a.X, b.X),
    "Original raw counts differ"
)

passed("exact_raw_count_matrix")


require(
    sparse_equal(
        a.layers["counts"],
        b.layers["counts"]
    ),
    "Original count layers differ"
)

passed("exact_raw_count_layer")


for field in [
    "synthetic_population",
    "synthetic_donor"
]:

    require(
        a.obs[field].astype(str).tolist()
        == b.obs[field].astype(str).tolist(),
        f"Synthetic truth labels differ: {field}"
    )

passed("synthetic_truth_labels")


for field in [
    "total_counts",
    "n_genes_by_counts"
]:

    require(
        np.array_equal(
            a.obs[field].to_numpy(),
            b.obs[field].to_numpy()
        ),
        f"QC metric differs: {field}"
    )

require(
    np.allclose(
        a.obs["pct_counts_mt"].to_numpy(),
        b.obs["pct_counts_mt"].to_numpy(),
        rtol=1e-7,
        atol=1e-7
    ),
    "Mitochondrial percentages differ"
)

passed("quality_control_metrics")

del a, b


a = ad.read_h5ad(
    original / "synthetic_processed.h5ad"
)

b = ad.read_h5ad(
    replay / "synthetic_processed.h5ad"
)

require(
    a.shape == b.shape == (600, 400)
    and a.obs_names.equals(b.obs_names)
    and a.var_names.equals(b.var_names),
    "Processed expression identities differ"
)

passed("processed_matrix_identities")


require(
    sparse_equal(
        a.layers["counts"],
        b.layers["counts"]
    ),
    "Processed raw count layers differ"
)

passed("processed_raw_count_preservation")


normalised_difference = sparse_max_difference(
    a.X, b.X
)

require(
    normalised_difference <= 1e-5,
    "Normalised expression differs beyond tolerance"
)

passed("normalised_expression_agreement")


require(
    np.array_equal(
        a.var["highly_variable"].to_numpy(),
        b.var["highly_variable"].to_numpy()
    ),
    "Highly variable gene selection differs"
)

passed("identical_highly_variable_genes")


original_clusters = (
    a.obs["leiden"].astype(str).to_numpy()
)

replay_clusters = (
    b.obs["leiden"].astype(str).to_numpy()
)

replay_ari = float(
    adjusted_rand_score(
        original_clusters,
        replay_clusters
    )
)

require(
    np.isclose(
        replay_ari, 1.0,
        rtol=0,
        atol=1e-12
    ),
    "Fresh clustering partition differs"
)

passed("identical_cluster_partition")


original_truth = (
    a.obs["synthetic_population"]
    .astype(str).to_numpy()
)

replay_truth = (
    b.obs["synthetic_population"]
    .astype(str).to_numpy()
)

original_truth_ari = float(
    adjusted_rand_score(
        original_truth,
        original_clusters
    )
)

replay_truth_ari = float(
    adjusted_rand_score(
        replay_truth,
        replay_clusters
    )
)

require(
    np.isclose(
        original_truth_ari,
        replay_truth_ari,
        rtol=0,
        atol=1e-12
    ),
    "Clustering truth agreement differs"
)

passed("reproduced_clustering_truth_agreement")


scores_a = a.obs[
    "doublet_score"
].to_numpy(dtype=float)

scores_b = b.obs[
    "doublet_score"
].to_numpy(dtype=float)

require(
    np.allclose(
        scores_a,
        scores_b,
        rtol=1e-7,
        atol=1e-8
    ),
    "Scrublet scores differ"
)

passed("scrublet_score_agreement")


require(
    np.array_equal(
        a.obs["predicted_doublet"].to_numpy(),
        b.obs["predicted_doublet"].to_numpy()
    ),
    "Predicted doublet labels differ"
)

passed("identical_doublet_predictions")


for key, expected_shape in [
    ("X_pca", (600, 20)),
    ("X_umap", (600, 2))
]:

    require(
        a.obsm[key].shape
        == b.obsm[key].shape
        == expected_shape,
        f"Embedding dimensions differ: {key}"
    )

    require(
        np.all(np.isfinite(a.obsm[key]))
        and np.all(np.isfinite(b.obsm[key])),
        f"Nonfinite embedding coordinates: {key}"
    )

passed("finite_embedding_dimensions")


pca_difference = float(
    np.max(
        np.abs(
            a.obsm["X_pca"] - b.obsm["X_pca"]
        )
    )
)

umap_difference = float(
    np.max(
        np.abs(
            a.obsm["X_umap"] - b.obsm["X_umap"]
        )
    )
)

graph_difference = sparse_max_difference(
    a.obsp["connectivities"],
    b.obsp["connectivities"]
)

report = {
    "status": "numerical_replay_comparison_passed",
    "checks": checks,
    "checks_passed": len(checks),
    "raw_counts_exactly_reproduced": True,
    "raw_count_total": int(
        b.layers["counts"].sum()
    ),
    "normalised_expression_max_abs_difference":
        normalised_difference,
    "hvg_sets_identical": True,
    "original_vs_replay_cluster_ari":
        replay_ari,
    "original_clustering_vs_truth_ari":
        original_truth_ari,
    "replay_clustering_vs_truth_ari":
        replay_truth_ari,
    "scrublet_max_abs_score_difference":
        float(np.max(np.abs(scores_a - scores_b))),
    "doublet_predictions_identical": True,
    "pca_coordinate_max_abs_difference":
        pca_difference,
    "umap_coordinate_max_abs_difference":
        umap_difference,
    "connectivity_graph_max_abs_difference":
        graph_difference,
    "coordinate_differences_are_diagnostic_only": True,
    "byte_identical_h5ad_required": False,
    "scrublet_detection_accuracy_established": False,
    "real_data_analysis_performed": False
}

destination.write_text(
    json.dumps(
        report,
        indent=2,
        allow_nan=False
    ) + "\n",
    encoding="utf-8"
)

print(json.dumps(report, indent=2))

print(
    "PASS: Independent numerical replay comparison completed."
)
