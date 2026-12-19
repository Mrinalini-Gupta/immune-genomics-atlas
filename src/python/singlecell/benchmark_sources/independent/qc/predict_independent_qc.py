
import json
import platform
import resource
import sys
import time

from pathlib import Path

import anndata as ad
import scanpy as sc
import numpy as np
import pandas as pd
import numba

from scipy import sparse
from threadpoolctl import threadpool_limits

INPUT = Path(sys.argv[1])
RUN = Path(sys.argv[2])
PREFIX = Path(sys.argv[3])

START = time.perf_counter()

def require(condition, message):
    if not condition:
        raise RuntimeError(message)

require(
    Path(sys.prefix).resolve() == PREFIX.resolve(),
    "Incorrect analytical environment"
)

require(
    platform.machine() == "arm64",
    "Incorrect architecture"
)

cfg = json.loads(
    (RUN / "qc_configuration.json").read_text()
)

sc.settings.n_jobs = 2
numba.set_num_threads(2)

print("\n===== PREDICTION A: LOAD EXPRESSION COUNTS =====")

adata = ad.read_h5ad(INPUT)
X = adata.X

require(
    sparse.isspmatrix_csr(X)
    and X.dtype == np.int32
    and X.shape == (9540, 3000)
    and X.has_canonical_format
    and np.all(X.data > 0),
    "Invalid raw count matrix"
)

require(
    int(X.sum(dtype=np.int64)) == 6600308,
    "Incorrect original count total"
)

require(
    set(adata.obs.columns) == {
        "donor_id", "disease_group", "technical_batch"
    }
    and set(adata.var.columns) == {"mt"},
    "Unexpected analytical metadata"
)

require(
    adata.obs_names.is_unique
    and adata.var_names.is_unique,
    "Duplicate identifiers"
)

print("PASS: Sparse integer counts loaded.")
print("PASS: Ground-truth labels absent.")

print("\n===== PREDICTION B: QUALITY-CONTROL METRICS =====")

sc.pp.calculate_qc_metrics(
    adata,
    qc_vars=["mt"],
    percent_top=None,
    log1p=False,
    inplace=True
)

totals = np.asarray(
    X.sum(axis=1, dtype=np.int64)
).ravel()

genes = X.getnnz(axis=1)

mito = np.asarray(
    X[:, adata.var["mt"].to_numpy(dtype=bool)]
    .sum(axis=1, dtype=np.int64)
).ravel()

require(np.all(totals > 0), "Empty droplets")

mt_pct = 100 * mito / totals

require(
    np.array_equal(totals, adata.obs["total_counts"])
    and np.array_equal(genes, adata.obs["n_genes_by_counts"])
    and np.allclose(
        mt_pct, adata.obs["pct_counts_mt"],
        rtol=1e-6, atol=1e-6
    ),
    "QC metric verification failed"
)

pred = adata.obs[
    ["donor_id", "disease_group", "technical_batch"]
].copy()

pred["total_counts"] = totals
pred["detected_genes"] = genes
pred["mitochondrial_percent"] = mt_pct

pred["flag_low_counts"] = False
pred["flag_low_genes"] = False
pred["flag_high_mitochondrial"] = (
    mt_pct > cfg["maximum_mitochondrial_percent"]
)

pred["doublet_score"] = np.nan
pred["doublet_scored"] = False
pred["flag_doublet"] = False

donors = pred["donor_id"].astype(str).to_numpy()
donor_ids = sorted(set(donors))

require(len(donor_ids) == 18, "Incorrect donor count")

def robust_lower(values):
    z = np.log1p(values.astype(float))
    median = float(np.median(z))
    mad = float(np.median(np.abs(z - median)))

    if mad == 0:
        return 0.0, median, mad

    lower = max(
        0,
        median
        - cfg["mad_multiplier"]
        * cfg["mad_consistency_factor"]
        * mad
    )

    return float(np.expm1(lower)), median, mad

print("\n===== PREDICTION C: DONOR-SPECIFIC QC FILTERS =====")

threshold_rows = []

for donor in donor_ids:
    selected = donors == donor

    require(
        int(selected.sum()) == 530,
        "Unexpected donor size"
    )

    count_floor, count_center, count_mad = robust_lower(
        totals[selected]
    )

    gene_floor, gene_center, gene_mad = robust_lower(
        genes[selected]
    )

    pred.loc[selected, "flag_low_counts"] = (
        totals[selected] < count_floor
    )

    pred.loc[selected, "flag_low_genes"] = (
        genes[selected] < gene_floor
    )

    threshold_rows.append({
        "donor_id": donor,
        "minimum_counts": count_floor,
        "minimum_detected_genes": gene_floor,
        "count_log_median": count_center,
        "count_log_mad": count_mad,
        "gene_log_median": gene_center,
        "gene_log_mad": gene_mad,
        "maximum_mitochondrial_percent": 10.0
    })

    print(
        donor,
        "| Count threshold:", round(count_floor, 2),
        "| Gene threshold:", round(gene_floor, 2),
        flush=True
    )

pred["flag_low_complexity"] = (
    pred["flag_low_counts"] | pred["flag_low_genes"]
)

pred["flag_basic_qc"] = (
    pred["flag_low_complexity"]
    | pred["flag_high_mitochondrial"]
)

pd.DataFrame(threshold_rows).to_csv(
    RUN / "donor_qc_thresholds.tsv",
    sep="\t", index=False
)

print(
    "Basic QC exclusions:",
    int(pred["flag_basic_qc"].sum())
)

print("\n===== PREDICTION D: DONOR-SPECIFIC SCRUBLET =====")

doublet_rows = []

with threadpool_limits(limits=2):

    for donor in donor_ids:

        indices = np.flatnonzero(
            (donors == donor)
            & ~pred["flag_basic_qc"].to_numpy(dtype=bool)
        )

        require(
            len(indices) >= 100,
            f"Insufficient droplets: {donor}"
        )

        sample = ad.AnnData(
            X=X[indices].copy(),
            obs=adata.obs.iloc[indices][["donor_id"]].copy(),
            var=adata.var[["mt"]].copy()
        )

        print(
            "\nSCRUBLET:", donor,
            "| Eligible droplets:", len(indices),
            flush=True
        )

        sc.pp.scrublet(
            sample,
            expected_doublet_rate=cfg["expected_doublet_rate"],
            sim_doublet_ratio=cfg["sim_doublet_ratio"],
            n_prin_comps=cfg["scrublet_pca_components"],
            use_approx_neighbors=False,
            threshold=cfg["scrublet_threshold"],
            random_state=cfg["seed"],
            verbose=False
        )

        require(
            sample.obs_names.equals(adata.obs_names[indices]),
            "Scrublet changed cell identities"
        )

        scores = sample.obs["doublet_score"].to_numpy(dtype=float)
        calls = sample.obs["predicted_doublet"].to_numpy()

        require(
            scores.shape == (len(indices),)
            and np.all(np.isfinite(scores))
            and np.all((scores >= 0) & (scores <= 1)),
            "Invalid doublet scores"
        )

        require(
            calls.dtype.kind == "b"
            and np.array_equal(
                calls, scores > cfg["scrublet_threshold"]
            ),
            "Invalid doublet calls"
        )

        pred.loc[sample.obs_names, "doublet_score"] = scores
        pred.loc[sample.obs_names, "doublet_scored"] = True
        pred.loc[sample.obs_names, "flag_doublet"] = calls

        doublet_rows.append({
            "donor_id": donor,
            "eligible_droplets": len(indices),
            "predicted_doublets": int(calls.sum()),
            "predicted_doublet_fraction": float(calls.mean()),
            "median_doublet_score": float(np.median(scores)),
            "maximum_doublet_score": float(scores.max()),
            "threshold": cfg["scrublet_threshold"]
        })

        print(
            "PASS:", donor,
            "| Predicted doublets:", int(calls.sum()),
            "| Maximum score:", round(float(scores.max()), 4),
            flush=True
        )

        del sample

require(
    np.array_equal(
        pred["doublet_scored"].to_numpy(),
        ~pred["flag_basic_qc"].to_numpy()
    ),
    "Incomplete Scrublet scoring"
)

require(
    pred.loc[
        ~pred["doublet_scored"], "doublet_score"
    ].isna().all(),
    "Unexpected scores for excluded cells"
)

pd.DataFrame(doublet_rows).to_csv(
    RUN / "donor_scrublet_summary.tsv",
    sep="\t", index=False
)

print("\n===== PREDICTION E: FREEZE FILTERING DECISIONS =====")

pred["exclude"] = (
    pred["flag_basic_qc"] | pred["flag_doublet"]
)

pred["retain"] = ~pred["exclude"]

keep = pred["retain"].to_numpy(dtype=bool)

require(
    0 < int(keep.sum()) < 9540,
    "Unexpected retained cohort size"
)

pred.index.name = "cell_id"

pred.to_csv(
    RUN / "qc_predictions.tsv",
    sep="\t"
)

require(
    pred.loc[pred["retain"], "donor_id"].nunique() == 18,
    "A donor was completely excluded"
)

filtered = ad.AnnData(
    X=X[keep].copy(),
    obs=pred.loc[pred["retain"], [
        "donor_id",
        "disease_group",
        "technical_batch",
        "total_counts",
        "detected_genes",
        "mitochondrial_percent",
        "doublet_score"
    ]].copy(),
    var=adata.var[["mt"]].copy()
)

filtered.uns["synthetic_data"] = True
filtered.uns["qc_seed"] = cfg["seed"]

original_total = int(X.sum(dtype=np.int64))
retained_total = int(filtered.X.sum(dtype=np.int64))
excluded_total = int(X[~keep].sum(dtype=np.int64))

require(
    retained_total + excluded_total == original_total,
    "Count conservation failed"
)

require(
    filtered.X.dtype == np.int32
    and sparse.isspmatrix_csr(filtered.X)
    and (filtered.X != X[keep]).nnz == 0,
    "Retained raw counts changed"
)

filtered.write_h5ad(
    RUN / "synthetic_qc_filtered.h5ad",
    compression="gzip"
)

restored = ad.read_h5ad(
    RUN / "synthetic_qc_filtered.h5ad"
)

require(
    sparse.isspmatrix_csr(restored.X)
    and restored.X.dtype == np.int32
    and (restored.X != filtered.X).nnz == 0
    and restored.obs_names.equals(filtered.obs_names)
    and restored.var_names.equals(filtered.var_names),
    "Filtered H5AD round-trip failed"
)

report = {
    "status": "synthetic_qc_prediction_completed",
    "synthetic_only": True,
    "original_droplets": 9540,
    "genes": 3000,
    "donors": 18,
    "low_count_flags": int(pred["flag_low_counts"].sum()),
    "low_gene_flags": int(pred["flag_low_genes"].sum()),
    "low_complexity_flags": int(pred["flag_low_complexity"].sum()),
    "high_mitochondrial_flags": int(
        pred["flag_high_mitochondrial"].sum()
    ),
    "basic_qc_exclusions": int(pred["flag_basic_qc"].sum()),
    "scrublet_scored": int(pred["doublet_scored"].sum()),
    "scrublet_predicted_doublets": int(pred["flag_doublet"].sum()),
    "excluded_droplets": int(pred["exclude"].sum()),
    "retained_droplets": int(keep.sum()),
    "original_raw_counts": original_total,
    "retained_raw_counts": retained_total,
    "excluded_raw_counts": excluded_total,
    "raw_count_conservation_verified": True,
    "all_donors_retained": True,
    "exact_sparse_roundtrip": True,
    "ground_truth_loaded": False,
    "peak_process_rss_mib": round(
        resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        / 1024**2, 2
    ),
    "elapsed_seconds": round(time.perf_counter() - START, 3)
}

(RUN / "qc_prediction_results.json").write_text(
    json.dumps(report, indent=2, allow_nan=False) + "\n"
)

print(json.dumps(report, indent=2))
print("PASS: QC predictions completed without loading truth.")
