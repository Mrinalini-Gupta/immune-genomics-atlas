
import json
import platform
import resource
import sys
import time

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from scipy import sparse

RUN = Path(sys.argv[1])
PREFIX = Path(sys.argv[2])

START = time.perf_counter()


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


require(
    Path(sys.prefix).resolve() == PREFIX.resolve(),
    "Unexpected analytical runtime"
)

require(
    platform.machine() == "arm64",
    "Expected native ARM64 runtime"
)


SEED = 180421

rng = np.random.default_rng(SEED)

N_GENES = 3000
N_DONORS = 18
CELLS_PER_DONOR = 500
N_CELLS = N_DONORS * CELLS_PER_DONOR

GROUPS = ["RA", "PsA", "HC"]

CELL_TYPES = [
    "Macrophage",
    "Monocyte",
    "T_cell",
    "B_cell",
    "Fibroblast",
    "Endothelial"
]

GROUP_PROPORTIONS = {
    "RA": [0.30, 0.15, 0.20, 0.08, 0.20, 0.07],
    "PsA": [0.20, 0.18, 0.25, 0.08, 0.20, 0.09],
    "HC": [0.15, 0.10, 0.25, 0.10, 0.25, 0.15]
}

DIRICHLET_CONCENTRATION = 120.0
DONOR_LOG_SD = 0.40
CELL_LIBRARY_LOG_SD = 0.50
MARKER_FOLD_CHANGE = 8.0
BATCH_FOLD_CHANGE = 1.5
CHUNK_SIZE = 128

print("\n===== SIMULATION A: GENE ARCHITECTURE =====")

gene_ids = [
    f"MT-SYN{i+1:03d}" if i < 20
    else f"SYN_GENE_{i+1:05d}"
    for i in range(N_GENES)
]

mitochondrial = np.arange(20)

marker_indices = {
    cell_type: np.arange(
        20 + 40 * k,
        20 + 40 * (k + 1)
    )
    for k, cell_type in enumerate(CELL_TYPES)
}

ra_up = np.arange(260, 290)
ra_down = np.arange(290, 320)

batch_up = np.arange(320, 350)
batch_down = np.arange(350, 380)

markers = np.concatenate(
    list(marker_indices.values())
)

special = np.concatenate([
    mitochondrial,
    markers,
    ra_up,
    ra_down,
    batch_up,
    batch_down
])

require(
    len(special) == len(np.unique(special)),
    "Ground-truth gene sets overlap"
)

baseline = np.clip(
    rng.lognormal(
        mean=-2.0,
        sigma=1.0,
        size=N_GENES
    ),
    0.005,
    5.0
)

# Increase baseline expression of planted DE genes
# so the benchmark includes testable biological signals.

baseline[ra_up] = 0.7
baseline[ra_down] = 0.7

# Gene-specific Gamma-Poisson dispersion:
# variance = mean + dispersion * mean**2.

dispersion = rng.uniform(
    0.15, 0.60,
    size=N_GENES
)

marker_truth = np.full(
    N_GENES, "", dtype=object
)

for cell_type, indices in marker_indices.items():
    marker_truth[indices] = cell_type

ra_log2fc = np.zeros(N_GENES)
ra_log2fc[ra_up] = 1.0
ra_log2fc[ra_down] = -1.0

batch_log2fc = np.zeros(N_GENES)

batch_log2fc[batch_up] = np.log2(
    BATCH_FOLD_CHANGE
)

batch_log2fc[batch_down] = -np.log2(
    BATCH_FOLD_CHANGE
)

gene_truth = pd.DataFrame({
    "gene_id": gene_ids,
    "mitochondrial": np.arange(N_GENES) < 20,
    "marker_population": marker_truth,
    "ra_macrophage_log2fc": ra_log2fc,
    "batch_B_log2fc": batch_log2fc,
    "baseline_mean": baseline,
    "dispersion": dispersion
})

print("Simulated genes:", N_GENES)
print("Mitochondrial genes:", len(mitochondrial))
print("Cell-type markers:", len(markers))
print("RA macrophage upregulated genes:", len(ra_up))
print("RA macrophage downregulated genes:", len(ra_down))
print("Technical batch genes:", len(batch_up) + len(batch_down))


print("\n===== SIMULATION B: DONOR STRUCTURE =====")

donor_records = []
cell_records = []
truth_records = []
count_blocks = []

donor_gene_factors = []

for group_index, group in enumerate(GROUPS):

    for replicate in range(6):

        donor_index = group_index * 6 + replicate

        donor_id = f"SYN_D{donor_index + 1:03d}"

        batch = "A" if replicate % 2 == 0 else "B"

        expected_proportions = np.asarray(
            GROUP_PROPORTIONS[group]
        )

        donor_proportions = rng.dirichlet(
            expected_proportions
            * DIRICHLET_CONCENTRATION
        )

        types = rng.choice(
            len(CELL_TYPES),
            size=CELLS_PER_DONOR,
            p=donor_proportions
        )

        donor_effect = rng.lognormal(
            mean=-(DONOR_LOG_SD ** 2) / 2,
            sigma=DONOR_LOG_SD,
            size=N_GENES
        )

        donor_gene_factors.append(donor_effect)

        donor_depth = float(
            rng.lognormal(
                mean=0,
                sigma=0.15
            )
        )

        cell_depth = rng.lognormal(
            mean=-(CELL_LIBRARY_LOG_SD ** 2) / 2,
            sigma=CELL_LIBRARY_LOG_SD,
            size=CELLS_PER_DONOR
        ) * donor_depth

        cell_depth *= np.asarray([1.35, 1.15, 0.85, 0.75, 1.10, 0.90])[types]

        composition = np.bincount(
            types,
            minlength=len(CELL_TYPES)
        )

        require(
            np.all(composition > 0),
            f"Missing population in synthetic donor: {donor_id}"
        )

        donor_record = {
            "donor_id": donor_id,
            "disease_group": group,
            "technical_batch": batch,
            "simulated_cells": CELLS_PER_DONOR,
            "donor_depth_factor": donor_depth
        }

        for k, cell_type in enumerate(CELL_TYPES):

            donor_record[
                f"probability_{cell_type}"
            ] = float(donor_proportions[k])

            donor_record[
                f"observed_cells_{cell_type}"
            ] = int(composition[k])

        donor_records.append(donor_record)


        # Generate small blocks to bound memory usage.
        # The full expression matrix is never dense.

        for start in range(
            0, CELLS_PER_DONOR, CHUNK_SIZE
        ):

            stop = min(
                start + CHUNK_SIZE,
                CELLS_PER_DONOR
            )

            chunk_types = types[start:stop]
            chunk_depth = cell_depth[start:stop]

            mean = (
                chunk_depth[:, None]
                * baseline[None, :]
                * donor_effect[None, :]
            )

            for k, cell_type in enumerate(CELL_TYPES):

                selected = np.flatnonzero(
                    chunk_types == k
                )

                mean[np.ix_(
                    selected,
                    marker_indices[cell_type]
                )] *= MARKER_FOLD_CHANGE

            # Disease-associated expression is planted
            # only in RA macrophages.

            if group == "RA":

                macrophages = np.flatnonzero(
                    chunk_types == 0
                )

                mean[np.ix_(
                    macrophages, ra_up
                )] *= 2.0

                mean[np.ix_(
                    macrophages, ra_down
                )] *= 0.5

            if batch == "B":

                mean[:, batch_up] *= BATCH_FOLD_CHANGE
                mean[:, batch_down] /= BATCH_FOLD_CHANGE

            # Gamma-Poisson representation of NB counts.

            latent_rates = rng.gamma(
                shape=1.0 / dispersion[None, :],
                scale=mean * dispersion[None, :]
            )

            simulated = rng.poisson(latent_rates)

            require(
                np.max(simulated) <= np.iinfo(np.int32).max,
                "Synthetic count overflow"
            )

            count_blocks.append(
                sparse.csr_matrix(
                    simulated.astype(np.int32)
                )
            )

            del mean, latent_rates, simulated


        for i in range(CELLS_PER_DONOR):

            cell_id = (
                f"{donor_id}_CELL_{i+1:04d}"
            )

            cell_records.append({
                "cell_id": cell_id,
                "donor_id": donor_id,
                "disease_group": group,
                "technical_batch": batch
            })

            truth_records.append({
                "cell_id": cell_id,
                "donor_id": donor_id,
                "true_cell_type": CELL_TYPES[types[i]],
                "true_doublet": False,
                "artificial_low_quality": False,
                "cell_depth_factor": float(cell_depth[i])
            })

        print(
            "GENERATED:",
            donor_id,
            "|", group,
            "| Batch", batch,
            "| Cells:", CELLS_PER_DONOR,
            flush=True
        )


print("\n===== SIMULATION C: SPARSE MATRIX ASSEMBLY =====")

counts = sparse.vstack(
    count_blocks,
    format="csr",
    dtype=np.int32
)

del count_blocks

counts.sum_duplicates()
counts.sort_indices()
counts.eliminate_zeros()

require(
    counts.shape == (N_CELLS, N_GENES),
    "Unexpected count matrix dimensions"
)

require(
    counts.dtype == np.int32,
    "Unexpected integer count dtype"
)

require(
    np.all(counts.data > 0),
    "Invalid stored count values"
)

library_sizes = np.asarray(
    counts.sum(axis=1, dtype=np.int64)
).ravel()

detected_genes = counts.getnnz(axis=1)

require(
    np.all(library_sizes > 0),
    "Empty synthetic cells detected"
)

require(
    np.all(detected_genes > 0),
    "Synthetic cells without expressed genes"
)

print("Matrix dimensions:", counts.shape)
print("Sparse format:", counts.format)
print("Count dtype:", counts.dtype)
print("Nonzero entries:", counts.nnz)
print("Original counts:", int(counts.sum(dtype=np.int64)))


print("\n===== SIMULATION D: VERIFY EXPERIMENTAL DESIGN =====")

donors = pd.DataFrame(donor_records)

obs = pd.DataFrame(
    cell_records
).set_index("cell_id")

truth = pd.DataFrame(truth_records)

require(
    donors["donor_id"].is_unique,
    "Duplicate donor identifiers"
)

require(
    obs.index.is_unique,
    "Duplicate cell identifiers"
)

require(
    truth["cell_id"].is_unique,
    "Duplicate ground-truth cell identifiers"
)

require(
    len(donors) == 18 and len(obs) == 9000,
    "Incorrect synthetic cohort inventory"
)

require(
    set(obs["donor_id"]) == set(donors["donor_id"]),
    "Cell and donor inventories differ"
)

require(
    (obs.groupby("donor_id").size() == 500).all(),
    "Incorrect number of cells per donor"
)

design_table = pd.crosstab(
    donors["disease_group"],
    donors["technical_batch"]
).reindex(
    index=GROUPS,
    columns=["A", "B"],
    fill_value=0
)

require(
    np.all(design_table.to_numpy() == 3),
    "Disease-by-batch design is not balanced"
)

design = np.column_stack([
    np.ones(N_DONORS),
    (donors["disease_group"] == "RA").astype(int),
    (donors["disease_group"] == "PsA").astype(int),
    (donors["technical_batch"] == "B").astype(int)
])

design_rank = int(
    np.linalg.matrix_rank(design)
)

require(
    design_rank == 4,
    "Synthetic disease-by-batch design is rank deficient"
)

print("\nDonor counts by disease and batch:")
print(design_table.to_string())

print(
    "Design matrix rank:",
    design_rank,
    "/ 4"
)

print(
    "Nominal residual degrees of freedom:",
    N_DONORS - design_rank
)


print("\n===== SIMULATION E: SAVE SEPARATE GROUND TRUTH =====")

for field in [
    "donor_id",
    "disease_group",
    "technical_batch"
]:
    obs[field] = pd.Categorical(obs[field])

var = pd.DataFrame(
    {
        "mt": np.arange(N_GENES) < 20
    },
    index=pd.Index(
        gene_ids,
        name="gene_id"
    )
)

adata = ad.AnnData(
    X=counts,
    obs=obs,
    var=var
)

adata.uns["synthetic_data"] = True
adata.uns["simulation_seed"] = SEED

# Cell identity, marker classes and planted DE effects
# are NOT attached to the analytical expression object.

require(
    "true_cell_type" not in adata.obs,
    "Cell-type truth leaked into analytical metadata"
)

require(
    "marker_population" not in adata.var,
    "Marker truth leaked into analytical metadata"
)

require(
    "ra_macrophage_log2fc" not in adata.var,
    "Differential-expression truth leaked into AnnData"
)

adata.write_h5ad(
    RUN / "synthetic_clean.h5ad",
    compression="gzip"
)

truth.to_csv(
    RUN / "cell_ground_truth.tsv",
    sep="\t",
    index=False
)

gene_truth.to_csv(
    RUN / "gene_ground_truth.tsv",
    sep="\t",
    index=False
)

donors.to_csv(
    RUN / "donor_ground_truth.tsv",
    sep="\t",
    index=False
)

np.savez_compressed(
    RUN / "donor_gene_factors.npz",
    donor_ids=donors["donor_id"].to_numpy(dtype=str),
    gene_ids=np.asarray(gene_ids, dtype=str),
    factors=np.stack(donor_gene_factors)
)

specification = {
    "seed": SEED,
    "synthetic_only": True,
    "distribution": "Gamma-Poisson",
    "cells": N_CELLS,
    "genes": N_GENES,
    "donors": N_DONORS,
    "cells_per_donor": CELLS_PER_DONOR,
    "groups": GROUPS,
    "cell_types": CELL_TYPES,
    "expected_cell_type_proportions": GROUP_PROPORTIONS,
    "dirichlet_concentration": DIRICHLET_CONCENTRATION,
    "donor_gene_effect_log_sd": DONOR_LOG_SD,
    "donor_depth_log_sd": 0.15,
    "cell_library_log_sd": CELL_LIBRARY_LOG_SD,
    "marker_fold_change": MARKER_FOLD_CHANGE,
    "batch_fold_change": BATCH_FOLD_CHANGE,
    "ra_macrophage_up_fold_change": 2.0,
    "ra_macrophage_down_fold_change": 0.5,
    "dispersion_range": [0.15, 0.60],
    "chunk_size": CHUNK_SIZE,
    "cell_type_depth_factors": dict(zip(CELL_TYPES, [1.35, 1.15, 0.85, 0.75, 1.10, 0.90])),
    "count_dtype": "int32",
    "sparse_format": "CSR",
    "artificial_doublets_added": False,
    "artificial_low_quality_cells_added": False,
    "real_biological_data_used": False
}

(RUN / "simulation_specification.json").write_text(
    json.dumps(specification, indent=2) + "\n"
)

print("PASS: Sparse expression matrix saved.")
print("PASS: Separate cell and gene truth tables saved.")
print("PASS: Donor-level ground truth saved.")
print("PASS: Simulation parameters recorded.")


print("\n===== SIMULATION F: INDEPENDENT FILE READ-BACK =====")

loaded = ad.read_h5ad(
    RUN / "synthetic_clean.h5ad"
)

require(
    sparse.isspmatrix_csr(loaded.X),
    "Sparse CSR storage not preserved"
)

require(
    loaded.X.dtype == np.int32,
    "Integer count dtype changed"
)

require(
    loaded.shape == counts.shape,
    "Persisted dimensions differ"
)

require(
    (loaded.X != counts).nnz == 0,
    "Persisted raw counts differ"
)

require(
    loaded.obs_names.equals(adata.obs_names)
    and loaded.var_names.equals(adata.var_names),
    "Persisted identifiers differ"
)

truth_read = pd.read_csv(
    RUN / "cell_ground_truth.tsv",
    sep="\t"
)

genes_read = pd.read_csv(
    RUN / "gene_ground_truth.tsv",
    sep="\t"
)

require(
    truth_read["cell_id"].tolist()
    == loaded.obs_names.tolist(),
    "Ground-truth cell identifiers differ"
)

require(
    genes_read["gene_id"].tolist()
    == loaded.var_names.tolist(),
    "Ground-truth gene identifiers differ"
)

require(
    truth_read["donor_id"].tolist()
    == loaded.obs["donor_id"].astype(str).tolist(),
    "Ground-truth donor mapping differs"
)

require(
    set(loaded.obs.columns)
    == {"donor_id", "disease_group", "technical_batch"},
    "Unexpected analytical cell metadata"
)

require(
    set(loaded.var.columns) == {"mt"},
    "Unexpected analytical gene metadata"
)

print("PASS: Exact sparse H5AD round-trip.")
print("PASS: All cell and gene identities preserved.")
print("PASS: Ground truth remains separate.")


print("\n===== SIMULATION G: DESCRIPTIVE QUALITY REPORT =====")

def quantiles(values):

    return {
        str(p): float(np.quantile(values, p))
        for p in [0, 0.01, 0.25, 0.5, 0.75, 0.99, 1]
    }

mt_counts = np.asarray(
    counts[:, :20].sum(
        axis=1,
        dtype=np.int64
    )
).ravel()

mt_percent = 100.0 * mt_counts / library_sizes

composition_truth = truth.merge(
    donors[["donor_id", "disease_group"]],
    on="donor_id",
    validate="many_to_one"
)

composition_table = pd.crosstab(
    composition_truth["disease_group"],
    composition_truth["true_cell_type"]
).reindex(
    index=GROUPS,
    columns=CELL_TYPES,
    fill_value=0
)

require(
    np.all(
        composition_table.sum(axis=1).to_numpy()
        == 3000
    ),
    "Unexpected disease-group cell inventory"
)

print("\nActual simulated cell-type counts:")
print(composition_table.to_string())

composition_fraction = (
    composition_table.div(
        composition_table.sum(axis=1),
        axis=0
    )
)

print("\nActual simulated cell-type proportions:")
print(
    composition_fraction.round(4).to_string()
)

print("\nMedian counts per cell:",
      float(np.median(library_sizes)))

print("Median detected genes:",
      float(np.median(detected_genes)))

print("Median mitochondrial percentage:",
      float(np.median(mt_percent)))

print("Matrix density:",
      round(counts.nnz / (N_CELLS * N_GENES), 6))

sparse_bytes = (
    counts.data.nbytes
    + counts.indices.nbytes
    + counts.indptr.nbytes
)

report = {
    "status": "synthetic_clean_cohort_generation_passed",
    "seed": SEED,
    "synthetic_only": True,
    "cells": N_CELLS,
    "genes": N_GENES,
    "donors": N_DONORS,
    "cells_per_donor": CELLS_PER_DONOR,
    "disease_groups": len(GROUPS),
    "technical_batches": 2,
    "cell_populations": len(CELL_TYPES),
    "donors_per_disease_batch": 3,
    "design_matrix_rank": design_rank,
    "design_matrix_columns": 4,
    "nominal_residual_df": N_DONORS - design_rank,
    "nonzero_entries": int(counts.nnz),
    "raw_count_total": int(counts.sum(dtype=np.int64)),
    "matrix_density": float(
        counts.nnz / (N_CELLS * N_GENES)
    ),
    "sparse_matrix_mib": round(
        sparse_bytes / 1024**2, 3
    ),
    "count_dtype": str(counts.dtype),
    "mitochondrial_genes": 20,
    "marker_genes": 240,
    "planted_ra_macrophage_de_genes": 60,
    "planted_upregulated_genes": 30,
    "planted_downregulated_genes": 30,
    "planted_batch_genes": 60,
    "cell_type_counts": {
        group: {
            cell_type: int(
                composition_table.loc[group, cell_type]
            )
            for cell_type in CELL_TYPES
        }
        for group in GROUPS
    },
    "library_size_quantiles": quantiles(library_sizes),
    "detected_gene_quantiles": quantiles(detected_genes),
    "mitochondrial_percent_quantiles": quantiles(mt_percent),
    "exact_sparse_roundtrip": True,
    "ground_truth_separated": True,
    "full_dense_expression_matrix_created": False,
    "artificial_doublets": 0,
    "artificial_low_quality_cells": 0,
    "peak_process_rss_mib": round(
        resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        / 1024**2,
        2
    ),
    "elapsed_seconds": round(
        time.perf_counter() - START, 3
    ),
    "qc_pipeline_validated": False,
    "clustering_accuracy_established": False,
    "differential_expression_performed": False,
    "real_biological_data_used": False
}

(RUN / "simulation_results.json").write_text(
    json.dumps(report, indent=2, allow_nan=False) + "\n"
)

print("\n===== SYNTHETIC COHORT GENERATION RESULTS =====")
print(json.dumps(report, indent=2))

print("\nPASS: Synthetic cohort generation completed.")
