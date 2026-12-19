# Synthetic cellular discovery and annotation

This research module extends the single-cell QC benchmark
with sparse normalisation, highly variable gene selection,
PCA, exact neighbour search, UMAP and Leiden clustering.

Three analytical arms are evaluated:

- Baseline QC: primary synthetic analysis.
- Hybrid QC: experimental sensitivity analysis.
- Clean reference: idealised simulation reference.

The primary Leiden resolution is 0.5 and the primary
seed is 180431. Four resolutions and three seeds were
evaluated in each arm.

The marker annotation method uses six predefined
synthetic marker panels containing 240 artificial genes.

Cluster-level annotation is donor-balanced and is the
primary annotation method. Individual-cell marker scoring
is a secondary uncertainty assessment.

Historical clustering and annotation results are preserved
in the aggregate benchmark evidence.

## Important limitations

Near-perfect synthetic recovery reflects strong
predefined cell-type marker signals.

Residual doublets may be assigned a plausible cell-type
label and still bias downstream analysis.

The experimental hybrid QC method failed its earlier
combined-heterogeneity stress test.

Neither the QC model nor the annotation procedure is
approved for real biological data.

The sparse graph adapter is specific to the locked
computational environment. It does not modify installed
packages.

## Software status

The historical analytical sources have been parameterised
to accept explicit input checkpoint directories.

The portable derivatives passed end-to-end numerical
replay in the exact locked environment.

The public release must not depend on historical random
scratch-directory names.

Raw expression matrices and individual prediction
tables are generated locally and are not included.


## Execute the complete benchmark

Use a clean Git checkout and the exact locked environment.

    conda activate iga-singlecell

    python src/python/singlecell/discovery/run_discovery_benchmark.py --verify-only

    python src/python/singlecell/discovery/run_discovery_benchmark.py --output scratch/discovery-replay

The output directory must not already exist.

The controller regenerates the independent synthetic QC
fixture and executes all four discovery, clustering evaluation,
annotation and annotation evaluation programs.

The exact package inventory is required. The number of
unrelated Conda environments is not a scientific requirement.

## Automated tests

    python -B tests/singlecell/discovery/test_discovery_release.py

Historical numerical metrics are compared with an absolute
tolerance of 1e-8. Categorical predictions must match exactly.

See [reproducibility evidence](reproducibility.md).
