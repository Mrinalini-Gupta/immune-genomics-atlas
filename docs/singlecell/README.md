# Synthetic single-cell QC benchmark

## Scope

This module evaluates single-cell RNA-seq quality control
and doublet detection using three fixed synthetic scenarios.

Each scenario contains 18 simulated donors, 3,000 genes
and 9,540 challenge droplets.

Historical analytical source files are preserved exactly
under benchmark_sources/. The controller provides a
portable command-line interface for these fixed fixtures.

This is a research benchmark, not a validated general-purpose
single-cell QC tool.

## Environment

The exact validated environment is available at:

environments/locks/singlecell-osx-arm64.lock.txt

To create an isolated replay environment on macOS arm64:

    conda create -n iga-singlecell-replay --file environments/locks/singlecell-osx-arm64.lock.txt
    conda activate iga-singlecell-replay

## Execution

Verify the environment and release source manifest:

    python src/python/singlecell/run_qc_benchmark.py --verify-only

Development benchmark:

    python src/python/singlecell/run_qc_benchmark.py --scenario development --output scratch/singlecell-development-replay

Independent validation:

    python src/python/singlecell/run_qc_benchmark.py --scenario independent --output scratch/singlecell-independent-replay

Stress testing:

    python src/python/singlecell/run_qc_benchmark.py --scenario stress --output scratch/singlecell-stress-replay

Use a new output directory for each execution.

## Main findings

The hybrid doublet score combines 25 percent Scrublet
percentile rank with 75 percent detected-gene percentile rank.

It met four development and same-family independent
synthetic performance targets, but failed all four
under combined heterogeneity and doublet count thinning.

The low-depth detection target was also missed on the
independent and stress-test fixtures.

Negative findings are deliberately retained.

## Limitations

The methodology has not been approved for real biological data.

Count-based discrimination is sensitive to simulation
assumptions. Homotypic doublets remain difficult to detect,
and differential cell-type retention may bias composition
and downstream pseudobulk analyses.

Stress factors were modified jointly. Their individual
contributions were not identified.

Variable doublet prevalence and cross-platform numerical
reproducibility have not been established.

Historical source preservation does not establish general
software portability. Full numerical replay is required
before publication.

## Data protection

Raw matrices and individual synthetic ground-truth records
are generated locally and are not included in the release.

The source archive and aggregate benchmark evidence do
not include real clinical data.
