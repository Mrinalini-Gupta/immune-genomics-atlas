# Reproducibility of scientific results

## Reproduction scope

The released analysis comprises:

- Original workflow source code.
- Historical analytical snapshots.
- Saved-model verification.
- Statistical sensitivity investigations.
- Checkpoint-dependent figure-generation scripts.
- Numerical validation and evidence summaries.

These are distinct from a fully independent
raw-data-to-results reproduction.

## Requirements

The checkpoint-dependent scripts require the
corresponding locally recovered research inputs.

Original historical directory references are retained
where necessary to preserve analytical provenance.

Environment specifications are provided in the
repository environments directory.

## Running the analyses

Inspect each script's input definitions before execution.

Restore the required local datasets, checkpoints and
software environment before attempting reproduction.

Do not substitute simulated or unrelated datasets for
missing research inputs.

## Scientific boundaries

The source-wide GWAS universe and historical
QC-filtered universe remain separately labelled.

Exact historical GWAS eligibility reconciliation
remains unresolved.

The candidate score-layer ablation is conditional on
the original candidate universe and is not a fresh
variant-to-gene analysis.

Successful execution does not establish causal
validity, statistical calibration or independent
biological replication.
