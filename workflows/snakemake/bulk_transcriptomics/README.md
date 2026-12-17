# Bulk transcriptomics workflow

## Dataset

GSE89408 human synovial tissue expression matrix.

## Analysis

- Cohort identity reconciliation and quality control.
- Exploratory analysis and TMM normalisation.
- Primary and secondary edgeR models.
- Limma-voom and DESeq2 sensitivity analyses.
- Historical gene annotation reconciliation.
- GO and Reactome over-representation analysis.
- Ranked GSEA and leading-edge integration.

## Reproducibility

Eleven analysis stages and thirteen Snakemake jobs
completed successfully on Apple Silicon macOS.

All 148 statistical table comparisons passed.
The full replay took approximately four minutes.
The incremental dry-run scheduled no additional jobs.

## Runtime

- Python 3.12.16
- Snakemake 9.27.1
- Native R 4.6.0
- edgeR 5.0.0
- limma 4.0.0
- DESeq2 1.54.0
- fgsea 1.36.2 in an isolated Conda runtime

## Local execution

From the repository root, the local replay builder is:

    conda run -n iga-snakemake python -B workflows/snakemake/bulk_transcriptomics/build_replay.py

The current replay implementation requires the original
local datasets and validated baseline checkpoints.

Fresh-clone execution and cross-platform restoration
have not yet been validated.

Raw data, sample metadata and generated expression
results are not distributed.

See docs/bulk-transcriptomics-pilot.md for limitations.
