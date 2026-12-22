# Real human synovial immune-genomics atlas

## Overview

Milestone V extends the synthetic single-cell benchmarks
to deposited human synovial transcriptomic datasets.

This repository component contains archived analytical
source code, a reproducibility contract, documentation,
and a local checkpoint-integrity workflow.

Raw matrices, individual-profile annotations, clinical
records, sample-level results, gene-level result tables,
pathway memberships and scientific figures are not included.

## Data sources

- GSE200815: rheumatoid arthritis and psoriatic arthritis.
- GSE246416: healthy-control synovial samples.
- GSE89408: historical bulk synovial transcriptomics.

The single-cell study includes fourteen deposited
sample-associated captures. Clinical donor independence
has not been independently certified.

## Analytical stages

1. Droplet profiling and cell-candidate selection.
2. Cellular quality control and doublet sensitivity.
3. Normalisation, feature selection, PCA and clustering.
4. Provisional lineage and subtype annotation.
5. Analytical population sensitivity.
6. Sample-level differential abundance.
7. Raw-count pseudobulk construction.
8. edgeR, DESeq2 and limma-voom expression modelling.
9. GSEA, directional ORA and CAMERA enrichment.
10. Descriptive cross-transcriptomic integration.
11. Snakemake checkpoint auditing and integration replay.

## Reproducibility

The source snapshots preserve the validated analytical
implementations byte-for-byte. They retain their original
historical checkpoint dependencies and repository guards.

The reusable verifier is a separate implementation that
checks completed local checkpoints without requiring the
current repository commit to equal the historical base commit.

See `reproducibility.md`, `results.md` and `limitations.md`.

The checkpoint verification workflow is not an automated
raw-read-to-atlas reconstruction pipeline.
