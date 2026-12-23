# End-to-end research architecture

```mermaid
flowchart TD
    A[Public research datasets] --> B[Bulk RNA-seq]
    A --> C[Single-cell transcriptomics]
    D[Synthetic benchmark datasets] --> C

    B --> E[FastQC and MultiQC]
    E --> F[Quantification and expression analysis]
    F --> G[Bulk pathway enrichment]

    C --> H[Droplet QC and doublet sensitivity]
    H --> I[Normalisation and clustering]
    I --> J[Provisional lineage annotation]
    J --> K[Sample-level abundance and pseudobulk]
    K --> L[edgeR DESeq2 limma]
    L --> M[GSEA ORA CAMERA]

    G --> N[Cross-transcriptomic integration]
    M --> N

    O[CollecTRI] --> P[Signed regulatory signatures]
    L --> P

    Q[GWAS Catalog] --> R[Reference multi-omics context]
    S[ENCODE SCREEN] --> R
    N --> R
    P --> R

    R --> T[Exploratory candidate prioritisation]
    U[Open Targets] --> T

    T --> V[Ranking sensitivity]
    V --> W[Scientific interpretation]

    N --> X[Checkpoint replay]
    T --> Y[Offline ranking audit]
    X --> Z[Reproducibility and research software]
    Y --> Z

    Z --> AA[Reviewed code and documentation release]
    W --> AA
```

## Software responsibilities

| Layer | Implementation |
|---|---|
| Workflow orchestration | Nextflow and Snakemake |
| Statistical genomics | R and Bioconductor |
| Matrix processing | Python, NumPy and SciPy |
| Single-cell analysis | Scanpy-oriented scientific tooling |
| Statistical integration | Python and R |
| Visualisation | Scientific Python and R |
| Environment management | Conda and historical R libraries |
| Version control | Git and GitHub |
| Integrity verification | SHA256 manifests |
| Software distribution | Python zipapp |
| Testing | Synthetic unit tests and numerical audits |

## Reproducibility boundary

The architecture describes the complete analytical project.

The historical scripts retain their original local checkpoint
dependencies and environment requirements.

The portable audit software operates on frozen evidence
and does not reconstruct the full architecture automatically.

## Data governance

```mermaid
flowchart LR
    A[External research resources] --> B[Ignored local data]
    B --> C[Local analytical checkpoints]
    C --> D[Integrity and disclosure review]
    D --> E[Approved source code]
    D --> F[Aggregate documentation]
    E --> G[GitHub repository]
    F --> G
```

Individual-level human data, raw expression matrices,
clinical metadata and downloaded external reference
resources remain outside the public release.
