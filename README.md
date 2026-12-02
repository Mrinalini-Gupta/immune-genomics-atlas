# ImmuneGenomics Atlas

> An End-to-End Multi-Omics and Statistical Genetics Platform
> for Therapeutic Target Discovery in Rheumatoid Arthritis.

## Project Status

Phase 0: Research and Infrastructure Foundation.

Active development. Scientific analyses are not yet implemented.

## Overview

ImmuneGenomics Atlas is an independent computational genomics
research project investigating the genetic, molecular and
cellular mechanisms underlying rheumatoid arthritis.

The project integrates statistical genetics, bulk RNA sequencing,
single-cell transcriptomics and functional genomics through
reproducible and scalable computational workflows.

## Central Research Question

Can integration of genetic association, regulatory genomics
and cell-type-specific gene expression improve the
prioritisation of candidate therapeutic targets for
rheumatoid arthritis?

## Research Objectives

1. Characterise genetic associations with disease susceptibility.
2. Investigate potentially causal genetic variants and genes.
3. Identify disease-associated transcriptional changes.
4. Characterise immune and stromal cell populations.
5. Investigate regulatory and functional genomic mechanisms.
6. Integrate genetic, molecular and cellular evidence.
7. Prioritise candidate therapeutic targets for further research.

## Planned Scientific Methods

### Statistical Genetics

- Genome-wide association analysis
- Genotype and variant quality control
- Population stratification
- Linkage disequilibrium
- Statistical fine-mapping
- Expression quantitative trait loci
- Bayesian colocalisation
- Mendelian randomisation
- Polygenic risk scoring
- Ancestry-specific analysis

### Transcriptomics and Functional Genomics

- Raw NGS data processing
- Bulk RNA-seq differential expression
- Single-cell RNA-seq analysis
- Cell-type identification
- Donor-level pseudobulk analysis
- Chromatin accessibility analysis
- Functional variant annotation
- Pathway enrichment
- Gene regulatory networks
- Multi-omics integration

### Bioinformatics Engineering

- Nextflow DSL2
- Snakemake
- Modular workflow development
- Containerised execution
- Automated testing
- Continuous integration
- Computational resource profiling
- HPC and cloud computing

## Planned Technology Stack

| Category | Technologies |
|---|---|
| Programming | Python, R, Bash |
| Workflow orchestration | Nextflow, Snakemake |
| Statistical analysis | Bioconductor, SciPy, statsmodels |
| Genomic processing | PLINK2, SAMtools, BCFtools |
| Transcriptomics | DESeq2, edgeR, Scanpy, Seurat |
| Data engineering | Polars, DuckDB, Parquet |
| Containerisation | Docker, Apptainer |
| Environments | Conda, renv |
| Version control | Git, GitHub |
| Continuous integration | GitHub Actions |
| Scientific reporting | Quarto |
| Visualisation | ggplot2, Plotly, Streamlit |

## Reproducibility Principles

- Version-controlled source code
- Documented data provenance
- Reproducible computational environments
- Automated workflow execution
- Explicit statistical assumptions
- Scientific and computational validation
- Transparent reporting of limitations

## Data Governance

Only publicly accessible or appropriately authorised
research datasets will be used.

Raw sequencing data, restricted genomic information,
credentials and sensitive research data must not be
committed to this repository.

Dataset-specific access conditions and licences will be
documented before data acquisition.

## Planned Deliverables

- Reproducible bioinformatics pipelines
- Statistical genetics analysis
- Single-cell transcriptomic analysis
- Multi-omics target prioritisation
- Interactive research dashboard
- Scientific manuscript
- Computational benchmarking
- Technical documentation

## Disclaimer

This is an independent research and educational project.

Candidate therapeutic targets require further scientific
and experimental validation.

The project is not intended for clinical decision-making.

## Scientific Research Documentation

- [Research protocol](docs/research/protocol.md)
- [Statistical analysis plan](docs/research/statistical-analysis-plan.md)
- [Data governance policy](docs/research/data-governance.md)
- [Reference database](docs/research/references.bib)

The protocol and analysis plan are prospective development
documents. Dataset eligibility and methodological assumptions
will be reviewed before formal scientific analyses.

## Project Author

Mrinalini Gupta

Independent computational genomics research project.

## Citation

If you use ImmuneGenomics Atlas in academic or computational
research, please cite the repository using the metadata
provided in [CITATION.cff](CITATION.cff).

Please also cite the original publications and datasets
used in your analyses.

## Licence

Original project software and documentation are distributed
under the [MIT License](LICENSE).

Third-party software, research datasets, reference genomes
and derived data remain subject to their respective licences,
consent conditions and data access agreements.

## Development History

See [CHANGELOG.md](CHANGELOG.md) for development milestones
and software release information.

## Software Architecture

The project separates raw sequencing workflows from
downstream statistical and multi-omics analysis.

- [Architecture documentation](docs/architecture.md)
- [Execution profiles](configs/execution-profiles.json)
- [Nextflow workflows](workflows/nextflow/)
- [Snakemake workflows](workflows/snakemake/)
- [Python analytical modules](src/python/)
- [R analytical modules](src/R/)

### Repository validation

Run the following command from the repository root:

```bash
make validate
```

This validates the repository foundation, execution
profile configuration and selected data protection rules.

Scientific workflow execution will be introduced
in subsequent development milestones.

## Computational Environments and Workflow Tests

- [Environment documentation](docs/computational-environments.md)
- [Core environment](environments/core.yml)
- [Snakemake environment](environments/snakemake.yml)
- [Nextflow smoke test](workflows/nextflow/smoke/main.nf)
- [Snakemake smoke test](workflows/snakemake/smoke/Snakefile)

After creating the required Conda environments,
run the automated workflow tests:

    make smoke

The tests use synthetic data and validate computational
execution rather than biological research hypotheses.

## Modular NGS Quality Control

The project includes a modular Nextflow workflow
for FastQC analysis and MultiQC aggregation.

See the [NGS quality-control pipeline documentation](
workflows/nextflow/ngs-qc/README.md).

After creating the required Conda environments:

    make qc-smoke

The test generates synthetic FASTQ files and verifies
quality encoding, sequence counts and expected
FastQC module outcomes.

## Statistical Genomics Environment

The project provides an isolated R and Bioconductor
environment supporting DESeq2, edgeR, limma,
GenomicRanges and SummarizedExperiment.

The environment includes an explicit dependency
manifest and a validated 70-package renv lockfile.

See the [statistical genomics environment](environments/r/README.md)
for restoration instructions and validation details.

## Synthetic RNA-seq Validation

A controlled transcriptomics experiment compares DESeq2,
edgeR and limma-voom against known simulation ground truth.

The module includes independent numerical validation,
fixed-seed reproducibility checks and scientific plots.

See the [transcriptomics module](src/R/transcriptomics/README.md).

## Genomic Command-Line Infrastructure

Native Apple Silicon genomic tools support alignment
processing, variant filtering, genomic intersections
and genotype conversion.

The environment includes pinned dependencies, an explicit
platform lockfile and automated functional smoke tests.

See the [genetics environment](environments/genetics.md).

## Exact Computational Environment Locks

All four Conda environments have explicit Apple Silicon
platform lockfiles. The statistical genomics environment
is managed separately through renv.

See [environment locks](environments/locks/README.md).

Run `make validate-locks` to check installed package
builds against the recorded Conda locks.

## Rheumatoid arthritis GWAS pilot

The project includes streaming GWAS quality control,
reference allele verification, conservative SNP standardisation,
indexed genomic retrieval, association diagnostics and
MHC sensitivity analysis.

See [GWAS pilot documentation](docs/gwas-pilot.md)
for execution instructions and scientific limitations.

Run the synthetic module tests:

    bash scripts/bash/run_gwas_pilot.sh --self-test
