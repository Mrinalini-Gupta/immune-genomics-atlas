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

## Current Implementation Status

ImmuneGenomics Atlas is an independent computational
genomics research project investigating rheumatoid
arthritis through statistical genetics, transcriptomics
and functional genomic evidence integration.

The repository contains implemented research software,
validated computational pilots and prospective research
components.

The current release candidate demonstrates:

- Modular Nextflow workflows for raw sequencing analysis.
- Snakemake-based statistical transcriptomics replay.
- Streaming GWAS quality control and association diagnostics.
- Controlled synthetic differential-expression experiments.
- Explicit computational environment specifications.
- Source, input and output integrity verification.
- Scientific sensitivity analyses and reproducibility checks.

Implementation and validation status differ between
research components. Planned methods listed below are
not necessarily completed analyses.

## Research and Computational Highlights

### Bulk transcriptomics

The GSE89408 transcriptomics component contains two
scientifically distinct analytical tracks.

| Metric | Raw sequencing pilot | Statistical cohort |
|---|---:|---:|
| Original analytical samples | 2 | 218 |
| Primary inference samples | Not applicable | 165 |
| Gene or feature rows | 78,277 | 20,177 tested |
| Workflow engine | Nextflow | Snakemake |
| Same-machine reproduction | 12 identical outputs | 148 table comparisons |

The raw sequencing pilot demonstrates technical processing
and reproducibility. The statistical cohort analysis uses
a separately obtained publisher-supplied expression matrix.

The two-sample raw pilot was not the source of the
cohort expression matrix.

### Raw RNA-seq technical validation

- 160,235,418 historical paired-end read pairs.
- 11 verified historical Nextflow task records.
- GENCODE v47, GRCh38.p14 reference annotation.
- FastQC, MultiQC, fastp, Salmon and tximport.
- 174 historical SHA-256 verification entries.
- Four publisher FASTQ MD5 checks.
- 12 byte-identical expression replay outputs.
- Duplicate-aware expression sensitivity matrices.

Historical Salmon mapping rates of approximately 40.70%
and 58.27% require further investigation.

Fresh end-to-end replay and cross-platform restoration
remain untested.

### Statistical cohort analysis

The primary analysis used age- and sex-adjusted edgeR
quasi-likelihood inference with complementary DESeq2
and limma-voom sensitivity analyses.

Exploratory analytical results included:

| Result | Count |
|---|---:|
| Three-method consensus features | 12,446 |
| Multi-contrast consensus features | 10,423 |
| Multi-contrast large-effect features | 4,590 |
| Historically supported gene mappings | 18,723 |
| Robust GSEA pathways | 389 |
| ORA-supported robust pathways | 200 |
| Leading-edge expression candidates | 1,173 |

Eleven statistical stages were replayed through Snakemake,
with 148 successful table comparisons.

These candidates and pathway results remain exploratory.
Agreement across methods is not independent biological
replication or a validated joint error-control procedure.

No therapeutic target has been clinically validated
through this analysis.

## Research Software Architecture

```mermaid
flowchart TD
    A[External research datasets] --> B[Raw RNA-seq pilot]
    A --> C[Publisher-supplied cohort matrix]
    A --> D[GWAS summary statistics]
    B --> E[Nextflow sequencing workflows]
    E --> F[Transcript and gene quantification]
    F --> G[Technical sensitivity and replay]
    C --> H[Statistical transcriptomics]
    H --> I[Differential expression]
    I --> J[Annotation and pathway enrichment]
    J --> K[Exploratory expression evidence]
    D --> L[GWAS quality control and diagnostics]
    K -. Future integration .-> M[Multi-omics evidence integration]
    L -. Future integration .-> M
```

The diagram distinguishes implemented analytical tracks
from prospective cross-omics integration.

## Research Documentation and Reproduction Guides

| Component | Documentation |
|---|---|
| Raw RNA-seq methodology | [Scientific methods](docs/raw-rnaseq-pilot.md) |
| Nextflow technical pilot | [Workflow guide](workflows/nextflow/gse89408-pilot/README.md) |
| Raw reproducibility evidence | [Validation summary](workflows/nextflow/gse89408-pilot/reproducibility.json) |
| Statistical transcriptomics | [Cohort analysis](docs/bulk-transcriptomics-pilot.md) |
| Snakemake statistical replay | [Workflow guide](workflows/snakemake/bulk_transcriptomics/README.md) |
| Statistical reproducibility | [Validation summary](workflows/snakemake/bulk_transcriptomics/reproducibility.json) |
| Statistical genetics | [GWAS pilot](docs/gwas-pilot.md) |
| Software architecture | [Architecture](docs/architecture.md) |
| Computational environments | [Environment guide](docs/computational-environments.md) |
| Research governance | [Data governance](docs/research/data-governance.md) |

## Reproducibility Scope

Current reproducibility evidence primarily concerns
historical computational validation and same-machine
replay.

The real-data replay controllers require existing
external research inputs, historical checkpoints and
compatible computational environments.

A clean clone alone is insufficient to reproduce
all real-data analyses.

The repository does not establish independent biological
replication, unrestricted dataset redistribution rights,
cross-platform restoration or production-scale portability.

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

Scientific workflows are validated through separate
smoke tests, analytical checkpoints and replay procedures.

`make validate` does not itself rerun scientific analyses.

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

See the [NGS quality-control pipeline documentation](workflows/nextflow/ngs-qc/README.md).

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

## Single-cell RNA-seq QC and doublet-detection benchmark

The single-cell research module provides reproducible
synthetic quality-control and doublet-detection experiments.

- Three synthetic scenarios, each containing 9,540 droplets,
  3,000 genes and 18 simulated donors.
- Eight candidate doublet-scoring methods.
- Independent same-family synthetic validation.
- Methodological stress testing with negative findings retained.
- An exact macOS arm64 Conda environment lock.
- Automated tests and a portable benchmark execution interface.

All six historical prediction tables were reproduced
byte-for-byte in the locked environment.

The experimental hybrid model is not approved for real
biological data.

See [single-cell methodology](docs/singlecell/README.md),
[benchmark results](docs/singlecell/benchmark_results.md)
and [reproducibility evidence](docs/singlecell/reproducibility.md).

## Synthetic single-cell cellular discovery and annotation

The cellular discovery benchmark extends the published
single-cell QC workflow with sparse normalisation, highly
variable gene selection, PCA, exact nearest-neighbour search,
UMAP, Leiden clustering and donor-balanced marker annotation.

The benchmark evaluates three analytical arms using an
independent synthetic cohort of 18 donors and six predefined
cell populations.

Reproducibility results in the locked macOS arm64 environment:

- Five analytical stages reproduced.
- 464 scientific scalar values reproduced with zero numerical difference.
- 36 Leiden partitions and 315,864 partition-cell assignments reproduced.
- 52,644 annotation labels reproduced.
- Ten aggregate tables and six prediction tables reproduced byte-for-byte.
- Ten automated release tests passed.

Baseline QC and cluster-based annotation remain the primary
synthetic workflow. Hybrid QC is retained as an experimental
sensitivity analysis.

Residual doublets remain a source of potential bias despite
near-perfect synthetic singlet annotation accuracy.

See [cellular discovery documentation](docs/singlecell/discovery/README.md)
and [reproducibility documentation](docs/singlecell/discovery/reproducibility.md).

Reproduce the benchmark from a clean checkout:

```bash
conda activate iga-singlecell
python src/python/singlecell/discovery/run_discovery_benchmark.py --verify-only
python src/python/singlecell/discovery/run_discovery_benchmark.py --output scratch/discovery-replay
```

The workflow is a synthetic benchmark. Real-data validity,
cross-platform reproducibility and suitability for clinical
use have not been established.

## Milestone IV: Synthetic single-cell statistical genomics

The statistical genomics benchmark implements donor-level composition,
batch-adjusted differential abundance, QC bias decomposition,
sparse pseudobulk aggregation, edgeR and DESeq2 inference,
and simulation truth evaluation.

- 18 synthetic donors and six biological populations.
- Seven analytical datasets and three disease contrasts.
- 210,993 eligible gene-level tests per DE framework.
- 107 scientific tables reproduced byte-for-byte.
- 29,087,479 scientific table data fields compared.

See [the statistical genomics documentation](docs/singlecell/statistics/README.md)
for the scientific results, execution instructions and limitations.

The benchmark remains synthetic. Real-data validity, independent
R binary reconstruction and cross-platform reproducibility are
not established.


## Milestone V: Real human synovial transcriptomics

The real synovial analysis extends the synthetic single-cell
benchmarks through quality control, provisional cellular
annotation, sample-level statistical modelling, functional
enrichment and descriptive bulk-single-cell integration.

The historical Snakemake reproducibility audit reproduced
23 integration tables byte-for-byte and verified 1,198
protected source files.

See [real synovial analysis documentation](docs/singlecell/real_synovial/README.md).

The repository contains code and aggregate methodological
documentation, not individual-level expression matrices
or clinical records.

The current workflow verifies frozen local checkpoints.
It is not an end-to-end raw-data reconstruction pipeline.


## Milestone VI — Integrated functional genomics and research software

The Immune Genomics Atlas now includes functional regulatory
analysis, reference-based multi-omics integration, exploratory
candidate prioritisation and portable evidence-auditing software.

### Project highlights

| Analysis | Result |
|---|---:|
| Exploratory single-cell candidate profiles | 190,846 |
| Original gene features | 33,538 |
| Main expression method fits | 93 |
| Integrated gene-lineage records | 100,614 |
| Signed regulatory interactions | 35,924 |
| GWAS associations screened | 1,213,683 |
| ENCODE regulatory elements screened | 1,063,878 |
| Exploratory candidate genes | 458 |
| Consistently high-ranked research priorities | 21 |
| Validated therapeutic targets | 0 |

### Explore the project

- [Project overview](docs/portfolio/README.md)
- [Final scientific report](docs/portfolio/scientific_report.md)
- [Research architecture](docs/portfolio/architecture.md)
- [Portable Python software](software/iga-evidence/README.md)
- [Professional portfolio](docs/portfolio/professional_summary.md)

### Quick start

Run synthetic software tests without human research data:

```bash
python3 -B software/iga-evidence/tests/test_evidence.py
```

Build the dependency-free Python application:

```bash
mkdir -p scratch
python3 -B software/iga-evidence/build_zipapp.py --output scratch/iga-evidence.pyz
python3 scratch/iga-evidence.pyz --help
```

Real-data integrity auditing requires the original local
research checkpoints.

The scientific results are exploratory and do not establish
causal genes, clinical efficacy or validated therapeutic
targets.

The repository excludes individual-level human data and
downloaded external biological reference databases.
