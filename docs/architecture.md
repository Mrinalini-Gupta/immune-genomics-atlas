# Software Architecture

## 1. Design objectives

ImmuneGenomics Atlas separates scientific analysis from
workflow orchestration and computational infrastructure.

The architecture prioritises:

- Reproducibility
- Modularity
- Testability
- Data provenance
- Portability
- Computational efficiency
- Scientific interpretability

## 2. Workflow responsibilities

### Nextflow

Primary responsibility: raw sequencing data processing.

Planned components:

- Input sample sheet validation
- FASTQ quality assessment
- Read filtering and trimming
- Reference genome alignment
- Gene expression quantification
- Aggregated quality reporting

### Snakemake

Primary responsibility: downstream research analysis.

Planned components:

- GWAS harmonisation
- Variant quality control
- Linkage disequilibrium analysis
- Statistical fine-mapping
- Molecular QTL integration
- Colocalisation
- Mendelian randomisation
- Transcriptomic analysis
- Multi-omics evidence integration

## 3. Workflow interoperability

Workflow engines will communicate through documented,
validated file interfaces rather than internal state.

Expected interfaces include:

| Interface | Format |
|---|---|
| Sequencing sample metadata | TSV |
| Gene expression counts | TSV |
| GWAS summary statistics | TSV or Parquet |
| Genomic variants | VCF or BCF |
| Single-cell expression | H5AD |
| Gene-level evidence | Parquet |
| Computational parameters | YAML or JSON |

Each interface will eventually have an explicit schema,
validation rules and version information.

## 4. Programming responsibilities

Python supports data ingestion, data validation,
large-table processing, single-cell analysis and
multi-omics integration.

R supports statistical inference, Bioconductor,
statistical genetics and scientific visualisation.

Bash supports command-line genomic tools, filesystem
operations and computational automation.

Reusable analytical functions should be separated
from workflow-specific execution code.

## 5. Computational execution

Three execution profiles are defined:

- local_test
- pilot
- production

The profile configuration is located at:

configs/execution-profiles.json

These values are provisional resource budgets.
Workflow-specific resource enforcement will be
implemented during subsequent development.

Full-scale workloads will not be executed on the
local development laptop.

## 6. Data lifecycle

1. Register dataset source and access conditions.
2. Validate acquisition metadata.
3. Download data to excluded storage.
4. Verify file integrity.
5. Perform scientific quality control.
6. Execute analytical workflows.
7. Validate and document results.
8. Publish permitted aggregate outputs.

## 7. Testing strategy

- Unit tests for reusable analytical functions.
- Integration tests for interfaces between components.
- Workflow smoke tests using synthetic datasets.
- Regression tests for scientific outputs.
- Resource profiling for computational scalability.

## 8. Architectural decisions

Nextflow and Snakemake have distinct primary roles.

This separation avoids implementing the complete
research workflow twice solely to demonstrate tools.

Selected equivalent modules may later be implemented
using both engines for a documented comparison.

Large-scale workloads will be developed locally using
small test fixtures and executed on appropriate remote
computational infrastructure when available.

## 9. Implementation status

This document describes the intended architecture.

No analytical workflow is currently implemented
or scientifically validated.
