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

Implemented components include:

- Synthetic sequencing quality-control workflows.
- Paired-end FASTQ quality assessment.
- Aggregated FastQC and MultiQC reporting.
- fastp read preprocessing.
- Salmon transcriptome indexing.
- Paired-end transcript quantification.
- Historical execution and output validation.

The GSE89408 raw sequencing workflow is documented in
the [technical pilot guide](../workflows/nextflow/gse89408-pilot/README.md).

Reference-genome alignment, production-scale sequencing
and portable execution remain future development areas.

### Snakemake

Primary responsibility: downstream research orchestration.

Implemented components include:

- Synthetic workflow smoke testing.
- Bulk transcriptomics statistical replay.
- Differential-expression replay.
- Annotation and enrichment replay.
- Integrated pathway evidence validation.

The [statistical transcriptomics workflow](../workflows/snakemake/bulk_transcriptomics/README.md)
documents the current replay implementation.

Statistical genetics modules also exist as standalone
Python, R and Bash components.

Complete orchestration of statistical genetics, molecular
QTL analysis, fine-mapping and multi-omics integration
remains a separate development objective.

## 3. Workflow interoperability

Workflow components use documented file interfaces
rather than shared internal state.

The raw RNA-seq and cohort statistical tracks currently
operate on distinct research inputs.

The two-sample raw sequencing pilot does not feed the
publisher-supplied cohort differential-expression analysis.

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

Implemented pilots include validated TSV, JSON and RDS
interfaces, source checksums and checkpoint reports.

Formal versioned schemas across all prospective
multi-omics interfaces remain future work.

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

| Component | Current status |
|---|---|
| Repository foundation | Validated |
| Nextflow and Snakemake smoke tests | Implemented and tested |
| Modular NGS quality control | Implemented and tested |
| Synthetic RNA-seq inference | Implemented and validated |
| GWAS processing pilot | Same-machine replay documented |
| Raw RNA-seq technical pilot | Historical workflow execution validated |
| Gene-level expression replay | 12 byte-identical outputs |
| Statistical cohort replay | 11 stages replayed |
| Cross-platform restoration | Not established |
| Fresh raw end-to-end replay | Implemented but untested |
| Full multi-omics integration | Prospective |
| Production-scale deployment | Not established |

## 10. Transcriptomics architecture

```mermaid
flowchart TD
    A[Verified FASTQ inputs] --> B[Nextflow QC and trimming]
    C[GENCODE transcriptome] --> D[Salmon index]
    B --> E[Transcript quantification]
    D --> E
    E --> F[Mapping and duplicate audit]
    E --> G[tximport aggregation]
    F --> G
    G --> H[Full and conservative matrices]
    H --> I[Expression replay validation]

    J[Publisher cohort matrix] --> K[Cohort and exploratory audit]
    K --> L[Statistical inference]
    L --> M[Annotation reconciliation]
    M --> N[ORA and GSEA]
    N --> O[Integrated pathway evidence]
    O --> P[Statistical replay validation]
```

There is no analytical input connection between the two
tracks in the current implementation.

They share engineering principles, reference annotation
resources where applicable, reproducibility standards
and scientific governance.

## 11. Validation boundaries

Historical task completion and output-integrity checks
are distinct from fresh analytical execution.

Same-machine replay is distinct from independent
biological replication and cross-platform reproducibility.

Current real-data workflows require historical local
checkpoints and compatible environments.

Mapping-quality concerns, historical annotation ambiguity
and potential cohort confounding remain important
scientific limitations.

Only permitted software, documentation and reviewed
aggregate evidence should be prepared for publication.
