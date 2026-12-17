# Raw RNA-seq technical pilot

## Overview

The GSE89408 raw RNA-seq pilot is a technical validation
component of ImmuneGenomics Atlas.

It demonstrates paired-end sequencing data acquisition,
quality control, preprocessing, transcript quantification,
gene-level aggregation and reproducibility assessment using
a modular Nextflow and R/Python implementation.

The pilot contains two biological samples: one healthy
sample and one early rheumatoid arthritis sample.

It is not designed to estimate disease-associated expression
effects, identify biomarkers or validate therapeutic targets.

The separate cohort statistical analysis uses a
publisher-supplied expression matrix. It is not derived
from the two-sample raw sequencing pilot.

See the [cohort statistical analysis](bulk-transcriptomics-pilot.md).

## Research objectives

1. Establish verifiable sequencing-input provenance.
2. Implement modular sequencing quality-control workflows.
3. Generate transcript-level abundance estimates.
4. Independently validate gene-level aggregation.
5. Investigate duplicate-transcript ambiguity.
6. Evaluate same-machine computational reproducibility.
7. Preserve scientific and data-governance limitations.

## Workflow architecture

```mermaid
flowchart TD
    A[Verified paired-end FASTQ inputs] --> B[FastQC]
    B --> C[MultiQC]
    C --> D[fastp preprocessing]
    D --> E[Post-trimming FastQC and MultiQC]
    F[GENCODE v47 transcriptome] --> G[Salmon index]
    E --> H[Salmon quantification]
    G --> H
    H --> I[Mapping diagnostics]
    H --> J[tximport gene aggregation]
    K[Transcript-to-gene mapping] --> J
    I --> L[Duplicate-affected gene inventory]
    L --> J
    J --> M[Full expression matrices]
    J --> N[Conservative expression matrices]
    M --> O[Reproducibility validation]
    N --> O
```

The affected-gene inventory used for the validated expression
replay was prepared during the historical sensitivity analysis.

## Data acquisition and integrity

The metadata acquisition audit recorded 218 biological
samples and 218 matched sequencing runs.

Only two samples were selected for the raw-data technical pilot.

The effective pilot was established after one unavailable
paired-end FASTQ mate required a documented sample substitution.
The replacement was selected using technical eligibility criteria.

The four effective FASTQ files were checked against recorded
file sizes, publisher MD5 checksums and local SHA-256 checksums.

The raw quality-control checkpoint recorded 160,235,418
paired-end read pairs across the two effective samples.

This is not a full-cohort raw sequencing analysis.

## Sequencing quality control

FastQC was executed through modular Nextflow processes.

MultiQC consolidated the resulting sequencing quality reports.

Validation checked the expected report inventory, archive
integrity, mate-specific sequence counts, successful workflow
task records and output checksums.

A successful computational checkpoint does not imply that
every FastQC biological quality metric passed.

## Read preprocessing

Preprocessing used fastp version 0.24.3.

The retained configuration included:

| Parameter | Setting |
| --- | --- |
| Paired-end adapter detection | Enabled |
| Qualified base quality | Phred 20 |
| Unqualified base limit | 40% |
| Minimum retained read length | 30 bases |
| Maximum ambiguous bases | 5 |
| Poly-G trimming | Disabled |
| Duplication evaluation | Disabled |
| Read deduplication | Not applied |

Post-trimming FastQC and MultiQC were executed.

Validation reconciled fastp read counts with the original
and post-trimming quality-control reports.

## Reference preparation and quantification

The reference comprised GENCODE release 47, GRCh38.p14.

Salmon version 1.10.3 was used for transcript indexing
and paired-end quantification.

The sparse transcriptome-only index was constructed with
a k-mer length of 25. Genome decoys were not included.

Quantification used automatic library-type inference,
mapping validation, sequence-bias correction and GC-bias
correction.

The absence of genome decoys is an important methodological
limitation. The pilot does not establish that unmapped reads
have been fully characterised.

## Transcript reconciliation

| Metric | Value |
| --- | ---: |
| Reference transcripts | 385,659 |
| Quantified transcript targets | 384,354 |
| Missing reference transcript targets | 1,305 |
| Missing targets explained by duplicate clusters | 1,305 |
| Unexplained missing targets | 0 |
| Cross-gene duplicate relationships | 1,133 |
| Potentially affected reference genes | 1,043 |

The mapping investigation accounted for the missing
transcript identifiers through duplicate-cluster relationships.

This reconciles transcript inventory differences. It does
not resolve all mapping-quality concerns or establish
the composition of unmapped reads.

The historical Salmon mapping rates were approximately
40.70% and 58.27%, as recorded in the separate cohort
pilot documentation.

Both rates require further investigation. Successful
workflow execution and exact expression replay do not
demonstrate that the underlying mapping performance
is scientifically adequate.

The mapping investigation, library characteristics,
reference representation and unmapped read composition
remain important areas for further technical review.

## Gene-level expression aggregation

Transcript-level estimates were imported using tximport
version 1.42.0.

The transcript-to-gene mapping preserved versioned identifiers.

The import used `countsFromAbundance = "no"`.

The resulting objects included estimated gene-level counts,
TPM abundance and effective transcript-length summaries.

An independent base-R aggregation reconciled transcript-level
estimated fragments and TPM values against the imported
gene-level matrices.

Estimated fragment counts are not represented as directly
observed integer gene counts.

## Duplicate-aware sensitivity analysis

The conservative expression matrices excluded represented
genes affected by cross-gene duplicate relationships.

| Metric | Value |
| --- | ---: |
| Full matrix dimensions | 78,277 genes x 2 samples |
| Conservative matrix dimensions | 77,681 genes x 2 samples |
| Represented genes excluded | 596 |
| Gene rows retained | 99.238601% |
| Estimated fragment retention | 99.061394%-99.443450% |

Conservative TPM values were retained on their original scale
and were not renormalised after gene exclusion.

The separate historical mapping-sensitivity experiment was
not rerun during expression-level replay.

The results quantify technical sensitivity to the specified
ambiguity exclusions rather than disease-related effects.

## Reproducibility assessment

The release evidence establishes three distinct levels
of computational validation.

### Historical workflow evidence

Eleven successful historical Nextflow task records were
verified across raw quality control, preprocessing,
reference indexing and transcript quantification.

These task records may include completed or cached tasks.

### Historical integrity verification

The replay controller verified 174 SHA-256 entries,
including the affected-gene list, and four publisher
FASTQ MD5 checksums.

This includes source, metadata, reference and historical
input/output integrity checks.

The total is a count of verification entries rather than
a claim that all entries represent distinct physical files.

### Same-machine expression replay

The gene-level expression import was independently rerun
using the verified historical quantification outputs,
reference mapping and affected-gene inventory.

All 12 regenerated outputs were byte-identical to their
historical counterparts, including both serialized
tximport RDS objects.

The release audit independently rehashed all 12 output
pairs and verified the expression-matrix dimensions,
gene exclusions and scientific scope.

The full FASTQ-to-expression Nextflow workflow was not
freshly executed during this replay.

## Limitations

- The raw sequencing pilot contains only two samples.
- The pilot does not support differential expression inference.
- Mapping-quality review remains open.
- Unmapped read composition has not been established.
- The Salmon index does not include genome decoys.
- Fresh end-to-end replay has not been validated.
- Cross-platform environment restoration has not been tested.
- Independent biological replication has not been established.
- Dataset-specific redistribution rights remain unconfirmed.

## Data governance

The release is designed to contain analytical source code,
environment specifications and aggregate technical evidence.

Raw sequencing files, individual expression matrices,
clinical metadata and machine-specific execution paths
are not included in this documentation or its aggregate
reproducibility evidence.

Public accessibility of a research dataset does not
establish unrestricted redistribution rights.

Users must obtain and use external research inputs under
the applicable source terms and institutional requirements.

See the [data governance document](research/data-governance.md).

## Reproduction and source code

- [Raw RNA-seq workflow guide](../workflows/nextflow/gse89408-pilot/README.md)
- [Aggregate reproducibility evidence](../workflows/nextflow/gse89408-pilot/reproducibility.json)
- [Analytical source checksums](../workflows/nextflow/gse89408-pilot/source_checksums.json)
- [Gene-expression import](../src/R/transcriptomics/import_gse89408_expression.R)
- [Separate statistical cohort workflow](../workflows/snakemake/bulk_transcriptomics/README.md)
