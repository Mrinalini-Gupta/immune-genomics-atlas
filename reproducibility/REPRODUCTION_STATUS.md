# Scientific reproducibility status

## Validated computational evidence

The project provides an exploratory analysis of immune
and stromal transcriptomic variation in inflammatory
arthritis, integrating bulk RNA sequencing, single-cell
expression, genetic associations, pathway evidence and
candidate prioritisation.

### Bulk transcriptomics

The original publisher-deposited GSE89408 count matrix
contains 25,049 features and 218 sample columns.

Replaying the historical cohort and preprocessing rules
reconstructed the primary analytical input containing
20,177 features and 165 biological sample records.

All 17 input-equivalence checks passed with zero observed
differences, including counts, sample and feature ordering,
design, library sizes, TMM factors and effective offsets.

Fresh primary edgeR, limma and DESeq2 fitting reproduced
all seven historical statistical benchmarks.

A previously completed same-machine statistical replay
reported 148 table comparisons across 11 stages. Its
stage reports and declared output hashes were verified.

### Single-cell transcriptomics

The original GSE200815 and GSE246416 archives match their
historical acquisition SHA256 checksums.

All 32 outer archive members and 15 nested matrix members
matched their recovered extracted files.

All 14 deposited sparse matrices matched their feature
and barcode file dimensions.

The deposited barcode universe must not be interpreted
as a confirmed biological-cell population.

Fresh primary pseudobulk model fitting reproduced selected
historical statistical benchmarks.

Historical integration reports document reproduction of
23 tables, comprising 235,109 rows and 9,138,432 compared
table values.

These historical reports were reconciled for consistency.
A fresh complete source-to-atlas replay was not performed
during the final publication preparation.

### Statistical safeguards

Four pseudobulk edgeR minimum-effect configurations
produced invalid probabilities affecting 597 values.

The affected inference families remain excluded.

Reproduction of a numerical failure does not establish
the validity of the rejected method.

TMEM196 is an exploratory finding with consistent negative
expression effects but model-dependent statistical support.

### Genetic and multi-omics evidence

The original RA GWAS summary-statistics file was verified
and processed using underflow-safe probability calculations.

Candidate scoring and rank sensitivity were reproduced
from recovered analytical evidence.

Candidate rankings are exploratory and do not establish
causal biological mechanisms or therapeutic efficacy.

## Outstanding reproducibility boundaries

The project does not claim:

- Complete FASTQ-to-results reproduction across all cohorts.
- Fresh execution of every single-cell preprocessing step.
- Independent biological replication.
- Independent installation of every historical environment.
- Exact reconciliation of every genomic reference release.
- Complete reconstruction of all original multi-omics inputs.
- Universal permission to redistribute third-party material.

Recovered input identities, numerical evidence and source
code support reproducibility within the documented scope.

Third-party acquisition and redistribution conditions must
be checked separately from computational validation.

## Reproducibility navigation

- [Main reproduction guide](README.md)
- [Validation scope](validation_scope.tsv)
- [Canonical numerical reconstruction](canonical/README.md)
- [Statistical model refitting](models/README.md)
- [Original-source reconstruction](upstream/README.md)
- [Reference resource observations](reference_resource_status.tsv)
- [Historical single-cell evidence](singlecell_historical_evidence.tsv)
