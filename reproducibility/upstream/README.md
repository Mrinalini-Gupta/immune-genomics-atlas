# Original-source reconstruction

## Bulk transcriptomics

The original GSE89408 publisher-deposited count matrix
contains 25,049 features and 218 sample columns.

The historical source matrix, joined metadata, GEO SOFT
metadata and reference annotation were checksum verified.

Original cohort-audit and exploratory preprocessing
scripts were replayed using the recovered inputs.

The original clinical eligibility rules, feature filtering,
covariate design and TMM normalisation reconstructed the
primary analytical input with 20,177 features and 165 samples.

All 17 input-equivalence comparisons passed with zero
observed differences.

The independently executed primary statistical model
controller reproduced all seven historical edgeR,
limma and DESeq2 inference benchmarks.

A previously completed same-machine statistical replay
also reported 148 table comparisons across 11 stages.
The historical stage reports and their declared output
checksums were verified.

The historical replay was not repeated during this audit.

## Single-cell transcriptomics

The original GSE200815 and GSE246416 supplementary
archives match their historical SHA256 acquisition records.

Archive-member checks and sparse matrix dimension checks
were executed against recovered local extracted files.

The aggregate source structure summary reports successful
and unresolved checks separately. Matrix header validation
does not constitute verification of every sparse coordinate.

The source archives contain deposited expression data,
not a complete original sequencing-read reconstruction.

## Source verification

The single-cell source validation utility accepts explicit
archive and extracted-data roots.

    python3 reproducibility/upstream/verify_singlecell_sources.py \
      --archives /path/to/archives \
      --extracted /path/to/extracted \
      --manifest reproducibility/upstream/evidence/singlecell_archive_verification.tsv \
      --output /path/to/new_validation_directory

Detailed archive-member validation outputs remain local.

## Numerical evidence

- [Bulk primary input equivalence](evidence/bulk_primary_input_equivalence.tsv)
- [Historical bulk replay](evidence/bulk_historical_replay.tsv)
- [Historical bulk input checksums](evidence/bulk_historical_inputs.tsv)
- [Single-cell archive identity](evidence/singlecell_archive_verification.tsv)
- [Single-cell source structure](evidence/singlecell_source_structure_summary.tsv)

## Limitations

The bulk reconstruction begins with the deposited count
matrix and recovered metadata, not original FASTQ reads.

The single-cell source verification does not itself replay
cell calling, doublet removal, integration, annotation or
pseudobulk construction.

Independent software installation remains unverified.

Original reference-resource use and redistribution
conditions require separate review.

Computational reproduction does not establish independent
biological replication.
