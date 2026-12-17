# Bulk transcriptomics pilot

## Cohort

- 218 original synovial tissue samples.
- 25,049 original expression features.
- 165 primary analysis samples.
- 140 rheumatoid arthritis cases.
- 25 healthy controls.
- 20,177 primary tested features.

## Statistical evidence

Age- and sex-adjusted edgeR quasi-likelihood inference
was used as the primary statistical method.

Limma-voom and DESeq2 provided complementary
statistical sensitivity analyses.

Fractional RSEM counts were retained for edgeR and
limma-voom. DESeq2 used a separately rounded copy.

## Integrated results

- 12,446 three-method consensus features.
- 10,423 three-method multi-contrast features.
- 4,590 multi-contrast large-effect features.
- 18,723 historically supported gene mappings.
- 389 robust GSEA pathways.
- 200 ORA-supported robust pathways.
- 1,173 leading-edge expression candidates.

## Raw RNA sequencing pilot

A separate two-sample technical pilot implemented
FastQC, fastp, Salmon and tximport.

Salmon mapping rates were approximately 40.70%
and 58.27%. Both require further investigation.

The two-sample pilot was not the source of the
published 218-sample expression matrix.

No differential expression inference was performed
using the two raw sequencing samples.

## Reproducibility

All eleven statistical stages were replayed through
Snakemake, with 148 successful table comparisons.

The workflow completed all thirteen jobs in
240.316 seconds on the original machine.

## Scientific limitations

- Same-machine replay is not independent replication.
- Cross-platform restoration remains untested.
- Original local checkpoints are still required.
- Some inline validators were replaced by replay checks.
- Historical annotation remains incomplete.
- Some fgsea p-values may be overestimated.
- Treatment, batch and tissue composition may confound results.
- Dataset-specific reuse rights remain unresolved.
- Expression candidates are not validated therapeutic targets.
- Raw-read workflow publication is a separate checkpoint.

## Data protection

Raw sequencing files, expression matrices, sample-level
metadata and generated results remain locally protected.
