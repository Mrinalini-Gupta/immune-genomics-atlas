# Snakemake workflows

Snakemake supports downstream statistical research
orchestration within ImmuneGenomics Atlas.

## Implemented workflows

| Workflow | Purpose | Validation |
|---|---|---|
| [Smoke test](smoke/Snakefile) | Workflow and incremental execution | Tested |
| [Bulk transcriptomics](bulk_transcriptomics/README.md) | Statistical analysis replay | Same-machine replay passed |

## Bulk transcriptomics

The statistical workflow uses the publisher-supplied
GSE89408 cohort expression matrix.

Its analytical stages include:

1. Cohort expression audit.
2. Exploratory data analysis.
3. Primary edgeR inference.
4. Secondary edgeR inference.
5. Limma-voom sensitivity analysis.
6. DESeq2 sensitivity analysis.
7. Provisional annotation audit.
8. Historical annotation reconciliation.
9. Over-representation analysis.
10. Ranked gene-set enrichment.
11. Integrated pathway evidence.

The documented same-machine replay completed eleven
statistical stages with 148 successful table comparisons.

Some historical inline validation routines were replaced
by replay comparisons. Original checkpoints remain
required.

See:

- [Statistical workflow guide](bulk_transcriptomics/README.md)
- [Cohort scientific summary](../../docs/bulk-transcriptomics-pilot.md)
- [Reproducibility evidence](bulk_transcriptomics/reproducibility.json)
- [Analytical source integrity](bulk_transcriptomics/source_checksums.json)

## Separation from raw sequencing analysis

The statistical cohort matrix is not generated from
the separate two-sample Nextflow raw sequencing pilot.

The latter demonstrates sequencing processing and
technical reproducibility only.

## Validation limitations

Same-machine replay is not independent biological
replication or cross-platform restoration.

The workflow is not a clean-room reproduction from
a standalone repository clone.

Exploratory differential-expression and pathway
findings require additional scientific validation.

## Future development

- Portable environment restoration.
- Additional statistical workflow integration.
- Statistical genetics orchestration.
- Molecular and cellular evidence integration.
- Production-scale execution validation.
