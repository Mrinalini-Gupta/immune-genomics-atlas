# Synthetic single-cell statistical genomics

Milestone IV extends the synthetic QC, cellular discovery and
annotation benchmarks with donor-level statistical inference.

## Scientific scope

The benchmark contains 18 synthetic donors, six biological cell
populations, three disease groups and 3,000 original genes.

Seven analytical datasets compare baseline QC, experimental hybrid
QC, cluster annotation, individual marker annotation and the clean
simulation oracle.

The primary dataset is A1: baseline QC with cluster annotation.
The donor is the biological replication unit.

## Analytical stages

1. Donor-level composition estimation.
2. Batch-adjusted differential abundance regression and exact
   stratified permutation tests.
3. QC-induced composition bias decomposition.
4. Sparse aggregation of original integer pseudobulk counts.
5. Expression filtering, experimental design and TMM normalisation.
6. Modern robust edgeR quasi-likelihood differential expression.
7. DESeq2 Wald-test sensitivity analysis.
8. Programmed signal recovery and oracle comparison.

The primary differential expression reporting family includes all
eligible gene-population-contrast hypotheses within a dataset.

## Main results

The primary edgeR dataset-wide analysis recovered 63 of 120
programmed signal hypotheses, with three programmed-null discoveries.

DESeq2 recovered 71 programmed signals, with 14 programmed-null
discoveries. Same-direction consensus recovered 58 programmed
signals, with three programmed-null discoveries.

All 120 programmed signals remained eligible for inference.
Both frameworks correctly estimated the direction of all 120
programmed effects in the primary dataset.

Improved synthetic doublet detection did not uniformly improve
downstream composition estimates, effect estimation and discoveries.

## Computational reproducibility

A fresh upstream replay reproduced all 464 historical scalar
metrics and ten upstream aggregate tables exactly.

All eight downstream statistical stages were subsequently replayed.
All 107 scientific tables were byte-identical, comprising
1,289,005 table rows and 29,087,479 data fields.

No numerical tolerance was needed.

See `reproducibility.md` for execution instructions and the
statistical benchmark directory for aggregate results and provenance.

## Limitations

This is a fixed synthetic benchmark, not a validated clinical
analysis package or general-purpose single-cell workflow.

Programmed absolute-expression effects are not necessarily
identical to normalised relative-expression estimands.
Programmed-null discoveries therefore do not automatically
establish statistical false positives.

Observed signal recovery and off-target discovery proportions
from one synthetic cohort do not establish general statistical
power or repeated-sampling false discovery rate control.

Same-direction agreement between two methods is not independent
biological replication.

The hybrid QC method remains experimental. Real human biological
data analysis has not been approved by this benchmark.
