# Statistical robustness report

**Immune Genomics Atlas**

**Researcher:** Mrinalini Gupta

Numerical diagnostics, inference boundaries and sensitivity analysis.

[Research reports index](README.md) |
[Main repository](../README.md) |
[Scientific results](../results/README.md)

> This report describes exploratory computational research.
> The findings have not undergone independent biological
> replication or peer review. They are not clinical
> recommendations.

## Purpose

A scientific result is only interpretable when the
statistical procedure, tested family, numerical behaviour
and assumptions are explicit.

This report consolidates the numerical safeguards
applied to the published research.

## Multiple-testing control

BH adjustment is interpreted within the corresponding
family of hypotheses.

Local population-specific adjustments are distinguished
from pooled adjustments across prespecified populations
or contrasts.

Different families can yield different adjusted
probabilities for the same underlying test statistic.

## Method-specific test availability

Unavailable tests are not automatically nonsignificant
tests. Denominator accounting must preserve unavailable,
rejected and valid observations separately.

### Statistical execution status

```text
Execution status counts:
PASS 23
REJECTED_NUMERICAL 4

Probability diagnostics:
Endothelial edgeR_legacy_TREAT_worst 0.5 | invalid probabilities: 79 | status: REJECTED_NUMERICAL
Endothelial edgeR_legacy_TREAT_worst 1 | invalid probabilities: 351 | status: REJECTED_NUMERICAL
Myeloid edgeR_legacy_TREAT_worst 0.5 | invalid probabilities: 35 | status: REJECTED_NUMERICAL
Myeloid edgeR_legacy_TREAT_worst 1 | invalid probabilities: 132 | status: REJECTED_NUMERICAL
```

### Unavailable DESeq2 tests

```text
retained_features | unavailable_original | restored_without_Cooks_filter | still_unavailable | all_zero_features
----------------------------------------------------------------------
20177 | 289 | 289 | 0 | 0
```

![H08 DESeq2 test availability](../results/bulk_transcriptomics/figures/H08_DESeq2_test_availability.png)

**Figure.** Availability of DESeq2 inference across retained
features. Missing test results require explicit
accounting rather than silent replacement.

[Open original PNG](../results/bulk_transcriptomics/figures/H08_DESeq2_test_availability.png)

## Minimum-effect statistical inference

Observed fold-change thresholds describe estimates.
Formal minimum-effect tests incorporate uncertainty
into the decision about the underlying effect magnitude.

The distinction is essential when interpreting
biologically meaningful expression differences.

![H03 Observed vs formal effect](../results/bulk_transcriptomics/figures/H03_Observed_vs_formal_effect.png)

**Figure.** Differences between post hoc observed-effect
filtering and formal minimum-effect inference.

[Open original PNG](../results/bulk_transcriptomics/figures/H03_Observed_vs_formal_effect.png)

## Numerical failure handling

Probability values outside the valid interval from
zero to one are numerical failures.

The affected pseudobulk test families were excluded
from valid inference rather than clipping the invalid
values or selectively retaining favourable results.

![G05 Numerical failure diagnostics](../results/pseudobulk_expression/figures/G05_Numerical_failure_diagnostics.png)

**Figure.** Diagnostics documenting numerical failures in
evaluated statistical test families.

[Open original PNG](../results/pseudobulk_expression/figures/G05_Numerical_failure_diagnostics.png)

## Candidate score sensitivity

Candidate rankings can be sensitive to the definition
and availability of underlying evidence components.

Nominal weighting, realised contribution and rank
robustness are distinct quantities.

Candidate ranking stability should not be interpreted
as a calibrated probability of biological validity.

## Computational validation evidence

### Validation record inventory

```text

 final_bulk_validation.tsv
check | status
----------------------------------------------------------------------
Four full secondary contrast families | PASS
80,100 feature-contrast tests | PASS
Historical local BH discoveries reproduced | PASS
Historical pooled BH discovery counts | PASS
Cohort axis formatting | PASS
Direct-stage percentage axis | PASS
Abundance denominators verified | PASS
DESeq2 missingness explained | PASS

 candidate_ablation_validation.tsv
check | status
----------------------------------------------------------------------
All 540 candidate-lineage records retained | PASS
All 458 unique genes retained | PASS
Four historical score formulae reproduced | PASS
Four historical gene rankings reproduced | PASS
MHC perturbation activity quantified | PASS
Nine ranking scenarios evaluated | PASS
Six individual evidence removals evaluated | PASS
Gene-level maximum score recalculated | PASS
Top-25 ties retained | PASS
No causal or therapeutic validation inferred | PASS

Validation evidence is read from published records.
A recorded check is not an independent new model fit.
```

## Interpretation

Statistical sensitivity is an important result in its own
right. A model-dependent conclusion should remain
explicitly model-dependent in the scientific narrative.

Recorded numerical agreement demonstrates consistency
of specified computations, not the correctness of every
biological assumption.

## Conclusions

The published analysis provides transparent statistical
safeguards and distinguishes verified computations,
unavailable inference and rejected numerical results.

These boundaries improve interpretability and prevent
stronger biological conclusions than the data support.

## Underlying scientific evidence

### Statistical validation

- [Scientific module documentation](../results/statistical_validation/README.md)
- [Executed research notebook](../notebooks/10_statistical_validation.ipynb)

**Numerical evidence tables**

- [DESeq2_unavailable_test_summary.tsv](../results/statistical_validation/tables/DESeq2_unavailable_test_summary.tsv)
- [candidate_ablation_validation.tsv](../results/statistical_validation/tables/candidate_ablation_validation.tsv)
- [execution_status.tsv](../results/statistical_validation/tables/execution_status.tsv)
- [final_bulk_validation.tsv](../results/statistical_validation/tables/final_bulk_validation.tsv)
- [formal_volcano_plotting_audit.tsv](../results/statistical_validation/tables/formal_volcano_plotting_audit.tsv)

## References and source provenance

Original studies, statistical methods and external resources
are attributed in the repository's consolidated reference
documentation.

- [Original data sources](../results/DATA_SOURCES.md)
- [Statistical and computational method references](../results/METHOD_REFERENCES.md)
- [Research bibliography](../docs/research/references.bib)
- [Research protocol](../docs/research/protocol.md)
- [Statistical analysis plan](../docs/research/statistical-analysis-plan.md)
- [Third-party notices](../THIRD_PARTY_NOTICES.md)
- [Reproducibility status](../reproducibility/REPRODUCTION_STATUS.md)
