# Bulk transcriptomic research report

**Immune Genomics Atlas**

**Researcher:** Mrinalini Gupta

Differential expression, cohort structure and statistical robustness.

[Research reports index](README.md) |
[Main repository](../README.md) |
[Scientific results](../results/README.md)

> This report describes exploratory computational research.
> The findings have not undergone independent biological
> replication or peer review. They are not clinical
> recommendations.

## Research question

Which transcriptional differences distinguish rheumatoid
arthritis from healthy controls, and how sensitive are
the resulting discoveries to statistical methodology?

## Cohort and analytical design

The primary analysis uses the GSE89408 transcriptomic
resource. The reconstructed analytical cohort contains
140 rheumatoid arthritis and 25 healthy samples.

The primary design adjusts for age and sex and contains
20,177 retained features.

Cohort balance, library composition and expression
availability remain important considerations.

## Statistical methods

The analysis compares edgeR quasi-likelihood inference,
limma-voom and DESeq2.

Ordinary differential-expression tests address a
zero-effect null hypothesis. Formal minimum-effect
tests address whether the magnitude of the underlying
effect exceeds a specified threshold.

Filtering observed effect estimates after significance
testing is not equivalent to formal minimum-effect
hypothesis testing.

## Discovery evidence

The historical primary edgeR analysis identifies
14,885 FDR-significant features.

The following executed numerical outputs describe the
formal inference families and their discovery fractions.
The denominators differ where features are unavailable
for a particular method.

### Method-specific discovery fractions

```text
method | threshold | discoveries | available | percent_all | percent_available
----------------------------------------------------------------------
DESeq2 | 0 | 14626 | 19888 | 72.48848 | 73.54183
Historical_edgeR_QL | 0 | 14885 | 20177 | 73.77212 | 73.77212
Limma_voom | 0 | 14177 | 20177 | 70.26317 | 70.26317
DESeq2 | 0.5 | 7910 | 19888 | 39.20305 | 39.77273
Limma_voom | 0.5 | 7380 | 20177 | 36.5763 | 36.5763
DESeq2 | 1 | 3257 | 19888 | 16.14214 | 16.37671
Limma_voom | 1 | 2023 | 20177 | 10.02627 | 10.02627
```

![H01 Bulk formal minimum effect](../results/bulk_transcriptomics/figures/H01_Bulk_formal_minimum_effect.png)

**Figure.** Method-specific discovery evidence across formal
minimum-effect criteria. Increasing the effect
threshold changes the statistical question.

[Open original PNG](../results/bulk_transcriptomics/figures/H01_Bulk_formal_minimum_effect.png)

![H03 Observed vs formal effect](../results/bulk_transcriptomics/figures/H03_Observed_vs_formal_effect.png)

**Figure.** Comparison between observed effect-size filtering
and formal minimum-effect inference. These
procedures must not be treated as interchangeable.

[Open original PNG](../results/bulk_transcriptomics/figures/H03_Observed_vs_formal_effect.png)

## Cross-method agreement

Agreement between statistical methods is assessed
using the intersection and union of discovery sets
and Spearman correlation of estimated effects.

A high effect correlation does not require identical
statistical significance decisions.

### Independent reconstruction of method agreement

```text
Threshold: 0 | shared: 13252 | Jaccard: 0.859069 | effect Spearman: 0.960711323086688
Threshold: 0.5 | shared: 6395 | Jaccard: 0.725057 | effect Spearman: 0.960711323086688
Threshold: 1 | shared: 1744 | Jaccard: 0.497859 | effect Spearman: 0.960711323086688
```

![H02 Bulk directional consensus](../results/bulk_transcriptomics/figures/H02_Bulk_directional_consensus.png)

**Figure.** Cross-method discovery and direction agreement
across the evaluated effect criteria.

[Open original PNG](../results/bulk_transcriptomics/figures/H02_Bulk_directional_consensus.png)

## Cohort imbalance and secondary comparisons

Differences in age, sex and sequencing-related
quantities can affect cross-sectional inference.
Adjustment reduces specific measured confounding
but does not establish causal identification.

### Cohort imbalance and secondary contrasts

```text
Covariate imbalance:
covariate | standardised_difference
----------------------------------------------------------------------
Age model covariate | 1.12856475958523
Log10 DESeq2 size factor | 0.958072260204717
Log10 retained count total | 0.549760370114546
Male indicator | -0.354943134552301

Secondary contrasts:
C01_early_RA_vs_healthy | local discovery fraction: 0.6881 | pooled discovery fraction: 0.677
C02_established_RA_vs_healthy | local discovery fraction: 0.7253 | pooled discovery fraction: 0.7113
C03_established_vs_early_RA | local discovery fraction: 0.0956 | pooled discovery fraction: 0.2119
C04_all_RA_vs_OA | local discovery fraction: 0.6569 | pooled discovery fraction: 0.6477
```

![H09 Cohort balance](../results/bulk_transcriptomics/figures/H09_Cohort_balance.png)

**Figure.** Covariate and library composition summaries for
assessing the balance of the primary comparison.

[Open original PNG](../results/bulk_transcriptomics/figures/H09_Cohort_balance.png)

![H12 Early established RA concordance](../results/bulk_transcriptomics/figures/H12_Early_established_RA_concordance.png)

**Figure.** Concordance of early and established RA expression
contrasts. Shared controls and cross-sectional
categories limit independence and temporal interpretation.

[Open original PNG](../results/bulk_transcriptomics/figures/H12_Early_established_RA_concordance.png)

## Interpretation

The bulk data contain substantial differential-expression
evidence. However, the proportion of significant features
should be interpreted conditional on the analysed cohort,
statistical model, normalization and available feature
universe.

Fractional expression counts require explicit attention
to method-specific input handling.

Large estimated effects can arise in sparse expression
settings, where estimates may have substantial uncertainty.

## Conclusions

The bulk investigation supports a broad difference in
expression profiles within the analysed rheumatoid
arthritis comparison. Stronger evidence requires
independent cohorts, consistent covariate information
and robust cross-study replication.

## Underlying scientific evidence

### Bulk transcriptomics

- [Scientific module documentation](../results/bulk_transcriptomics/README.md)
- [Executed research notebook](../notebooks/01_bulk_transcriptomics.ipynb)

**Numerical evidence tables**

- [abundance_stratified_discovery_summary.tsv](../results/bulk_transcriptomics/tables/abundance_stratified_discovery_summary.tsv)
- [bulk_formal_inference_summary.tsv](../results/bulk_transcriptomics/tables/bulk_formal_inference_summary.tsv)
- [bulk_minimum_effect_agreement.tsv](../results/bulk_transcriptomics/tables/bulk_minimum_effect_agreement.tsv)
- [cohort_covariate_summary.tsv](../results/bulk_transcriptomics/tables/cohort_covariate_summary.tsv)
- [cohort_standardised_differences.tsv](../results/bulk_transcriptomics/tables/cohort_standardised_differences.tsv)
- [direct_stage_evidence_summary.tsv](../results/bulk_transcriptomics/tables/direct_stage_evidence_summary.tsv)
- [discordant_feature_summary.tsv](../results/bulk_transcriptomics/tables/discordant_feature_summary.tsv)
- [early_established_RA_concordance.tsv](../results/bulk_transcriptomics/tables/early_established_RA_concordance.tsv)
- [extreme_effect_summary.tsv](../results/bulk_transcriptomics/tables/extreme_effect_summary.tsv)
- [historical_edgeR_object_audit.tsv](../results/bulk_transcriptomics/tables/historical_edgeR_object_audit.tsv)
- [model_summary.tsv](../results/bulk_transcriptomics/tables/model_summary.tsv)
- [observed_filter_vs_formal_inference.tsv](../results/bulk_transcriptomics/tables/observed_filter_vs_formal_inference.tsv)
- [secondary_full_family_audit.tsv](../results/bulk_transcriptomics/tables/secondary_full_family_audit.tsv)
- [secondary_pooled_count_verification.tsv](../results/bulk_transcriptomics/tables/secondary_pooled_count_verification.tsv)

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
