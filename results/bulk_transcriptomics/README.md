# Bulk transcriptomic analysis

[Back to research results](../README.md)

## Research question

How extensive are RA-associated transcriptomic differences,
and do the findings persist under complementary statistical
models and formal minimum-effect inference?

## Statistical methods

The primary analysis compared 140 RA samples with 25 healthy
controls using age- and sex-adjusted expression models.
The historical edgeR quasi-likelihood model was evaluated
alongside limma-voom and DESeq2.

Formal minimum-effect hypotheses were evaluated at absolute
log2 fold-change thresholds of 0.5 and 1. BH correction was
applied separately within each method and threshold.

## Results

Among 20,177 tested features, the historical edgeR analysis
identified 14,885 discoveries at FDR below 0.05.
The saved fitted object reproduced this discovery set exactly.

DESeq2 and limma identified 14,626 and 14,177 ordinary
discoveries, respectively. Formal minimum twofold inference
identified 3,257 and 2,023 discoveries, with 1,744
same-direction features supported by both methods.

The early and established RA contrasts showed strong
cross-sectional expression-effect concordance. The direct
established-versus-early comparison produced substantially
fewer discoveries than either disease-versus-healthy contrast.

All 289 unavailable DESeq2 probability tests were associated
with Cook's-distance filtering. Disabling that filter
diagnostically did not alter the released inference.

## Scientific interpretation

The extensive transcriptomic signal is not restricted to one
statistical implementation. However, formal minimum-effect
tests considerably reduce the discovery burden relative to
ordinary significance combined with observed fold-change
filtering.

Agreement across frameworks represents complementary analysis
of the same cohort, rather than independent replication.

## Figures

### H01 Bulk formal minimum effect

![H01 Bulk formal minimum effect](figures/H01_Bulk_formal_minimum_effect.png)

**Figure interpretation.** Formal bulk minimum-effect discoveries by statistical method. Threshold zero denotes ordinary differential-expression testing.

[Vector PDF](figures/H01_Bulk_formal_minimum_effect.pdf)

### H02 Bulk directional consensus

![H02 Bulk directional consensus](figures/H02_Bulk_directional_consensus.png)

**Figure interpretation.** Same-direction cross-method discoveries on jointly evaluable features. Shared evidence is not independent replication.

[Vector PDF](figures/H02_Bulk_directional_consensus.pdf)

### H03 Observed vs formal effect

![H03 Observed vs formal effect](figures/H03_Observed_vs_formal_effect.png)

**Figure interpretation.** Comparison of observed effect filtering with formal minimum-effect hypothesis testing.

[Vector PDF](figures/H03_Observed_vs_formal_effect.pdf)

### H05 Historical bulk MA

![H05 Historical bulk MA](figures/H05_Historical_bulk_MA.png)

**Figure interpretation.** Historical bulk expression-effect estimates against average expression abundance.

[Vector PDF](figures/H05_Historical_bulk_MA.pdf)

### H06 Extreme effect sparsity

![H06 Extreme effect sparsity](figures/H06_Extreme_effect_sparsity.png)

**Figure interpretation.** Extreme DESeq2 effects and observed group-level count sparsity.

[Vector PDF](figures/H06_Extreme_effect_sparsity.pdf)

### H07 Extreme effect uncertainty

![H07 Extreme effect uncertainty](figures/H07_Extreme_effect_uncertainty.png)

**Figure interpretation.** Relationship between estimated effect magnitude and Wald standard error.

[Vector PDF](figures/H07_Extreme_effect_uncertainty.pdf)

### H08 DESeq2 test availability

![H08 DESeq2 test availability](figures/H08_DESeq2_test_availability.png)

**Figure interpretation.** Original DESeq2 test availability and Cook's-filtered records.

[Vector PDF](figures/H08_DESeq2_test_availability.pdf)

### H09 Cohort balance

![H09 Cohort balance](figures/H09_Cohort_balance.png)

**Figure interpretation.** Descriptive age, sex and technical cohort imbalance.

[Vector PDF](figures/H09_Cohort_balance.pdf)

### H11 Abundance stratified discoveries

![H11 Abundance stratified discoveries](figures/H11_Abundance_stratified_discoveries.png)

**Figure interpretation.** Discovery fractions stratified by average expression abundance.

[Vector PDF](figures/H11_Abundance_stratified_discoveries.pdf)

### H12 Early established RA concordance

![H12 Early established RA concordance](figures/H12_Early_established_RA_concordance.png)

**Figure interpretation.** Early and established RA effect concordance using shared controls.

[Vector PDF](figures/H12_Early_established_RA_concordance.pdf)

### H13 Direct stage evidence

![H13 Direct stage evidence](figures/H13_Direct_stage_evidence.png)

**Figure interpretation.** Direct disease-stage evidence within discovery-set categories.

[Vector PDF](figures/H13_Direct_stage_evidence.pdf)

### H14 Secondary contrast summary

![H14 Secondary contrast summary](figures/H14_Secondary_contrast_summary.png)

**Figure interpretation.** Within-contrast and pooled BH discoveries across four secondary disease contrasts.

[Vector PDF](figures/H14_Secondary_contrast_summary.pdf)

### H15 Final bulk formal volcano

![H15 Final bulk formal volcano](figures/H15_Final_bulk_formal_volcano.png)

**Figure interpretation.** Formal minimum-effect differential expression. Vertical lines indicate tested minimum-effect thresholds.

[Vector PDF](figures/H15_Final_bulk_formal_volcano.pdf)

## Numerical evidence

- [abundance_stratified_discovery_summary.tsv](tables/abundance_stratified_discovery_summary.tsv)
- [bulk_formal_inference_summary.tsv](tables/bulk_formal_inference_summary.tsv)
- [bulk_minimum_effect_agreement.tsv](tables/bulk_minimum_effect_agreement.tsv)
- [cohort_covariate_summary.tsv](tables/cohort_covariate_summary.tsv)
- [cohort_standardised_differences.tsv](tables/cohort_standardised_differences.tsv)
- [direct_stage_evidence_summary.tsv](tables/direct_stage_evidence_summary.tsv)
- [discordant_feature_summary.tsv](tables/discordant_feature_summary.tsv)
- [early_established_RA_concordance.tsv](tables/early_established_RA_concordance.tsv)
- [extreme_effect_summary.tsv](tables/extreme_effect_summary.tsv)
- [historical_edgeR_object_audit.tsv](tables/historical_edgeR_object_audit.tsv)
- [model_summary.tsv](tables/model_summary.tsv)
- [observed_filter_vs_formal_inference.tsv](tables/observed_filter_vs_formal_inference.tsv)
- [secondary_full_family_audit.tsv](tables/secondary_full_family_audit.tsv)
- [secondary_pooled_count_verification.tsv](tables/secondary_pooled_count_verification.tsv)

## Reproducibility

The associated source code and frozen analytical checkpoints provide the evidence provenance. Checkpoint-dependent scripts are not represented as independently portable workflows.

- [bulk_inference.R](analysis/bulk_inference.R)
- [final_corrections.R](analysis/final_corrections.R)
- [original_biological_resolution.R](analysis/original_biological_resolution.R)
- [repair_H08.R](analysis/repair_H08.R)

## Limitations

Age imbalance, technical differences and potential differences
in treatment and cellular composition remain important.
These models do not establish causal disease effects.
Extreme expression estimates require particular caution.
Disease-stage comparisons are cross-sectional rather than
longitudinal.

## Release status

Local scientific review candidate. Public redistribution and source-portability review remain required.

## Data sources

[Dataset accessions and source attribution](../DATA_SOURCES.md)

[Reproducibility requirements](../REPRODUCIBILITY.md)

## Additional analysis source

- [bulk_inference.R](analysis/bulk_inference.R)
- [final_corrections.R](analysis/final_corrections.R)
- [original_biological_resolution.R](analysis/original_biological_resolution.R)
- [repair_H08.R](analysis/repair_H08.R)
