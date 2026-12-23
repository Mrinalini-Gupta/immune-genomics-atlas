# Single-cell pseudobulk expression

[Back to research results](../README.md)

## Research question

Which lineage-specific expression differences are supported,
and how sensitive are the results to model implementation
and minimum-effect testing?

## Statistical methods

Biological-sample pseudobulk models were evaluated in
endothelial, fibroblast and myeloid populations.

Historical, modern and legacy edgeR quasi-likelihood results
were compared with complementary DESeq2 and limma inference.
Minimum-effect and pooled testing-family analyses were
evaluated separately.

## Results

The three populations contribute 31,456 primary lineage-gene
testing records.

The controlled modern edgeR myeloid model identified 37 local
discoveries compared with 35 historically and one under
the legacy implementation.

DESeq2 identified 25 pooled minimum-effect discoveries at
absolute log2 fold change 0.5, but none at threshold 1.
Limma identified no pooled minimum-effect discoveries.

TMEM196 shows consistent negative estimated effects across
ordinary analytical frameworks, but significance and feature
retention remain method- and sample-sensitive.

## Scientific interpretation

The principal result is sensitivity of statistical evidence
despite closely concordant expression-effect estimates.
TMEM196 remains an exploratory candidate.

## Figures

### G01 QL effect concordance

![G01 QL effect concordance](figures/G01_QL_effect_concordance.png)

**Figure interpretation.** Effect concordance under controlled modern and legacy quasi-likelihood implementations.

[Vector PDF](figures/G01_QL_effect_concordance.pdf)

### G02 QL probability concordance

![G02 QL probability concordance](figures/G02_QL_probability_concordance.png)

**Figure interpretation.** Probability sensitivity to quasi-likelihood implementation.

[Vector PDF](figures/G02_QL_probability_concordance.pdf)

### G03 QL discovery sensitivity

![G03 QL discovery sensitivity](figures/G03_QL_discovery_sensitivity.png)

**Figure interpretation.** Historical and controlled-refit local differential-expression discovery counts.

[Vector PDF](figures/G03_QL_discovery_sensitivity.pdf)

### G04 Final minimum effect inference

![G04 Final minimum effect inference](figures/G04_Final_minimum_effect_inference.png)

**Figure interpretation.** Formal minimum-effect inference under complementary biological-sample models.

[Vector PDF](figures/G04_Final_minimum_effect_inference.pdf)

### G05 Numerical failure diagnostics

![G05 Numerical failure diagnostics](figures/G05_Numerical_failure_diagnostics.png)

**Figure interpretation.** Invalid probability records from excluded edgeR minimum-effect configurations.

[Vector PDF](figures/G05_Numerical_failure_diagnostics.pdf)

### TMEM196 statistical evidence

![Exact model evidence](figures/T02_TMEM196_exact_model_evidence.png)

**Figure interpretation.** Ordinary expression effects are negative
across all evaluated models, but statistical support varies.
DESeq2 supports the minimum absolute log2 fold-change threshold of
0.5 after pooled correction, whereas neither complementary method
supports the threshold of 1 after pooled correction.

Six of eight omission refits retain negative estimated effects;
two are filtered out. No fitting failures occur.

Historical pooled FDR is not available in the supplied exact
source tables and is not reconstructed from rounded values.

[Vector PDF](figures/T02_TMEM196_exact_model_evidence.pdf)

## Numerical evidence

- [Exact TMEM196 model evidence](tables/TMEM196_exact_model_evidence.tsv)

- [QL_statistic_diagnostics.tsv](tables/QL_statistic_diagnostics.tsv)
- [TMEM196_controlled_QL_evidence.tsv](tables/TMEM196_controlled_QL_evidence.tsv)
- [TMEM196_controlled_pooled_evidence.tsv](tables/TMEM196_controlled_pooled_evidence.tsv)
- [TMEM196_omission_summary.tsv](tables/TMEM196_omission_summary.tsv)
- [TMEM196_valid_method_evidence.tsv](tables/TMEM196_valid_method_evidence.tsv)
- [biological_sample_inventory.tsv](tables/biological_sample_inventory.tsv)
- [controlled_QL_pooled_discoveries.tsv](tables/controlled_QL_pooled_discoveries.tsv)
- [controlled_QL_summary.tsv](tables/controlled_QL_summary.tsv)
- [cross_method_agreement.tsv](tables/cross_method_agreement.tsv)
- [formal_inference_summary.tsv](tables/formal_inference_summary.tsv)
- [historical_model_comparison.tsv](tables/historical_model_comparison.tsv)
- [primary_expression_summary.tsv](tables/primary_expression_summary.tsv)
- [aggregate_omission_fit_inventory.tsv](tables/aggregate_omission_fit_inventory.tsv)

## Reproducibility

The associated source code and frozen analytical checkpoints provide the evidence provenance. Checkpoint-dependent scripts are not represented as independently portable workflows.

- [controlled_QL_comparison.R](analysis/controlled_QL_comparison.R)
- [inference.R](analysis/inference.R)

## Limitations

Small biological-sample counts limit power and model
stability. The 597 invalid edgeR minimum-effect probabilities
were excluded rather than clipped or repaired.
No independent expression validation is established.

## Release status

Local scientific review candidate. Public redistribution and source-portability review remain required.

## Data sources

[Dataset accessions and source attribution](../DATA_SOURCES.md)

[Reproducibility requirements](../REPRODUCIBILITY.md)

## Additional analysis source

- [controlled_QL_comparison.R](analysis/controlled_QL_comparison.R)
- [exact_TMEM196.R](analysis/exact_TMEM196.R)
- [inference.R](analysis/inference.R)
