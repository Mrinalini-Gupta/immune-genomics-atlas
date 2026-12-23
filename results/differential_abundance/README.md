# Biological-sample differential abundance

[Back to research results](../README.md)

## Research question

Do selected synovial population abundances differ between
RA and PsA biological samples?

## Statistical methods

Six selected population-level abundance comparisons were
evaluated using four RA and five PsA samples. Exact permutation
tests enumerate the 126 possible disease-label allocations.
BH adjustment addresses the six population comparisons.

Leave-one-sample-out effects describe sensitivity to individual
samples and are not confidence intervals.

## Results

No population achieved BH FDR below 0.05.

Fibroblast abundance showed an observed RA-minus-PsA difference
of approximately -16.51 percentage points, while endothelial
abundance showed approximately +9.72 percentage points.

These are exploratory effect estimates rather than
statistically established disease-associated abundance changes.

## Scientific interpretation

Potential differences warrant investigation in larger cohorts,
but the current biological-sample evidence is insufficient
to establish population-specific disease associations.

## Figures

### A01 Differential abundance effects

![A01 Differential abundance effects](figures/A01_Differential_abundance_effects.png)

**Figure interpretation.** Observed biological-sample abundance effects and omission ranges. Ranges are not confidence intervals.

[Vector PNG](figures/A01_Differential_abundance_effects.png)

### A02 Exact permutation distributions

![A02 Exact permutation distributions](figures/A02_Exact_permutation_distributions.png)

**Figure interpretation.** Exact disease-label permutation distributions and observed abundance effects.

[Vector PNG](figures/A02_Exact_permutation_distributions.png)

### A03 Differential abundance probabilities

![A03 Differential abundance probabilities](figures/A03_Differential_abundance_probabilities.png)

**Figure interpretation.** Exact permutation probabilities and within-family BH FDR.

[Vector PNG](figures/A03_Differential_abundance_probabilities.png)

## Numerical evidence

- [permutation_probability_verification.tsv](tables/permutation_probability_verification.tsv)
- [primary_B2_abundance_results.tsv](tables/primary_B2_abundance_results.tsv)

## Reproducibility

The associated source code and frozen analytical checkpoints provide the evidence provenance. Checkpoint-dependent scripts are not represented as independently portable workflows.


## Limitations

Exact permutation inference assumes appropriate exchangeability.
Small sample sizes and unavailable clinical adjustment limit
interpretation. The selected populations do not constitute
a complete compositional analysis.

## Release status

Local scientific review candidate. Public redistribution and source-portability review remain required.

## Data sources

[Dataset accessions and source attribution](../DATA_SOURCES.md)

[Reproducibility requirements](../REPRODUCIBILITY.md)

## Additional analysis source
