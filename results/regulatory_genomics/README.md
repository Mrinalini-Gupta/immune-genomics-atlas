# Regulatory genomics and multiomics context

[Back to research results](../README.md)

## Research question

Which regulatory signatures and candidate genomic-context
annotations remain informative across the completed
synovial analyses?

## Statistical methods

Regulatory signature evidence was evaluated across
analytical frameworks and omission sensitivity analyses.

Candidate genomic context incorporates local association
proximity and reference regulatory annotations.

## Results

Among 1,122 primary regulatory signature records,
495 satisfy the historical direction-robust definition.
No primary regulatory discoveries are supported at the
specified FDR threshold.

The multiomics checkpoint contains 540 candidate-lineage
records. Regulatory evidence is available for a subset,
whereas local genetic and regulatory-element evidence
is relatively sparse.

No candidate has all evaluated context layers present.

## Scientific interpretation

Direction consistency supplies exploratory context,
but should not be confused with statistically established
regulatory activity or causal gene regulation.

## Figures

### R01 Regulatory direction robustness

![R01 Regulatory direction robustness](figures/R01_Regulatory_direction_robustness.png)

**Figure interpretation.** Regulatory direction robustness, distinct from FDR-supported regulatory discovery.

[Vector PNG](figures/R01_Regulatory_direction_robustness.png)

### R02 Multiomics evidence coverage

![R02 Multiomics evidence coverage](figures/R02_Multiomics_evidence_coverage.png)

**Figure interpretation.** Coverage of candidate genetic, regulatory and multiomics context.

[Vector PNG](figures/R02_Multiomics_evidence_coverage.png)

## Numerical evidence

- [cross_study_regulatory_summary.tsv](tables/cross_study_regulatory_summary.tsv)
- [multiomics_evidence_coverage.tsv](tables/multiomics_evidence_coverage.tsv)
- [primary_multiomics_summary.tsv](tables/primary_multiomics_summary.tsv)
- [primary_regulatory_summary.tsv](tables/primary_regulatory_summary.tsv)
- [verified_regulatory_robustness.tsv](tables/verified_regulatory_robustness.tsv)

## Reproducibility

The associated source code and frozen analytical checkpoints provide the evidence provenance. Checkpoint-dependent scripts are not represented as independently portable workflows.


## Limitations

The analysis does not establish experimentally validated
regulation, causal genetic effects, eQTL colocalisation
or matched-patient multiomics.

## Release status

Local scientific review candidate. Public redistribution and source-portability review remain required.

## Data sources

[Dataset accessions and source attribution](../DATA_SOURCES.md)

[Reproducibility requirements](../REPRODUCIBILITY.md)

## Additional analysis source
