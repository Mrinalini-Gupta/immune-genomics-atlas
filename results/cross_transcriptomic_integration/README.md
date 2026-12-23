# Cross-transcriptomic integration

[Back to research results](../README.md)

## Research question

How concordant are gene-expression effects and pathway
enrichment across the bulk and synovial transcriptomic studies?

## Statistical methods

Gene and pathway records were matched across the completed
analyses using verified identifiers and comparable tested
feature definitions.

Spearman correlations summarise descriptive effect
concordance.

## Results

The integrated checkpoint contains 100,614 annotation-gene
records.

Matched gene-level effects show weak cross-study correlations,
while selected functional pathway comparisons exhibit
higher concordance, particularly in the Reactome comparisons.

The accompanying numerical tables report the population-
and database-specific denominators and correlation estimates.

## Scientific interpretation

Functional-level agreement can coexist with limited
gene-level concordance across distinct biological settings.

## Figures

### C01 Cross study gene concordance

![C01 Cross study gene concordance](figures/C01_Cross_study_gene_concordance.png)

**Figure interpretation.** Matched bulk and synovial expression effects under distinct disease contrasts.

[Vector PDF](figures/C01_Cross_study_gene_concordance.pdf)

### C02 Cross study pathway concordance

![C02 Cross study pathway concordance](figures/C02_Cross_study_pathway_concordance.png)

**Figure interpretation.** Matched pathway enrichment-score correlations by cell population and pathway database.

[Vector PDF](figures/C02_Cross_study_pathway_concordance.pdf)

## Numerical evidence

- [cross_study_candidate_summary.tsv](tables/cross_study_candidate_summary.tsv)
- [cross_study_gene_concordance.tsv](tables/cross_study_gene_concordance.tsv)
- [cross_study_pathway_concordance.tsv](tables/cross_study_pathway_concordance.tsv)

## Reproducibility

The associated source code and frozen analytical checkpoints provide the evidence provenance. Checkpoint-dependent scripts are not represented as independently portable workflows.


## Limitations

Bulk RA-versus-healthy and synovial RA-versus-PsA contrasts
are not interchangeable. This is cross-study contextual
integration, not independent replication or matched-patient
multiomics.

## Release status

Local scientific review candidate. Public redistribution and source-portability review remain required.

## Data sources

[Dataset accessions and source attribution](../DATA_SOURCES.md)

[Reproducibility requirements](../REPRODUCIBILITY.md)

## Additional analysis source
