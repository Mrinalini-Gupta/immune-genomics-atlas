# Statistical genetics research report

**Immune Genomics Atlas**

**Researcher:** Mrinalini Gupta

GWAS probability reconstruction, genomic inflation and MHC sensitivity.

[Research reports index](README.md) |
[Main repository](../README.md) |
[Scientific results](../results/README.md)

> This report describes exploratory computational research.
> The findings have not undergone independent biological
> replication or peer review. They are not clinical
> recommendations.

## Research question

How do numerical representation and the major
histocompatibility complex influence the interpretation
of rheumatoid arthritis genome-wide association results?

## Data source and scope

The source-wide analysis uses GWAS summary statistics
associated with accession GCST90132223.

The numerical audit includes 13,297,690 eligible
autosomal variant records. This source-wide scope differs
from earlier historical filtered analyses.

## Numerical methods

Very small association probabilities can underflow
ordinary floating-point representations.

Stable logarithmic transformations and Wald probability
reconstruction are used to compare source-reported
association evidence with reconstructed evidence.

For a standard two-sided Wald test:

- The test statistic is beta divided by its standard error.
- The absolute statistic is compared with a standard normal distribution.
- Logarithmic tail probabilities avoid direct numerical underflow.

Reconstructed Wald probabilities need not reproduce
probabilities derived from a different source-level
statistical test exactly.

## Autosomal record inventory

### Autosomal record accounting

```text
Autosomes: 22
Total records: 13297690
Chromosome 1 | records: 1018715 | share %: 7.6608
Chromosome 2 | records: 1137251 | share %: 8.5522
Chromosome 3 | records: 987118 | share %: 7.4232
Chromosome 4 | records: 966789 | share %: 7.2704
Chromosome 5 | records: 867044 | share %: 6.5203
Chromosome 6 | records: 930305 | share %: 6.996
Chromosome 7 | records: 763973 | share %: 5.7452
Chromosome 8 | records: 762387 | share %: 5.7332
Chromosome 9 | records: 579664 | share %: 4.3591
Chromosome 10 | records: 689892 | share %: 5.1881
Chromosome 11 | records: 663455 | share %: 4.9893
Chromosome 12 | records: 639269 | share %: 4.8074
Chromosome 13 | records: 502520 | share %: 3.779
Chromosome 14 | records: 429319 | share %: 3.2285
Chromosome 15 | records: 368377 | share %: 2.7702
Chromosome 16 | records: 384352 | share %: 2.8904
Chromosome 17 | records: 327653 | share %: 2.464
Chromosome 18 | records: 380039 | share %: 2.8579
Chromosome 19 | records: 265710 | share %: 1.9982
Chromosome 20 | records: 289680 | share %: 2.1784
Chromosome 21 | records: 175197 | share %: 1.3175
Chromosome 22 | records: 168981 | share %: 1.2708
```

![I01 Manhattan reported full](../results/statistical_genetics/figures/I01_Manhattan_reported_full.png)

**Figure.** Genome-wide source-reported association evidence
across the eligible autosomal record universe.
Significant records must not be counted as independent loci.

[Open original PNG](../results/statistical_genetics/figures/I01_Manhattan_reported_full.png)

## MHC exclusion sensitivity

The MHC interval contains a substantial proportion of
genome-wide significant association records.

Alternative exclusion boundaries are evaluated to
demonstrate sensitivity to regional definition.

### MHC-excluded sensitivity

```text
All autosomal records | excluded records: 0 | excluded share %: 0.0 | excluded significant records: 0 | significant share removed %: 0.0 | lambda: 1.13654673790649
MHC 25-35 Mb excluded | excluded records: 102939 | excluded share %: 0.77411 | excluded significant records: 31275 | significant share removed %: 88.78385 | lambda: 1.12428324624537
MHC 25-34 Mb excluded | excluded records: 96724 | excluded share %: 0.72737 | excluded significant records: 31275 | significant share removed %: 88.78385 | lambda: 1.12479221677648
```

![I02 Manhattan reported MHC excluded](../results/statistical_genetics/figures/I02_Manhattan_reported_MHC_excluded.png)

**Figure.** Source-reported genome-wide association evidence
after exclusion of the specified MHC region.

[Open original PNG](../results/statistical_genetics/figures/I02_Manhattan_reported_MHC_excluded.png)

## Numerical probability agreement

### Reported versus reconstructed probabilities

```text
eligible_autosomal_records | reported_logp_available | reconstructed_Wald_available | jointly_comparable | maximum_reported_neglog10p | maximum_reconstructed_neglog10p | median_absolute_logp_difference | maximum_absolute_logp_difference | difference_above_0_1 | difference_above_1
----------------------------------------------------------------------
13297690 | 13297690 | 13297690 | 13297690 | 976.484126156288 | 977.46424665878 | 0.000310941392753228 | 5.46854950356544 | 10099 | 1394
difference_above_0_1 | fraction: 0.00075945521
difference_above_1 | fraction: 0.00010483024
```

![I07 GWAS probability agreement](../results/statistical_genetics/figures/I07_GWAS_probability_agreement.png)

**Figure.** Agreement between reported and reconstructed
logarithmic association probabilities. Discrepancies
are not automatically evidence of erroneous source data.

[Open original PNG](../results/statistical_genetics/figures/I07_GWAS_probability_agreement.png)

![I08 GWAS genomic inflation](../results/statistical_genetics/figures/I08_GWAS_genomic_inflation.png)

**Figure.** Genomic inflation summaries across the evaluated
record sets and probability reconstruction methods.

[Open original PNG](../results/statistical_genetics/figures/I08_GWAS_genomic_inflation.png)

## Interpretation

The strong MHC signal is a major component of the
analysed association landscape.

Genomic inflation cannot be attributed uniquely to
population stratification: polygenicity, linkage
structure and cohort characteristics may contribute.

MHC exclusion is a sensitivity analysis, not a
substitute for fine-mapping, conditional association
analysis or ancestry-specific linkage modelling.

## Conclusions

The statistical genetics investigation demonstrates
the importance of stable numerical probabilities,
explicit coordinate definitions and record-level
accounting in genome-wide analysis.

Genetic proximity and association evidence provide
context for candidate prioritisation but do not establish
causal genes or clinically actionable targets.

## Underlying scientific evidence

### Statistical genetics

- [Scientific module documentation](../results/statistical_genetics/README.md)
- [Executed research notebook](../notebooks/06_statistical_genetics.ipynb)

**Numerical evidence tables**

- [GWAS_MHC_sensitivity_summary.tsv](../results/statistical_genetics/tables/GWAS_MHC_sensitivity_summary.tsv)
- [GWAS_Manhattan_chromosome_coverage.tsv](../results/statistical_genetics/tables/GWAS_Manhattan_chromosome_coverage.tsv)
- [GWAS_Manhattan_plot_audit.tsv](../results/statistical_genetics/tables/GWAS_Manhattan_plot_audit.tsv)
- [GWAS_chromosome_coverage.tsv](../results/statistical_genetics/tables/GWAS_chromosome_coverage.tsv)
- [GWAS_chromosome_offsets.tsv](../results/statistical_genetics/tables/GWAS_chromosome_offsets.tsv)
- [GWAS_coordinate_validation.tsv](../results/statistical_genetics/tables/GWAS_coordinate_validation.tsv)
- [GWAS_probability_reconstruction_summary.tsv](../results/statistical_genetics/tables/GWAS_probability_reconstruction_summary.tsv)
- [GWAS_probability_representation.tsv](../results/statistical_genetics/tables/GWAS_probability_representation.tsv)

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
