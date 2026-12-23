# Statistical genetics and GWAS

[Back to research results](../README.md)

## Research question

Can the original RA GWAS association probabilities be
represented numerically without underflow, and how
concentrated is association evidence within the MHC?

## Statistical methods

Original positive probability strings were transformed
on the logarithmic scale before floating-point conversion.
Two-sided Wald probabilities were reconstructed from
beta and standard error using stable log-tail calculations.

MHC sensitivity excluded variants on GRCh37 chromosome 6
between 25 and 35 Mb inclusive. A 25–34 Mb sensitivity
boundary was also examined.

## Results

The source-wide analysis contains 13,297,690 autosomal
association records. All have valid positive reported
probabilities.

The maximum reported negative log10 probability is
976.484126. The complementary Wald reconstruction yields
a maximum of 977.464247.

There are 35,226 genome-wide significant reported association
records, of which 31,275 lie within the broad 25–35 Mb
MHC region.

Reported genomic inflation decreases from approximately
1.13655 to 1.12428 after MHC exclusion.

All four corrected Manhattan plots represent 22 autosomes
and retain every eligible significant record.

## Scientific interpretation

The broad MHC region accounts for a disproportionate
concentration of association evidence.

Stable probability representation preserves extreme
association statistics that cannot be directly represented
as ordinary double-precision probabilities.

## Figures

### I01 Manhattan reported full

![I01 Manhattan reported full](figures/I01_Manhattan_reported_full.png)

**Figure interpretation.** Full source-wide reported-probability Manhattan plot.

[Vector PDF](figures/I01_Manhattan_reported_full.pdf)

### I02 Manhattan reported MHC excluded

![I02 Manhattan reported MHC excluded](figures/I02_Manhattan_reported_MHC_excluded.png)

**Figure interpretation.** Reported association probabilities following broad MHC exclusion.

[Vector PDF](figures/I02_Manhattan_reported_MHC_excluded.pdf)

### I03 Manhattan Wald full

![I03 Manhattan Wald full](figures/I03_Manhattan_Wald_full.png)

**Figure interpretation.** Manhattan plot using reconstructed Wald probabilities.

[Vector PDF](figures/I03_Manhattan_Wald_full.pdf)

### I04 Manhattan Wald MHC excluded

![I04 Manhattan Wald MHC excluded](figures/I04_Manhattan_Wald_MHC_excluded.png)

**Figure interpretation.** Wald association statistics following broad MHC exclusion.

[Vector PDF](figures/I04_Manhattan_Wald_MHC_excluded.pdf)

### I05 GWAS QQ full scale

![I05 GWAS QQ full scale](figures/I05_GWAS_QQ_full_scale.png)

**Figure interpretation.** Full-scale reported and reconstructed probability quantile plots.

[Vector PDF](figures/I05_GWAS_QQ_full_scale.pdf)

### I06 GWAS QQ central range

![I06 GWAS QQ central range](figures/I06_GWAS_QQ_central_range.png)

**Figure interpretation.** Central-range QQ display without changing underlying statistics.

[Vector PDF](figures/I06_GWAS_QQ_central_range.pdf)

### I07 GWAS probability agreement

![I07 GWAS probability agreement](figures/I07_GWAS_probability_agreement.png)

**Figure interpretation.** Reported and complementary Wald log-probability agreement.

[Vector PDF](figures/I07_GWAS_probability_agreement.pdf)

### I08 GWAS genomic inflation

![I08 GWAS genomic inflation](figures/I08_GWAS_genomic_inflation.png)

**Figure interpretation.** Genomic inflation across alternative MHC exclusion boundaries.

[Vector PDF](figures/I08_GWAS_genomic_inflation.pdf)

### I09 Manhattan central range

![I09 Manhattan central range](figures/I09_Manhattan_central_range.png)

**Figure interpretation.** Central-range Manhattan display. Extreme observations remain in the full-scale figure.

[Vector PDF](figures/I09_Manhattan_central_range.pdf)

## Numerical evidence

- [GWAS_MHC_sensitivity_summary.tsv](tables/GWAS_MHC_sensitivity_summary.tsv)
- [GWAS_Manhattan_chromosome_coverage.tsv](tables/GWAS_Manhattan_chromosome_coverage.tsv)
- [GWAS_Manhattan_plot_audit.tsv](tables/GWAS_Manhattan_plot_audit.tsv)
- [GWAS_chromosome_coverage.tsv](tables/GWAS_chromosome_coverage.tsv)
- [GWAS_chromosome_offsets.tsv](tables/GWAS_chromosome_offsets.tsv)
- [GWAS_coordinate_validation.tsv](tables/GWAS_coordinate_validation.tsv)
- [GWAS_probability_reconstruction_summary.tsv](tables/GWAS_probability_reconstruction_summary.tsv)
- [GWAS_probability_representation.tsv](tables/GWAS_probability_representation.tsv)

## Reproducibility

The associated source code and frozen analytical checkpoints provide the evidence provenance. Checkpoint-dependent scripts are not represented as independently portable workflows.

- [GWAS_reconstruction.R](analysis/GWAS_reconstruction.R)
- [Manhattan_streaming.R](analysis/Manhattan_streaming.R)
- [audit_GWAS.py](analysis/audit_GWAS.py)

## Limitations

Association records are not independent genetic loci.
Reported and reconstructed probabilities are not identical.

Historical QC-filtered and source-wide GWAS populations
remain separately labelled because exact historical
eligibility reconciliation is unresolved.

## Release status

Local scientific review candidate. Public redistribution and source-portability review remain required.

## Data sources

[Dataset accessions and source attribution](../DATA_SOURCES.md)

[Reproducibility requirements](../REPRODUCIBILITY.md)

## Additional analysis source

- [GWAS_reconstruction.R](analysis/GWAS_reconstruction.R)
- [Manhattan_streaming.R](analysis/Manhattan_streaming.R)
- [audit_GWAS.py](analysis/audit_GWAS.py)
