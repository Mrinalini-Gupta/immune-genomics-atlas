# Real synovial single-cell atlas

[Back to research results](../README.md)

## Research question

Can exploratory synovial cell profiles be organised into
interpretable broad lineages while retaining annotation
uncertainty?

## Statistical methods

The atlas combines reference-cluster information, marker
evidence and exploratory dimensionality reduction.
Annotation uncertainty is retained rather than forcing
every profile into a definitive cell identity.

## Results

The completed atlas provides provisional broad cell identities,
individual annotation-evidence classifications and balanced
embedding comparisons.

The broader research checkpoint contains 190,846 exploratory
candidate cell profiles. These profiles are not equivalent to
190,846 independent biological samples.



### Annotation uncertainty

The S3 population contains 190,846 profile records and
the S4 population contains 127,173 profile records.

Under the strict annotation definition, 38.98% of S3
profiles and 42.30% of S4 profiles remain unresolved.

These values describe annotation coverage, not validated
cell-type classification accuracy.

### Balanced embedding

The embedding inventory includes 14 sample-associated
captures: five healthy controls, five PsA and four RA.

A total of 14,000 training profiles were selected from
190,846 available profiles.

Healthy-control captures originate from a separate study.
Study-specific effects and disease status may therefore
be confounded in cross-cohort comparisons.

The primary disease comparison uses RA and PsA captures
from GSE200815. Clinical donor independence has not been
independently certified.


## Scientific interpretation

The embedding provides a descriptive view of cellular
heterogeneity. Ambiguous and discordant marker evidence
highlights uncertainty in assigning biological identity.

## Figures

### UMAP annotation uncertainty

![UMAP annotation uncertainty](figures/UMAP_annotation_uncertainty.png)

**Figure interpretation.** Historical exploratory atlas visualisation. Annotation and embedding results are descriptive and retain uncertainty.

### UMAP balanced lineage comparison

![UMAP balanced lineage comparison](figures/UMAP_balanced_lineage_comparison.png)

**Figure interpretation.** Historical exploratory atlas visualisation. Annotation and embedding results are descriptive and retain uncertainty.

### UMAP provisional cell types

![UMAP provisional cell types](figures/UMAP_provisional_cell_types.png)

**Figure interpretation.** Historical exploratory atlas visualisation. Annotation and embedding results are descriptive and retain uncertainty.

### cluster annotation evidence

![cluster annotation evidence](figures/cluster_annotation_evidence.png)

**Figure interpretation.** Historical exploratory atlas visualisation. Annotation and embedding results are descriptive and retain uncertainty.



### Aggregate annotation evidence

![Annotation profile counts](figures/S01_Atlas_annotation_profile_counts.png)

**Figure interpretation.** Broad-cluster assignments and strict
marker-supported profiles describe alternative levels of annotation
evidence. These counts are descriptive and do not measure independent
biological replication. Population-specific panels may overlap.

[Vector PDF](figures/S01_Atlas_annotation_profile_counts.pdf)

![Annotation fractions](figures/S02_Atlas_annotation_fractions.png)

**Figure interpretation.** Original source fractions are retained
without assuming identical denominators across annotation methods.

[Vector PDF](figures/S02_Atlas_annotation_fractions.pdf)

## Numerical evidence

- [atlas_population_annotation_inventory.tsv](tables/atlas_population_annotation_inventory.tsv)
- [balanced_embedding_group_summary.tsv](tables/balanced_embedding_group_summary.tsv)
- [cohort_annotation_summary.tsv](tables/cohort_annotation_summary.tsv)


The balanced-embedding inventory is aggregated by disease group.
Individual sample accessions and per-sample training records are
not reproduced in these release tables.

Annotation population totals must not be summed to estimate
the number of unique cells across overlapping analytical subsets.

## Reproducibility

The associated source code and frozen analytical checkpoints provide the evidence provenance. Checkpoint-dependent scripts are not represented as independently portable workflows.


## Limitations

UMAP proximity is not a statistical test of cell-type
identity or disease association. The collected atlas figures
require appropriate source-data redistribution review.

## Release status

Local scientific review candidate. Public redistribution and source-portability review remain required.

## Data sources

[Dataset accessions and source attribution](../DATA_SOURCES.md)

[Reproducibility requirements](../REPRODUCIBILITY.md)

## Additional analysis source

- [final_atlas_evidence.R](analysis/final_atlas_evidence.R)
