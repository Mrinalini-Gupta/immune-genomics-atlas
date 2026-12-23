# Functional enrichment and pathway evidence

[Back to research results](../README.md)

## Research question

Which functional themes are represented in the bulk and
lineage-specific expression results, and how redundant
are the enriched pathway records?

## Statistical methods

Functional evidence was evaluated using complementary
rank-based and competitive gene-set methods, with distinct
testing families retained.

Reference pathway membership overlap was used to reduce
redundancy among native significant pathway records.

## Results

The historical synovial analysis identified 1,274 native
significant pathway records. Redundancy reduction retained
657 representatives and classified 617 records as redundant.

The bulk functional analysis also identified 389 robust GSEA
pathways, including 200 with supporting ORA evidence.

These counts describe pathway records and support criteria,
rather than independent biological mechanisms.

## Scientific interpretation

Pathway-level evidence can provide useful biological context
when single-gene evidence is limited. Representative pathways
improve readability without establishing independent pathway
discoveries.

## Figures

### E01 Pathway redundancy reduction

![E01 Pathway redundancy reduction](figures/E01_Pathway_redundancy_reduction.png)

**Figure interpretation.** Native pathway discoveries classified as representative or redundant using membership overlap.

[Vector PDF](figures/E01_Pathway_redundancy_reduction.pdf)

### Endothelial representative pathways

![Endothelial enrichment](figures/E02_Endothelial_representative_pathways.png)

Previously selected representative pathway records, displayed on a common NES scale. Positive NES indicates enrichment towards the positive end of the RA-versus-PsA ranking; negative NES indicates the opposite direction. Representatives are not independent discoveries.

[Vector PDF](figures/E02_Endothelial_representative_pathways.pdf)

### Fibroblast representative pathways

![Fibroblast enrichment](figures/E02_Fibroblast_representative_pathways.png)

Previously selected representative pathway records, displayed on a common NES scale. Positive NES indicates enrichment towards the positive end of the RA-versus-PsA ranking; negative NES indicates the opposite direction. Representatives are not independent discoveries.

[Vector PDF](figures/E02_Fibroblast_representative_pathways.pdf)

### Myeloid representative pathways

![Myeloid enrichment](figures/E02_Myeloid_representative_pathways.png)

Previously selected representative pathway records, displayed on a common NES scale. Positive NES indicates enrichment towards the positive end of the RA-versus-PsA ranking; negative NES indicates the opposite direction. Representatives are not independent discoveries.

[Vector PDF](figures/E02_Myeloid_representative_pathways.pdf)

### E03 Pathway method comparison

![E03 Pathway method comparison](figures/E03_Pathway_method_comparison.png)

**Figure interpretation.** Functional discovery counts across complementary methods.

[Vector PDF](figures/E03_Pathway_method_comparison.pdf)

## Numerical evidence

- [pathway_integration_summary.tsv](tables/pathway_integration_summary.tsv)
- [pathway_method_evidence_summary.tsv](tables/pathway_method_evidence_summary.tsv)
- [pathway_redundancy_summary.tsv](tables/pathway_redundancy_summary.tsv)
- [selected_representative_pathways.tsv](tables/selected_representative_pathways.tsv)

## Reproducibility

The associated source code and frozen analytical checkpoints provide the evidence provenance. Checkpoint-dependent scripts are not represented as independently portable workflows.


## Limitations

Gene sets overlap substantially. Results depend on reference
annotations, ranking statistics and method-specific null
hypotheses. Pathway significance is not direct evidence of
pathway activation in individual patients.

## Release status

Local scientific review candidate. Public redistribution and source-portability review remain required.

## Data sources

[Dataset accessions and source attribution](../DATA_SOURCES.md)

[Reproducibility requirements](../REPRODUCIBILITY.md)

## Additional analysis source
