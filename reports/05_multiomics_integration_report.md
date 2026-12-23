# Multi-omics integration report

**Immune Genomics Atlas**

**Researcher:** Mrinalini Gupta

Functional enrichment, cross-study concordance and candidate prioritisation.

[Research reports index](README.md) |
[Main repository](../README.md) |
[Scientific results](../results/README.md)

> This report describes exploratory computational research.
> The findings have not undergone independent biological
> replication or peer review. They are not clinical
> recommendations.

## Research question

Can transcriptomic, functional and genetic evidence
be integrated to produce interpretable and robust
exploratory candidate priorities?

## Functional enrichment

GSEA, ORA and CAMERA provide complementary views of
pathway-level evidence. Their statistical assumptions
and tested hypotheses differ.

Native and pooled multiple-testing scopes are preserved.

Redundancy reduction is used to organise overlapping
gene sets without claiming that representative terms
correspond to independent biological mechanisms.

### Pathway redundancy reconstruction

```text
Endothelial GO_BP | native: 39 | representatives: 19 | redundancy %: 51.282
Endothelial Reactome | native: 158 | representatives: 67 | redundancy %: 57.595
Fibroblast GO_BP | native: 365 | representatives: 196 | redundancy %: 46.301
Fibroblast Reactome | native: 340 | representatives: 160 | redundancy %: 52.941
Myeloid GO_BP | native: 235 | representatives: 146 | redundancy %: 37.872
Myeloid Reactome | native: 137 | representatives: 69 | redundancy %: 49.635

Total native discoveries: 1274
Total representatives: 657
Total redundant terms: 617
```

### Method-specific pathway discovery fractions

```text
Endothelial GO_BP Native GSEA | evaluable: 4049 | discovery fraction: 0.00963
Endothelial GO_BP Pooled GSEA | evaluable: 4049 | discovery fraction: 0.02766
Endothelial GO_BP CAMERA | evaluable: 4049 | discovery fraction: 0.0
Endothelial GO_BP limma GSEA | evaluable: 4049 | discovery fraction: 0.00766
Endothelial GO_BP Directional ORA | evaluable: 4049 | discovery fraction: 0.0
Fibroblast GO_BP Native GSEA | evaluable: 4874 | discovery fraction: 0.07489
Fibroblast GO_BP Pooled GSEA | evaluable: 4874 | discovery fraction: 0.07489
Fibroblast GO_BP CAMERA | evaluable: 4874 | discovery fraction: 0.01518
Fibroblast GO_BP limma GSEA | evaluable: 4874 | discovery fraction: 0.05437
Fibroblast GO_BP Directional ORA | evaluable: 4874 | discovery fraction: 0.0
Myeloid GO_BP Native GSEA | evaluable: 4367 | discovery fraction: 0.05381
Myeloid GO_BP Pooled GSEA | evaluable: 4367 | discovery fraction: 0.06229
Myeloid GO_BP CAMERA | evaluable: 4367 | discovery fraction: 0.00412
Myeloid GO_BP limma GSEA | evaluable: 4367 | discovery fraction: 0.04145
Myeloid GO_BP Directional ORA | evaluable: 4367 | discovery fraction: 0.00321
Endothelial Reactome Native GSEA | evaluable: 1309 | discovery fraction: 0.1207
Endothelial Reactome Pooled GSEA | evaluable: 1309 | discovery fraction: 0.11154
Endothelial Reactome CAMERA | evaluable: 1309 | discovery fraction: 0.07181
Endothelial Reactome limma GSEA | evaluable: 1309 | discovery fraction: 0.10848
Endothelial Reactome Directional ORA | evaluable: 1309 | discovery fraction: 0.0
Fibroblast Reactome Native GSEA | evaluable: 1482 | discovery fraction: 0.22942
Fibroblast Reactome Pooled GSEA | evaluable: 1482 | discovery fraction: 0.18691
Fibroblast Reactome CAMERA | evaluable: 1482 | discovery fraction: 0.1552
Fibroblast Reactome limma GSEA | evaluable: 1482 | discovery fraction: 0.21862
Fibroblast Reactome Directional ORA | evaluable: 1482 | discovery fraction: 0.0
Myeloid Reactome Native GSEA | evaluable: 1381 | discovery fraction: 0.0992
Myeloid Reactome Pooled GSEA | evaluable: 1381 | discovery fraction: 0.09051
Myeloid Reactome CAMERA | evaluable: 1381 | discovery fraction: 0.06083
Myeloid Reactome limma GSEA | evaluable: 1381 | discovery fraction: 0.07893
Myeloid Reactome Directional ORA | evaluable: 1381 | discovery fraction: 0.0
```

![E01 Pathway redundancy reduction](../results/functional_enrichment/figures/E01_Pathway_redundancy_reduction.png)

**Figure.** Native pathway discovery records compared with
selected nonredundant representative records.

[Open original PNG](../results/functional_enrichment/figures/E01_Pathway_redundancy_reduction.png)

![E02 Myeloid representative pathways](../results/functional_enrichment/figures/E02_Myeloid_representative_pathways.png)

**Figure.** Representative pathway evidence for the myeloid
population. The displayed terms are selected
summaries rather than an independent testing family.

[Open original PNG](../results/functional_enrichment/figures/E02_Myeloid_representative_pathways.png)

## Cross-transcriptomic concordance

Gene-level and pathway-level concordance are examined
across the available bulk and single-cell comparisons.

The underlying disease contrasts differ, so the
correlation summaries are descriptive measures of
agreement rather than independent replication tests.

### Gene and pathway concordance

```text
Endothelial GO_BP | gene rho: 0.017267 | pathway rho: 0.051231 | descriptive difference: 0.033965
Fibroblast GO_BP | gene rho: 0.015654 | pathway rho: 0.037466 | descriptive difference: 0.021813
Myeloid GO_BP | gene rho: 0.062459 | pathway rho: 0.166033 | descriptive difference: 0.103575
Endothelial Reactome | gene rho: 0.017267 | pathway rho: 0.178762 | descriptive difference: 0.161495
Fibroblast Reactome | gene rho: 0.015654 | pathway rho: 0.313038 | descriptive difference: 0.297385
Myeloid Reactome | gene rho: 0.062459 | pathway rho: 0.248202 | descriptive difference: 0.185743
```

![C02 Cross study pathway concordance](../results/cross_transcriptomic_integration/figures/C02_Cross_study_pathway_concordance.png)

**Figure.** Pathway-level Spearman concordance across annotated
populations and reference pathway databases.

[Open original PNG](../results/cross_transcriptomic_integration/figures/C02_Cross_study_pathway_concordance.png)

## Regulatory and genomic context

Regulatory direction consistency, genetic association
proximity and regulatory-element context are combined
as supporting evidence layers.

These layers are not necessarily statistically
independent, and the absence of a resource-derived
annotation does not establish absence of biological relevance.

### Multi-omics context coverage

```text

Population: Endothelial
Candidate records: 78
coordinates_available | count: 78 | coverage %: 100.0
regulatory_direction_support | count: 20 | coverage %: 25.641
RA_genetic_context | count: 4 | coverage %: 5.1282
PsA_genetic_context | count: 1 | coverage %: 1.2821
cCRE_variant_context | count: 3 | coverage %: 3.8462
promoter_context | count: 0 | coverage %: 0.0
all_context_layers_present | count: 0 | coverage %: 0.0

Population: Fibroblast
Candidate records: 315
coordinates_available | count: 315 | coverage %: 100.0
regulatory_direction_support | count: 22 | coverage %: 6.9841
RA_genetic_context | count: 5 | coverage %: 1.5873
PsA_genetic_context | count: 3 | coverage %: 0.9524
cCRE_variant_context | count: 3 | coverage %: 0.9524
promoter_context | count: 0 | coverage %: 0.0
all_context_layers_present | count: 0 | coverage %: 0.0

Population: Myeloid
Candidate records: 147
coordinates_available | count: 147 | coverage %: 100.0
regulatory_direction_support | count: 48 | coverage %: 32.6531
RA_genetic_context | count: 3 | coverage %: 2.0408
PsA_genetic_context | count: 1 | coverage %: 0.6803
cCRE_variant_context | count: 0 | coverage %: 0.0
promoter_context | count: 0 | coverage %: 0.0
all_context_layers_present | count: 0 | coverage %: 0.0
```

### Direction robustness versus FDR evidence

```text
Endothelial | tested: 335 | direction robust: 122 | FDR-supported robust: 0
Fibroblast | tested: 418 | direction robust: 190 | FDR-supported robust: 0
Myeloid | tested: 369 | direction robust: 183 | FDR-supported robust: 0
```

![R02 Multiomics evidence coverage](../results/regulatory_genomics/figures/R02_Multiomics_evidence_coverage.png)

**Figure.** Coverage of individual regulatory and genetic
context layers across candidate records.

[Open original PNG](../results/regulatory_genomics/figures/R02_Multiomics_evidence_coverage.png)

## Candidate scoring and robustness

The integrated candidate framework contains 540
lineage-associated records and 458 unique genes.

Candidate priority depends on the evidence components,
nominal weights, available context and ranking policy.

Realised score composition is evaluated separately from
the specified nominal component weights.

### Nominal versus realised score composition

```text
pathway_support_score | nominal %: 20.0 | realised %: 37.669
gene_expression_support_score | nominal %: 20.0 | realised %: 0.0
expression_direction_stability_score | nominal %: 15.0 | realised %: 50.8636
regulatory_support_score | nominal %: 15.0 | realised %: 9.3998
genetic_context_score | nominal %: 15.0 | realised %: 0.5222
external_disease_score | nominal %: 15.0 | realised %: 1.5454
```

![T01 Nominal realised score contributions](../results/candidate_prioritisation/figures/T01_Nominal_realised_score_contributions.png)

**Figure.** Nominal weights versus realised composite score
contributions. These contributions describe the
scoring system and are not biological feature importance.

[Open original PNG](../results/candidate_prioritisation/figures/T01_Nominal_realised_score_contributions.png)

## Evidence ablation

Individual evidence components are removed and
remaining weights are renormalised under the
evaluated perturbation policies.

Candidate rank concordance and top-set overlap
quantify the sensitivity of the resulting priorities.

### Independent ablation overlap reconstruction

```text
Balanced | shared: 25 | Jaccard: 1.0 | rank rho: 1
No_pathway | shared: 11 | Jaccard: 0.282051 | rank rho: 0.817569234357817
No_expression | shared: 25 | Jaccard: 1.0 | rank rho: 1
No_stability | shared: 23 | Jaccard: 0.851852 | rank rho: 0.91255078272086
No_regulatory | shared: 7 | Jaccard: 0.162791 | rank rho: 0.820995100749748
No_local_genetics | shared: 23 | Jaccard: 0.851852 | rank rho: 0.996458097745787
No_external_disease | shared: 24 | Jaccard: 0.774194 | rank rho: 0.940663062660112
No_local_genetics_or_external | shared: 22 | Jaccard: 0.709677 | rank rho: 0.923077672704874
Transcriptomic_only | shared: 7 | Jaccard: 0.162791 | rank rho: 0.556138991640653
```

### Candidates retained across ablations

```text
gene_symbol | gene_id | scenarios_evaluated | top25_scenarios | best_rank | worst_rank | median_rank
----------------------------------------------------------------------
UBB | ENSG00000170315 | 9 | 9 | 1 | 22 | 2
UBC | ENSG00000150991 | 9 | 9 | 3 | 25 | 5

Consistently retained candidates:
UBB ENSG00000170315
UBC ENSG00000150991
```

![I11 Active ablation top25 Jaccard](../results/candidate_prioritisation/figures/I11_Active_ablation_top25_Jaccard.png)

**Figure.** Overlap between baseline and perturbed top-ranked
candidate sets. Ties can affect the effective set size.

[Open original PNG](../results/candidate_prioritisation/figures/I11_Active_ablation_top25_Jaccard.png)

## Conclusions

Multi-omics integration provides a transparent approach
to exploratory evidence synthesis and candidate ranking.

The contribution of particular evidence components
is uneven, and some components contribute little or
no realised score information.

Robust ranking across the evaluated scenarios improves
understanding of the ranking procedure but does not
validate a candidate as causal, disease-specific or
therapeutically effective.

## Underlying scientific evidence

### Functional enrichment

- [Scientific module documentation](../results/functional_enrichment/README.md)
- [Executed research notebook](../notebooks/05_functional_enrichment.ipynb)

**Numerical evidence tables**

- [pathway_figure_display_audit.tsv](../results/functional_enrichment/tables/pathway_figure_display_audit.tsv)
- [pathway_integration_summary.tsv](../results/functional_enrichment/tables/pathway_integration_summary.tsv)
- [pathway_method_evidence_summary.tsv](../results/functional_enrichment/tables/pathway_method_evidence_summary.tsv)
- [pathway_redundancy_summary.tsv](../results/functional_enrichment/tables/pathway_redundancy_summary.tsv)
- [selected_representative_pathways.tsv](../results/functional_enrichment/tables/selected_representative_pathways.tsv)

### Cross-transcriptomic integration

- [Scientific module documentation](../results/cross_transcriptomic_integration/README.md)
- [Executed research notebook](../notebooks/07_cross_transcriptomic_integration.ipynb)

**Numerical evidence tables**

- [cross_study_candidate_summary.tsv](../results/cross_transcriptomic_integration/tables/cross_study_candidate_summary.tsv)
- [cross_study_gene_concordance.tsv](../results/cross_transcriptomic_integration/tables/cross_study_gene_concordance.tsv)
- [cross_study_pathway_concordance.tsv](../results/cross_transcriptomic_integration/tables/cross_study_pathway_concordance.tsv)

### Regulatory genomics

- [Scientific module documentation](../results/regulatory_genomics/README.md)
- [Executed research notebook](../notebooks/08_regulatory_genomics.ipynb)

**Numerical evidence tables**

- [cross_study_regulatory_summary.tsv](../results/regulatory_genomics/tables/cross_study_regulatory_summary.tsv)
- [multiomics_evidence_coverage.tsv](../results/regulatory_genomics/tables/multiomics_evidence_coverage.tsv)
- [primary_multiomics_summary.tsv](../results/regulatory_genomics/tables/primary_multiomics_summary.tsv)
- [primary_regulatory_summary.tsv](../results/regulatory_genomics/tables/primary_regulatory_summary.tsv)
- [verified_regulatory_robustness.tsv](../results/regulatory_genomics/tables/verified_regulatory_robustness.tsv)

### Candidate prioritisation

- [Scientific module documentation](../results/candidate_prioritisation/README.md)
- [Executed research notebook](../notebooks/09_candidate_prioritisation.ipynb)

**Numerical evidence tables**

- [ablation_perturbation_activity.tsv](../results/candidate_prioritisation/tables/ablation_perturbation_activity.tsv)
- [ablation_weight_specifications.tsv](../results/candidate_prioritisation/tables/ablation_weight_specifications.tsv)
- [active_ablation_sensitivity_summary.tsv](../results/candidate_prioritisation/tables/active_ablation_sensitivity_summary.tsv)
- [all_ablation_robust_top25_candidates.tsv](../results/candidate_prioritisation/tables/all_ablation_robust_top25_candidates.tsv)
- [candidate_evidence_component_summary.tsv](../results/candidate_prioritisation/tables/candidate_evidence_component_summary.tsv)
- [evidence_tier_summary.tsv](../results/candidate_prioritisation/tables/evidence_tier_summary.tsv)
- [historical_MHC_perturbation_activity.tsv](../results/candidate_prioritisation/tables/historical_MHC_perturbation_activity.tsv)
- [historical_gene_ranking_audit.tsv](../results/candidate_prioritisation/tables/historical_gene_ranking_audit.tsv)
- [historical_score_reconstruction.tsv](../results/candidate_prioritisation/tables/historical_score_reconstruction.tsv)
- [ranking_policy_verification.tsv](../results/candidate_prioritisation/tables/ranking_policy_verification.tsv)
- [ranking_sensitivity_summary.tsv](../results/candidate_prioritisation/tables/ranking_sensitivity_summary.tsv)
- [realised_score_contribution.tsv](../results/candidate_prioritisation/tables/realised_score_contribution.tsv)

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
