# Single-cell research report

**Immune Genomics Atlas**

**Researcher:** Mrinalini Gupta

Cellular composition, annotation uncertainty and sample-level inference.

[Research reports index](README.md) |
[Main repository](../README.md) |
[Scientific results](../results/README.md)

> This report describes exploratory computational research.
> The findings have not undergone independent biological
> replication or peer review. They are not clinical
> recommendations.

## Research question

How do synovial cellular populations and population-specific
expression patterns differ across inflammatory arthritis
groups, and what level of evidence supports these differences?

## Data and analytical scope

The single-cell investigation uses GSE200815 and GSE246416.

The exploratory atlas retains 190,846 profiles across
14 sample-associated captures. A balanced embedding
training representation contains 14,000 selected profiles.

The original profiles must not be treated as independent
biological replicates. Statistical inference is performed
at the available sample-associated level.

## Profile composition

### Retained profile and training composition

```text
HC | profiles: 32492 | cohort share: 17.025 | training fraction: 0.15388
PsA | profiles: 125617 | cohort share: 65.821 | training fraction: 0.0398
RA | profiles: 32737 | cohort share: 17.154 | training fraction: 0.12219
Total retained profiles: 190846
Total training profiles: 14000
```

![UMAP provisional cell types](../results/single_cell_atlas/figures/UMAP_provisional_cell_types.png)

**Figure.** Exploratory low-dimensional representation of
provisional cell annotations. Separation within
the embedding is not a statistical test of disease
association or proof of distinct biological lineages.

[Open original PNG](../results/single_cell_atlas/figures/UMAP_provisional_cell_types.png)

## Annotation uncertainty

Broad cluster-level assignments and strict marker-supported
assignments answer different questions. Strict evidence
criteria can leave a substantial number of profiles unresolved.

### Annotation uncertainty

```text

Population scope: S3
Broad and strict totals: 190846 190846
Endothelial | broad %: 16.96 | strict %: 10.29 | change pp: -6.67
Fibroblast | broad %: 59.522 | strict %: 41.938 | change pp: -17.584
Myeloid | broad %: 11.413 | strict %: 6.274 | change pp: -5.139
T_NK_lymphocyte | broad %: 5.551 | strict %: 1.484 | change pp: -4.067
Plasma_cell | broad %: 3.669 | strict %: 0.657 | change pp: -3.013
Mural | broad %: 2.846 | strict %: 0.374 | change pp: -2.472
Unresolved | broad %: 0.039 | strict %: 38.983 | change pp: 38.944

Population scope: S4
Broad and strict totals: 127173 127173
Endothelial | broad %: 25.062 | strict %: 15.28 | change pp: -9.782
Fibroblast | broad %: 41.954 | strict %: 29.788 | change pp: -12.166
Myeloid | broad %: 15.895 | strict %: 8.892 | change pp: -7.003
T_NK_lymphocyte | broad %: 8.286 | strict %: 2.224 | change pp: -6.063
Plasma_cell | broad %: 4.581 | strict %: 0.958 | change pp: -3.623
Mural | broad %: 4.164 | strict %: 0.558 | change pp: -3.605
Unresolved | broad %: 0.058 | strict %: 42.301 | change pp: 42.242
```

![S02 Atlas annotation fractions](../results/single_cell_atlas/figures/S02_Atlas_annotation_fractions.png)

**Figure.** Changes in annotation fractions under broad and
strict assignment policies.

[Open original PNG](../results/single_cell_atlas/figures/S02_Atlas_annotation_fractions.png)

## Differential abundance

The primary RA versus PsA abundance analysis compares
sample-associated population fractions.

With four RA and five PsA samples, there are 126
possible allocations of group labels under the
specified permutation design.

Exact permutation inference and BH adjustment account
for the finite allocation space and multiplicity.

### Exact permutation probability reconstruction

```text
Fibroblast | allocations: 126 | extreme: 12 | exact p: 0.0952381
Endothelial | allocations: 126 | extreme: 15 | exact p: 0.11904762
T_NK_lymphocyte | allocations: 126 | extreme: 30 | exact p: 0.23809524
Mural | allocations: 126 | extreme: 47 | exact p: 0.37301587
Plasma_cell | allocations: 126 | extreme: 57 | exact p: 0.45238095
Myeloid | allocations: 126 | extreme: 109 | exact p: 0.86507937
```

### Independent BH adjustment and effect summary

```text
Fibroblast | effect pp: -16.5081 | BH FDR: 0.357143 | omission range: -20.308820591583444 -8.455116895612669
Endothelial | effect pp: 9.7226 | BH FDR: 0.357143 | omission range: 5.409316582127266 13.68195873555334
T_NK_lymphocyte | effect pp: 4.1586 | BH FDR: 0.47619 | omission range: 2.9496167938066553 6.853181198983066
Mural | effect pp: 0.2376 | BH FDR: 0.542857 | omission range: 0.02822162859677873 0.38119811009192534
Plasma_cell | effect pp: -1.0697 | BH FDR: 0.542857 | omission range: -1.4041599695805778 -0.1989640818339825
Myeloid | effect pp: 1.0172 | BH FDR: 0.865079 | omission range: -3.373588673960151 4.269015399719583

FDR discoveries: 0
```

![A01 Differential abundance effects](../results/differential_abundance/figures/A01_Differential_abundance_effects.png)

**Figure.** RA minus PsA population abundance differences.
Descriptive direction and magnitude must be
distinguished from statistically established effects.

[Open original PNG](../results/differential_abundance/figures/A01_Differential_abundance_effects.png)

No primary differential abundance finding survives
BH adjustment at the 5% threshold.

The absence of significant discoveries does not establish
biological equivalence between disease groups.

## Population-specific expression

Pseudobulk expression aggregates profiles within
sample-associated populations before model fitting.

This avoids treating individual profiles as independent
replicates, while leaving limitations related to the
number and identity of biological samples.

Modern and legacy edgeR quasi-likelihood implementations
are compared to identify implementation-sensitive results.

### Controlled QL implementation comparison

```text
Endothelial | tested: 8414 | modern: 0 | legacy: 0 | discovery Jaccard: undefined
Fibroblast | tested: 13421 | modern: 0 | legacy: 0 | discovery Jaccard: undefined
Myeloid | tested: 9621 | modern: 37 | legacy: 1 | discovery Jaccard: 0.027027
```

![G03 QL discovery sensitivity](../results/pseudobulk_expression/figures/G03_QL_discovery_sensitivity.png)

**Figure.** Variation in discovery counts across the compared
quasi-likelihood statistical implementations.

[Open original PNG](../results/pseudobulk_expression/figures/G03_QL_discovery_sensitivity.png)

## Exploratory TMEM196 evidence

TMEM196 exhibits a negative reported expression effect
in the investigated contrast across several valid models.

Statistical significance, however, is sensitive to
implementation and multiple-testing scope.

### TMEM196 effect direction and statistical evidence

```text
model | threshold | log2FC | pvalue | local_FDR | pooled_FDR
----------------------------------------------------------------------
Historical edgeR | 0 | -5.32861182384396 | 1.41276756127826e-06 | 0.0135922367070581 | NA
Modern edgeR | 0 | -5.32873712754721 | 1.35038309714988e-06 | 0.012992035777679 | 0.0424776507039465
Legacy edgeR | 0 | -5.32890277802123 | 3.97166484940178e-06 | 0.0382113875160946 | 0.124932689502782
limma-voom | 0 | -5.00753942848507 | 0.00102839326463432 | 0.078195322611447 | 0.215263616634676
limma TREAT | 0.5 | -5.00753942848507 | 0.00134021501581025 | 0.146094559666662 | 0.432167030001911
limma TREAT | 1 | -5.00753942848507 | 0.00249062879872157 | 0.433391872590821 | 0.999999925630272
DESeq2 Wald | 0 | -5.64253626895902 | 1.09716647584895e-06 | 0.00150797695202039 | 0.00191735937023914
DESeq2 threshold | 0.5 | -5.64253626895902 | 4.52260427345192e-06 | 0.00936406618959207 | 0.0113251801478942
DESeq2 threshold | 1 | -5.64253626895902 | 3.04058059814646e-05 | 0.10714506140757 | 0.159407505492158

Negative reported effects: 9
Effect range: -5.64253626895902 -5.00753942848507
```

### Biological sample support

```text
annotation | RA_samples | PsA_samples | original_genes | retained_genes
----------------------------------------------------------------------
Endothelial | 4 | 5 | 33538 | 8414
Fibroblast | 4 | 5 | 33538 | 13421
Myeloid | 3 | 5 | 33538 | 9621
```

![T02 TMEM196 exact model evidence](../results/pseudobulk_expression/figures/T02_TMEM196_exact_model_evidence.png)

**Figure.** Model-specific TMEM196 expression evidence,
preserving distinctions between local and pooled
multiple-testing families.

[Open original PNG](../results/pseudobulk_expression/figures/T02_TMEM196_exact_model_evidence.png)

## Interpretation and conclusions

The single-cell atlas provides a structured exploratory
description of synovial cellular heterogeneity.

Annotation uncertainty, limited sample support and
model sensitivity remain substantial. Healthy controls
originate from another study, preventing a straightforward
interpretation of cross-study differences as disease effects.

The reported population-level findings are appropriate
for hypothesis generation and independent investigation,
rather than clinical biomarker classification.

## Underlying scientific evidence

### Single-cell atlas

- [Scientific module documentation](../results/single_cell_atlas/README.md)
- [Executed research notebook](../notebooks/02_single_cell_atlas.ipynb)

**Numerical evidence tables**

- [atlas_population_annotation_inventory.tsv](../results/single_cell_atlas/tables/atlas_population_annotation_inventory.tsv)
- [balanced_embedding_group_summary.tsv](../results/single_cell_atlas/tables/balanced_embedding_group_summary.tsv)
- [cohort_annotation_summary.tsv](../results/single_cell_atlas/tables/cohort_annotation_summary.tsv)

### Differential abundance

- [Scientific module documentation](../results/differential_abundance/README.md)
- [Executed research notebook](../notebooks/03_differential_abundance.ipynb)

**Numerical evidence tables**

- [permutation_probability_verification.tsv](../results/differential_abundance/tables/permutation_probability_verification.tsv)
- [primary_B2_abundance_results.tsv](../results/differential_abundance/tables/primary_B2_abundance_results.tsv)

### Pseudobulk expression

- [Scientific module documentation](../results/pseudobulk_expression/README.md)
- [Executed research notebook](../notebooks/04_pseudobulk_expression.ipynb)

**Numerical evidence tables**

- [QL_statistic_diagnostics.tsv](../results/pseudobulk_expression/tables/QL_statistic_diagnostics.tsv)
- [TMEM196_controlled_QL_evidence.tsv](../results/pseudobulk_expression/tables/TMEM196_controlled_QL_evidence.tsv)
- [TMEM196_controlled_pooled_evidence.tsv](../results/pseudobulk_expression/tables/TMEM196_controlled_pooled_evidence.tsv)
- [TMEM196_exact_model_evidence.tsv](../results/pseudobulk_expression/tables/TMEM196_exact_model_evidence.tsv)
- [TMEM196_omission_summary.tsv](../results/pseudobulk_expression/tables/TMEM196_omission_summary.tsv)
- [TMEM196_valid_method_evidence.tsv](../results/pseudobulk_expression/tables/TMEM196_valid_method_evidence.tsv)
- [aggregate_omission_fit_inventory.tsv](../results/pseudobulk_expression/tables/aggregate_omission_fit_inventory.tsv)
- [biological_sample_inventory.tsv](../results/pseudobulk_expression/tables/biological_sample_inventory.tsv)
- [controlled_QL_pooled_discoveries.tsv](../results/pseudobulk_expression/tables/controlled_QL_pooled_discoveries.tsv)
- [controlled_QL_summary.tsv](../results/pseudobulk_expression/tables/controlled_QL_summary.tsv)
- [cross_method_agreement.tsv](../results/pseudobulk_expression/tables/cross_method_agreement.tsv)
- [formal_inference_summary.tsv](../results/pseudobulk_expression/tables/formal_inference_summary.tsv)
- [historical_model_comparison.tsv](../results/pseudobulk_expression/tables/historical_model_comparison.tsv)
- [primary_expression_summary.tsv](../results/pseudobulk_expression/tables/primary_expression_summary.tsv)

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
