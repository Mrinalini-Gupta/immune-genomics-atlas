# Integrated scientific results

**Immune Genomics Atlas**

**Researcher:** Mrinalini Gupta

An overview of the inflammatory arthritis multi-omics investigation.

[Research reports index](README.md) |
[Main repository](../README.md) |
[Scientific results](../results/README.md)

> This report describes exploratory computational research.
> The findings have not undergone independent biological
> replication or peer review. They are not clinical
> recommendations.

## Research overview

Inflammatory arthritis involves heterogeneous immune,
stromal and vascular responses across diseased tissue.
Studying these processes at only one biological scale
can obscure population-specific responses and the
relationship between expression and genetic evidence.

The Immune Genomics Atlas integrates public bulk
transcriptomic, single-cell transcriptomic, statistical
genetic, functional enrichment and regulatory evidence
to examine these relationships.

The objective is exploratory evidence synthesis rather
than clinical diagnosis or causal target validation.

## Analytical framework

The project combines:

1. Bulk transcriptomic differential expression.
2. Single-cell annotation and population composition.
3. Sample-level differential abundance.
4. Population-specific pseudobulk inference.
5. Gene-set and pathway enrichment.
6. Cross-study transcriptomic concordance.
7. GWAS probability and MHC sensitivity analysis.
8. Regulatory and genomic context integration.
9. Exploratory candidate scoring and evidence ablation.
10. Computational reproducibility and numerical validation.

![Research architecture](../results/overview/research_architecture.png)

**Figure.** Overview of the integrated research architecture,
showing the relationships between the major analytical
components.

## Scientific findings at a glance

| Research dimension | Principal finding |
|---|---|
| Primary bulk transcriptomics | 20,177 tested features across 140 RA and 25 healthy samples |
| Single-cell atlas | 190,846 retained exploratory profiles across 14 sample-associated captures |
| Balanced embedding | 14,000 selected training profiles |
| Differential abundance | No primary population comparison survives BH correction at 5% |
| Pseudobulk expression | Discovery counts are sensitive to statistical implementation |
| Functional enrichment | 1,274 native discoveries reduced to 657 representative pathway records |
| Statistical genetics | 13,297,690 eligible autosomal variant records |
| Candidate prioritisation | 540 lineage records representing 458 unique genes |
| Computational evidence | Fresh numerical reconstruction and historical replay verification |

Counts from different modules represent different
analytical units and must not be combined into a
common sample size.

## Bulk transcriptomic evidence

Extensive differential-expression evidence is observed
in the primary rheumatoid arthritis versus healthy
comparison. However, the number of discoveries depends
on the method, tested feature universe and minimum-effect
criterion.

This supports a broad transcriptional difference within
the analysed cohort, not a universal disease signature
or a directly transferable diagnostic classifier.

![H02 Bulk directional consensus](../results/bulk_transcriptomics/figures/H02_Bulk_directional_consensus.png)

**Figure.** Cross-method bulk differential-expression agreement.
Agreement should be interpreted with respect to the
jointly evaluable feature families and thresholds.

[Open original PNG](../results/bulk_transcriptomics/figures/H02_Bulk_directional_consensus.png)

## Single-cell evidence

Broad and strict annotation schemes produce different
levels of assignment certainty. The retained cell
profiles are nested within sample-associated captures,
and independent donor identity is not fully certified.

Healthy controls were acquired from a different study.
Consequently, disease and study effects cannot be
separated reliably in the cross-study healthy comparison.

The primary RA versus PsA analysis provides a more
directly comparable within-study contrast.

![S02 Atlas annotation fractions](../results/single_cell_atlas/figures/S02_Atlas_annotation_fractions.png)

**Figure.** Broad and strict marker-supported annotation fractions.
Changes reflect the annotation policy and must not
automatically be interpreted as biological depletion.

[Open original PNG](../results/single_cell_atlas/figures/S02_Atlas_annotation_fractions.png)

## Genetic and regulatory context

A substantial proportion of genome-wide significant
GWAS records falls within the broad MHC interval.
This concentration is consistent with strong regional
association and linkage structure, but does not identify
independent causal loci.

Regulatory direction consistency and genomic proximity
provide additional context. They do not establish
a causal transcriptional regulatory mechanism.

## Candidate prioritisation

The candidate ranking combines multiple evidence
components. The contribution of each component depends
on both nominal weighting and the observed distribution
of the component scores.

UBB and UBC remain in the top-ranked set across the
evaluated ablation scenarios. Their ranking robustness
is evidence about the scoring procedure, not validation
of therapeutic efficacy.

![I14 Candidate ablation rank heatmap](../results/candidate_prioritisation/figures/I14_Candidate_ablation_rank_heatmap.png)

**Figure.** Candidate rank sensitivity across evaluated evidence
perturbations. Persistent ranking is conditional
on the available evidence and ranking policy.

[Open original PNG](../results/candidate_prioritisation/figures/I14_Candidate_ablation_rank_heatmap.png)

## Integrated interpretation

The strongest contribution of this investigation is the
explicit comparison of evidence across analytical scales,
accompanied by sensitivity analysis and computational
validation.

Gene-level agreement across studies is relatively weak,
while pathway-level summaries can exhibit stronger
descriptive concordance. This may reflect aggregation of
related biological signals, but differences in study
contrast and feature definition prevent an interpretation
as independent replication.

## Conclusions

The project establishes a computational framework for
examining inflammatory arthritis across transcriptomic
and genetic evidence layers.

Results identify exploratory patterns, demonstrate
important model sensitivity and provide transparent
evidence for future hypothesis-driven investigations.

Independent cohorts, consistent donor metadata,
orthogonal measurements and experimental validation
are required before stronger biological or clinical
conclusions can be justified.

## Detailed reports

- [Bulk transcriptomic report](02_bulk_transcriptomic_report.md)
- [Single-cell research report](03_single_cell_research_report.md)
- [Statistical genetics report](04_statistical_genetics_report.md)
- [Multi-omics integration report](05_multiomics_integration_report.md)
- [Statistical robustness report](06_statistical_robustness_report.md)
- [Reproducibility report](07_reproducibility_report.md)
- [Research limitations](08_research_limitations.md)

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
