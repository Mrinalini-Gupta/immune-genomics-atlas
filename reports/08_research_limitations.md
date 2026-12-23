# Research limitations and future directions

**Immune Genomics Atlas**

**Researcher:** Mrinalini Gupta

Scientific interpretation boundaries and priorities for further investigation.

[Research reports index](README.md) |
[Main repository](../README.md) |
[Scientific results](../results/README.md)

> This report describes exploratory computational research.
> The findings have not undergone independent biological
> replication or peer review. They are not clinical
> recommendations.

## Overview

The project provides exploratory computational
evidence across transcriptomic, genetic and regulatory
datasets.

Its findings must be interpreted in relation to the
original study designs, available metadata, statistical
models and reference resources.

## Study design and cohort differences

The bulk investigation is observational and
cross-sectional.

Age and sex adjustment addresses specific measured
covariates but does not remove all potential confounding.

Early and established rheumatoid arthritis are
cross-sectional categories and do not establish a
longitudinal progression trajectory.

## Single-cell biological replication

Individual retained profiles are not independent
biological replicates.

Sample-associated captures are used for aggregation,
while complete donor independence is not certified.

Healthy controls originate from a separate study.
Disease and study differences are therefore confounded
in the corresponding cross-study comparisons.

## Annotation uncertainty

Cell labels depend on cluster structure, marker
selection, reference information and assignment policy.

Broad annotations can overstate certainty, while
strict criteria can leave a substantial number of
profiles unresolved.

Neither policy establishes definitive lineage identity
without additional supporting evidence.

## Statistical power

The sample-associated RA versus PsA comparisons
contain relatively small groups.

Limited biological sample size affects estimation
uncertainty, multiple-testing power and the
attainable resolution of permutation inference.

Failure to reject a null hypothesis does not
demonstrate equivalence.

## Differential-expression model sensitivity

Statistical inference depends on expression filtering,
normalization, dispersion estimation, test implementation
and multiple-testing family.

Different methods can provide consistent effect direction
while producing different significance decisions.

Invalid numerical test families are excluded and
should not be reinterpreted as valid findings.

## Genetic interpretation

GWAS records are not independent causal variants.

Linkage disequilibrium, ancestry composition,
association model assumptions and MHC-region structure
influence the observed association landscape.

Variant proximity does not identify a causal gene
or prove a specific regulatory mechanism.

## Pathway interpretation

Gene sets overlap and can share leading-edge genes.

Pathway redundancy reduction improves presentation
but does not guarantee statistical independence.

Enrichment may reflect multiple correlated
biological processes rather than a unique mechanism.

## Multi-omics integration

Integrated evidence layers can overlap in source
information and may not be independent.

Cross-study contrasts are not identical.

Correlation and direction agreement should therefore
remain descriptive unless a suitable independent
replication design is available.

## Candidate prioritisation

Composite rankings are conditional on the selected
evidence components, normalization and weighting.

Robust ranking is not a calibrated probability
of disease involvement or therapeutic efficacy.

Neither TMEM196 nor highly ranked integrated
candidates are clinically validated biomarkers or targets.

## Computational reproducibility

Historical replay evidence and fresh numerical
reconstruction support selected analytical components.

The project does not establish a completely
independently installed raw-data-to-results workflow.

Container execution, complete upstream single-cell
reconstruction and some reference releases remain
incompletely verified.

## Data governance and source attribution

External resources retain their original attribution
and applicable redistribution conditions.

Computational checks and structural privacy screening
do not constitute legal clearance or independent
ethical review.

## Priorities for future research

| Priority | Proposed investigation |
|---|---|
| Independent replication | Analyse additional independently collected arthritis cohorts |
| Biological sample identity | Reconcile donor and capture metadata |
| Cross-study integration | Use designs capable of separating study and disease effects |
| Annotation validation | Compare marker-supported assignments with orthogonal reference evidence |
| Expression validation | Investigate low-count candidates using independent measurements |
| Genetic fine-mapping | Resolve association signals with ancestry-appropriate LD |
| Regulatory mechanisms | Evaluate experimentally supported variant-to-gene relationships |
| Portability | Validate independently installed environments and actual containers |

## Final interpretation

The investigation is best positioned as a transparent
exploratory computational research platform.

Its value lies in structured multi-omics analysis,
explicit statistical sensitivity and reproducibility
evidence.

Independent biological and experimental investigations
are necessary before stronger scientific or clinical
conclusions can be established.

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
