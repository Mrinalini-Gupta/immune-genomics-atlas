# Exploratory candidate prioritisation

[Back to research results](../README.md)

## Research question

How sensitive are candidate rankings to the inclusion
or removal of individual evidence components?

## Statistical methods

Six recorded evidence components define the historical
balanced heuristic score. All 540 candidate-lineage records
were retained before gene-level maximum-score aggregation.

Nine ranking scenarios, including the balanced baseline,
were evaluated. Removed contributions were subtracted
before reranking the 458 unique genes.

Top-ranked sets retain ties.

## Results

All four historical score formulae and gene rankings
were reproduced.

The direct gene-expression component is inactive:
none of the selected candidate-lineage records satisfies
the historical single-cell discovery criterion.

Removing regulatory support gives a top-set Jaccard
similarity of 0.163, whereas removing local genetic
context gives 0.852.

UBB and UBC retain top-25 membership across all nine
evaluated scenarios.

The historical MHC gene-context perturbation changed
no genetic-context scores and therefore provides no
active perturbation evidence.

## Scientific interpretation

Candidate rankings depend strongly on pathway and
regulatory evidence. Nominal component weights differ
from realised contributions.

The two consistently retained genes represent conditional
research-priority stability within this specific scoring
framework.

## Figures

### I10 Candidate evidence coverage

![I10 Candidate evidence coverage](figures/I10_Candidate_evidence_coverage.png)

**Figure interpretation.** Candidate-lineage evidence-component coverage.

[Vector PNG](figures/I10_Candidate_evidence_coverage.png)

### I11 Active ablation top25 Jaccard

![I11 Active ablation top25 Jaccard](figures/I11_Active_ablation_top25_Jaccard.png)

**Figure interpretation.** Top-candidate Jaccard similarity after evidence removal.

[Vector PNG](figures/I11_Active_ablation_top25_Jaccard.png)

### I12 Active ablation rank correlation

![I12 Active ablation rank correlation](figures/I12_Active_ablation_rank_correlation.png)

**Figure interpretation.** Global gene-ranking correlation under component ablation.

[Vector PNG](figures/I12_Active_ablation_rank_correlation.png)

### I13 Genetic ablation rank displacement

![I13 Genetic ablation rank displacement](figures/I13_Genetic_ablation_rank_displacement.png)

**Figure interpretation.** Candidate rank displacement after genetic and external disease-evidence removal.

[Vector PNG](figures/I13_Genetic_ablation_rank_displacement.png)

### I14 Candidate ablation rank heatmap

![I14 Candidate ablation rank heatmap](figures/I14_Candidate_ablation_rank_heatmap.png)

**Figure interpretation.** Rank sensitivity of the original balanced top-candidate set.

[Vector PNG](figures/I14_Candidate_ablation_rank_heatmap.png)

### T01 Nominal realised score contributions

![T01 Nominal realised score contributions](figures/T01_Nominal_realised_score_contributions.png)

**Figure interpretation.** Nominal weights compared with realised aggregate score contributions.

[Vector PNG](figures/T01_Nominal_realised_score_contributions.png)

## Numerical evidence

- [ablation_perturbation_activity.tsv](tables/ablation_perturbation_activity.tsv)
- [ablation_weight_specifications.tsv](tables/ablation_weight_specifications.tsv)
- [active_ablation_sensitivity_summary.tsv](tables/active_ablation_sensitivity_summary.tsv)
- [all_ablation_robust_top25_candidates.tsv](tables/all_ablation_robust_top25_candidates.tsv)
- [candidate_evidence_component_summary.tsv](tables/candidate_evidence_component_summary.tsv)
- [evidence_tier_summary.tsv](tables/evidence_tier_summary.tsv)
- [historical_MHC_perturbation_activity.tsv](tables/historical_MHC_perturbation_activity.tsv)
- [historical_gene_ranking_audit.tsv](tables/historical_gene_ranking_audit.tsv)
- [historical_score_reconstruction.tsv](tables/historical_score_reconstruction.tsv)
- [ranking_policy_verification.tsv](tables/ranking_policy_verification.tsv)
- [ranking_sensitivity_summary.tsv](tables/ranking_sensitivity_summary.tsv)
- [realised_score_contribution.tsv](tables/realised_score_contribution.tsv)

## Reproducibility

The associated source code and frozen analytical checkpoints provide the evidence provenance. Checkpoint-dependent scripts are not represented as independently portable workflows.

- [candidate_ablation.R](analysis/candidate_ablation.R)

## Limitations

Ranking scores are review heuristics rather than
probabilities of target validity.

The candidate universe is fixed across ablations.
External disease evidence can overlap with genetic evidence.

No candidate is established as a validated therapeutic
target, causal disease gene or clinically effective treatment.

## Release status

Local scientific review candidate. Public redistribution and source-portability review remain required.

## Data sources

[Dataset accessions and source attribution](../DATA_SOURCES.md)

[Reproducibility requirements](../REPRODUCIBILITY.md)

## Additional analysis source

- [candidate_ablation.R](analysis/candidate_ablation.R)
