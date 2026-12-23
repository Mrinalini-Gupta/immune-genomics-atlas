# Statistical and numerical validation

[Back to research results](../README.md)

## Research question

Are the released numerical results internally consistent,
traceable and appropriately restricted when computational
or statistical problems are detected?

## Statistical methods

Validation includes probability-range checks, complete
testing-family reconstruction, saved-model comparison,
score reproduction, omission diagnostics and source
checksum verification.

## Results

The historical bulk edgeR discovery set was reproduced
to numerical precision.

All 80,100 secondary feature-contrast testing records
were audited using complete testing families.

The genetic analysis preserves extreme positive
probabilities on the log scale and corrects cumulative
chromosome-coordinate integer overflow.

The historical candidate-scoring and ranking results
were reproduced before active evidence ablation.

## Scientific interpretation

Internal validation improves numerical traceability and
helps distinguish computational defects from substantive
method-dependent findings.

## Figures

Numerical validation is provided in the linked evidence tables below.
## Numerical evidence

- [DESeq2_unavailable_test_summary.tsv](tables/DESeq2_unavailable_test_summary.tsv)
- [candidate_ablation_validation.tsv](tables/candidate_ablation_validation.tsv)
- [execution_status.tsv](tables/execution_status.tsv)
- [final_bulk_validation.tsv](tables/final_bulk_validation.tsv)
- [formal_volcano_plotting_audit.tsv](tables/formal_volcano_plotting_audit.tsv)

## Reproducibility

The associated source code and frozen analytical checkpoints provide the evidence provenance. Checkpoint-dependent scripts are not represented as independently portable workflows.


## Limitations

Successful execution does not establish model calibration,
causal validity or independent biological replication.

Saved-checkpoint reproduction is distinct from independent
end-to-end reconstruction from raw source data.

## Release status

Local scientific review candidate. Public redistribution and source-portability review remain required.

## Data sources

[Dataset accessions and source attribution](../DATA_SOURCES.md)

[Reproducibility requirements](../REPRODUCIBILITY.md)

## Additional analysis source

- [complete_results.R](analysis/complete_results.R)
- [final_pathway_figures.R](analysis/final_pathway_figures.R)
- [research_architecture.R](analysis/research_architecture.R)
- [write_scientific_results.py](analysis/write_scientific_results.py)
