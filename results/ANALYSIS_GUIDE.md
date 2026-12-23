# Scientific analysis guide

## Authoritative final analytical outputs

| Investigation | Final analytical source |
|---|---|
| Manhattan figure generation | [Manhattan streaming](statistical_genetics/analysis/Manhattan_streaming.R) |
| Candidate evidence ablation | [Candidate ablation](candidate_prioritisation/analysis/candidate_ablation.R) |
| TMEM196 statistical evidence | [Exact TMEM196](pseudobulk_expression/analysis/exact_TMEM196.R) |
| Controlled QL comparison | [Controlled QL](pseudobulk_expression/analysis/controlled_QL_comparison.R) |
| Atlas aggregate evidence | [Atlas evidence](single_cell_atlas/analysis/final_atlas_evidence.R) |
| Representative pathway figures | [Final pathways](statistical_validation/analysis/final_pathway_figures.R) |
| Research architecture | [Architecture figure](statistical_validation/analysis/research_architecture.R) |

## Historical scripts and supersession

The following scripts preserve earlier analytical stages.

They should not be treated as the authoritative final
reproduction entry points without reviewing subsequent
corrections.

- `GWAS_reconstruction.R`: earlier plotting calculations
  are superseded by `Manhattan_streaming.R`.
- `complete_results.R`: contains a manually rounded historical
  TMEM196 display superseded by `exact_TMEM196.R`.
- `write_scientific_results.py`: historical documentation
  generation; final narratives contain later revisions.
- Bulk correction and diagnostic scripts represent
  successive statistical review checkpoints.

## Execution requirements

Several scripts require local frozen analytical checkpoints.
They are included for transparency and provenance, rather
than as a claim of independent standalone reproducibility.

Some scripts produce sample-level intermediate outputs
when executed locally. Those outputs are not automatically
approved for public distribution.

Biological-sample identifier column references are retained
because they are required for valid sample alignment,
aggregation and statistical inference.

See [REPRODUCIBILITY.md](REPRODUCIBILITY.md).
