# Statistical model reproduction

## Primary bulk transcriptomics

The primary bulk analysis uses 165 biological sample records,
including 140 rheumatoid arthritis cases and 25 healthy controls.

The recovered analytical feature universe contains 20,177
features. Models adjust for age, sex and disease status.

The original count representation contains fractional values.
The edgeR and limma workflows preserve these values.

R nearest-integer rounding exactly reconstructs all 3,329,205
entries of the historical DESeq2 integer input matrix.

The upstream origin of fractional quantification values
remains to be reconciled with original acquisition records.

## Validated model specifications

- edgeR: modern quasi-likelihood fitting, robust enabled,
  legacy disabled, no additional estimateDisp step.
- limma: voom with no additional normalisation, followed
  by linear modelling and empirical Bayes moderation.
- DESeq2: parametric dispersion fitting and Wald inference
  using the reconstructed integer count matrix.
- Formal minimum-effect thresholds of 0.5 and 1 are tested
  for limma and DESeq2.

The historical edgeR model is reproduced without supplying
saved dispersion parameters or saved fitted coefficients.

The primary bulk inference comparisons use explicit
gene-level numerical tolerances and require identical
discovery sets.

## Execution

Supply the four original analytical inputs identified in
[bulk_input_manifest.tsv](bulk_input_manifest.tsv).

Run:

    python3 reproducibility/models/run_bulk.py \
      --input-root /path/to/verified_inputs \
      --output /path/to/new_results \
      --rscript Rscript

The output directory must not already exist.

The optional IGA_R_LIBRARY environment variable selects
a preinstalled compatible R package library.

## Single-cell model reproduction

Fresh sample-level pseudobulk fitting reproduced the
historical expression inference benchmarks.

Of 27 tested statistical configurations, 23 were valid.
Four edgeR minimum-effect configurations reproduced the
previously identified numerical failures involving 597
invalid probabilities.

The affected pooled inference families remain excluded.
Reproduction of the failure is not statistical validation
of those rejected methods.

The controlled modern and legacy edgeR comparisons
were reproduced, as were the selected TMEM196 effect
estimates and multiple-testing results.

These original scripts are available under
results/pseudobulk_expression/analysis.

Their local historical checkpoint dependencies have not
all been removed.

## Candidate prioritisation

The historical weighting scenarios and candidate ranking
procedures were reproduced from recovered evidence inputs.

These calculations concern exploratory prioritisation.
They do not validate causal or therapeutic targets.

## Numerical validation evidence

- [Canonical bulk model equivalence](evidence/bulk_model_equivalence.tsv)
- [Historical edgeR fitting replay](evidence/edgeR_historical_replay.tsv)
- [Bulk configuration sensitivity](evidence/bulk_configuration_sensitivity.tsv)
- [Count representation audit](evidence/bulk_count_representation.tsv)
- [DESeq2 integer conversion](evidence/DESeq2_count_conversion.tsv)
- [Stage 26 numerical comparisons](evidence/stage26_numerical_checks.tsv)
- [Stage 26 execution status](evidence/stage26_module_status.tsv)
- [Recorded R environment](environment.txt)

## Reproduction boundaries

These validations establish computational reproduction
from recovered count-level or derived analytical inputs.

The saved limma and DESeq2 fitted objects provide
historical numerical references. DESeq2 also uses the
original recovered model metadata.

The analytical inputs and complete fitted reference objects
are not distributed with this repository.

An isolated source snapshot was tested using explicitly
supplied local inputs and an existing R environment.

Independent environment installation, complete original
GEO acquisition, exact reference-resource reconstruction
and every upstream raw-data transformation have not
been validated.

This is computational reproduction, not independent
biological replication.
