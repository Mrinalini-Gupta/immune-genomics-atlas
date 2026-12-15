# Statistical Fine-Mapping Pilot

## Scientific checkpoint

Regional GWAS-LD compatibility diagnostics and
reference-population sensitivity analyses completed.

The full European reference panel was retained.
Real-data fine-mapping remains on hold.

## Synthetic SuSiE validation

- susieR version: 0.14.2
- Simulation seed: 20261215
- Simulated GWAS sample size: 1500
- Simulated reference sample size: 503
- Correlated Gaussian predictors: 80
- Known causal predictors: 2
- All five model configurations converged.
- Both causal predictors recovered in all models.

This is a deterministic smoke test, not a formal
calibration or coverage study.

## Dependency reproducibility

- Original package count: 29
- Final locked package count: 37
- Additional dependencies: dplyr, generics, magrittr, pillar, pkgconfig, tibble, tidyselect, utf8
- Maximum PIP replay difference: 0.0
- Credible sets: identical
- Runtime namespace isolation: passed

The complete dependency library was reconstructed
from installed packages and verified in a fresh R
process.

Base packages are supplied by the pinned R version.
All non-base namespaces loaded by the test are
covered by the expanded lockfile.

Original dependency records were preserved.

## Reproduction

Lockfile:

    environments/r-susie/renv.lock

Runner:

    bash scripts/bash/run_susie_synthetic.sh LIBRARY OUTPUT

Provide a complete locked R library and a fresh
ignored output directory.

## Limitations

- Same-machine library reconstruction only.
- Cache-independent restoration not validated.
- Cross-platform restoration not validated.
- External LD uncertainty remains unresolved.
- GWAS allele frequencies and per-variant sample sizes absent.
- Original GWAS governance exceptions remain open.
- No real-data causal probabilities inferred.
