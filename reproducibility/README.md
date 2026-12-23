# Reproducing scientific results

## Supported portable modules

The reproduction controller regenerates selected scientific
outputs using checksum-verified aggregate research inputs.

- Atlas annotation population inventory.
- Atlas annotation profile-count figure.
- Atlas annotation fraction figure.
- Exact TMEM196 model evidence table.
- Exact TMEM196 statistical evidence figure.

No historical scratch checkpoint is needed by these modules.

## Software requirements

- Python 3.9 or newer.
- R.
- ggplot2.
- scales.

Package versions used during validation are recorded in
the accompanying environment inventory.

## Verify declared inputs

    python3 reproducibility/reproduce.py --module verify

## Regenerate supported results

    python3 reproducibility/reproduce.py --module all --output reproduced-results

The output directory must not already exist.

Optional R executable and package-library overrides:

    python3 reproducibility/reproduce.py \
      --rscript /path/to/Rscript \
      --r-library /path/to/R/library \
      --output reproduced-results

## Numerical validation

Regenerated tables are compared with the reference tables.

Categorical fields must match exactly. Numerical fields
are compared with explicit floating-point tolerances.

Generated figures are checked for valid PNG and PDF
signatures. Pixel-identical rendering across operating
systems is not established by these checks.

## Reproduction scope

This workflow reproduces derived scientific evidence,
not original expression-model fitting or cell annotation.

Full raw-data acquisition, historical resource-version
reconciliation, independent environment installation,
bulk model reproduction, single-cell model reproduction,
GWAS reproduction and multiomics reproduction remain
outside the validated scope of these portable modules.

The full atlas must not be described as independently
reproducible from raw data on the basis of these tests.

## Original research input acquisition

A checksum-verified acquisition contract is available for the original RA GWAS source file.

- [Input acquisition instructions](ACQUISITION.md)
- [Frozen acquisition manifest](acquisition_manifest.tsv)

Other historical source dependencies remain under reconciliation.

## Canonical statistical reconstruction

Selected original-source GWAS calculations and derived statistical evidence can be reconstructed from checksum-verified analytical inputs.

- [Canonical execution instructions](canonical/README.md)
- [Portable input contract](canonical/input_contract_template.tsv)
- [Numerical validation evidence](canonical/validation_checks.tsv)

Upstream expression model fitting, original GEO acquisition and historical reference reconstruction remain outside this validated scope.

## Validated statistical model refitting

Fresh primary bulk edgeR, limma and DESeq2 models reproduce seven historical inference benchmarks. Fresh pseudobulk fitting and candidate reconstruction also reproduce their selected historical checks.

- [Statistical reproduction workflows](models/README.md)
- [Canonical bulk validation evidence](models/evidence/bulk_model_equivalence.tsv)

Complete original-data reconstruction and independent software installation remain outside the validated scope.

## Original-source reconstruction

The primary bulk analytical inputs were reconstructed from the recovered publisher-deposited GEO matrix and historical metadata. All 17 input comparisons passed with zero observed differences.

Both original single-cell supplementary archives match their historical acquisition checksums.

- [Upstream reproduction evidence](upstream/README.md)

Single-cell upstream transformations and independent environment installation remain incompletely validated.


## Consolidated scientific reproduction status

- [Scientific reproduction status](REPRODUCTION_STATUS.md)
- [Historical single-cell evidence](singlecell_historical_evidence.tsv)
- [Recovered reference-resource observations](reference_resource_status.tsv)
- [Validation scope](validation_scope.tsv)
- [Third-party notices](../THIRD_PARTY_NOTICES.md)

The historical single-cell evidence includes 26 report
consistency and integrity comparisons. These are not a
new full single-cell computational replay.
