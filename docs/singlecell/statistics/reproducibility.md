# Reproducing the statistical genomics benchmark

Run all commands from the repository root.

## Computational prerequisites

Use the existing locked `iga-singlecell` Python environment.

The historical native R runtime is R 4.6.0, with edgeR 5.0.0,
DESeq2 1.54.0 and limma 4.0.0 in the isolated project library.

Nine historical package-build warnings indicated that some
dependencies were built under R 4.6.2.

Full reconstruction of the R binary environment and reproducibility
on other platforms have not yet been demonstrated.

Set the following environment variables to the locations of your
verified R executable and isolated R package library.

```bash
export RSCRIPT=/path/to/Rscript
export RLIB=/path/to/project/R/library
```

## 1. Verify the release

```bash
conda run -n iga-singlecell python -I -B \
  src/python/singlecell/statistics/run_statistical_benchmark.py \
  --verify-only
```

## 2. Regenerate the upstream synthetic benchmark

```bash
mkdir -p scratch
WORK="$(mktemp -d "$PWD/scratch/statistical-benchmark-XXXXXXXX")"

conda run --no-capture-output -n iga-singlecell python -I -B \
  src/python/singlecell/discovery/run_discovery_benchmark.py \
  --output "$WORK/upstream"
```

## 3. Create the upstream integrity contract

```bash
conda run -n iga-singlecell python -I -B \
  src/python/singlecell/statistics/create_statistical_contract.py \
  --upstream "$WORK/upstream" \
  --output "$WORK/contract"
```

The contract builder verifies the published discovery and annotation
inventories, three original simulation truth fingerprints, and the
seven required independent input artifacts.

## 4. Execute all eight statistical stages

```bash
conda run --no-capture-output -n iga-singlecell python -I -B \
  src/python/singlecell/statistics/run_statistical_benchmark.py \
  --contract "$WORK/contract/upstream_contract.json" \
  --contract-sha256 "$(cat "$WORK/contract/contract_sha256.txt")" \
  --output "$WORK/statistical" \
  --rscript "$RSCRIPT" \
  --r-library "$RLIB"
```

The full controller requires a clean main branch matching the local
origin/main tracking reference. It does not fetch remote changes.

## 5. Verify exact scientific reproduction

```bash
conda run -n iga-singlecell python -I -B \
  src/python/singlecell/statistics/verify_statistical_replay.py \
  --replay "$WORK/statistical"
```

This verifies the 131 stage artifacts against their stage manifests
and compares the 107 scientific TSV files against their permanent
historical SHA-256 reference.

The verifier requires exact table bytes. A difference is reported
as a failed exact-reproducibility check, even if floating-point
estimates might otherwise be numerically similar.

## 6. Permanent regression tests

```bash
python -I -B \
  tests/singlecell/statistics/test_statistical_release.py

make validate
```

## Reproducibility boundaries

The independently executed benchmark uses the same simulation seeds.
It demonstrates computational reproducibility under the existing
environment, not independent biological validation.

The published upstream implementation omits three historical
discovery development artifacts and one historical annotation source
artifact from its generated manifests. The 41-entry discovery and
27-entry annotation manifests are fully verified.

The underlying statistical models remain unchanged.

Large intermediate count matrices, per-cell expression outputs and
complete gene-level result inventories remain in ignored scratch
directories. Aggregate results and exact scientific table fingerprints
are retained in the permanent release.
