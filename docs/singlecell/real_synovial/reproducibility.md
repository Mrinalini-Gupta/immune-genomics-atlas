# Checkpoint reproducibility

## Validated local execution

The historical 18R execution verified nine source checkpoints
and 1,198 protected source files.

It independently replayed:

- 42 abundance tests and 5,292 permutation statistics.
- 112 full-gene pseudobulk count conservation checks.
- 93 expression multiple-testing families.
- 110 GSEA multiple-testing families.
- 349,044 ORA probabilities.
- Six CAMERA multiple-testing families.

The fresh integration replay reproduced all 20 selected
scalar metrics and all 23 output tables byte-for-byte.

A total of 235,109 rows and 9,138,432 table values
were compared. Six integration figures were regenerated;
pixel-level identity was not asserted.

## BH testing families

The corrected audit counts all eligible hypotheses in a
testing family, including hypotheses with missing p-values,
while preserving those missing results.

The original 18P statistical outputs were not altered.
Numerical tolerances were not relaxed.

## Run the portable verifier

The following command requires the original local scratch
checkpoint tree. A GitHub clone alone is insufficient.

From the repository root:

```bash
python3 -I -B     src/python/singlecell/real_synovial/verify_checkpoint.py     --root "$PWD"     --contract configs/real-synovial/release_contract.json     --output scratch/real_synovial_verification.json
```

## Run the checkpoint verification workflow

With Snakemake installed:

```bash
snakemake     --snakefile workflows/snakemake/real_synovial/Snakefile     --cores 1     --forceall     --config     root="$PWD"     python="$(command -v python3)"     receipt="$PWD/scratch/real_synovial_verification.json"
```

Use `--forceall` when rechecking file contents.

The portable workflow verifies existing checkpoints and their
historical receipts. It does not execute fresh expression
models or repeat the historical integration analysis.

The original 18R DAG and analytical source snapshots are
preserved separately for provenance and expert review.
