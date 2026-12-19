# Reproducibility

The release controller was evaluated using the exact
171-package macOS arm64 Conda environment.

All three synthetic benchmark scenarios were replayed.

Aggregate baseline and hybrid performance measures were
compared with the historical results. Cell identifiers,
selected QC decisions and doublet scores were compared
with historical prediction tables.

The score comparison uses an absolute tolerance of 1e-12.

The accompanying reproducibility_results.json records
the individual checks and byte-identity results for
prediction tables.

The benchmark reproduced the negative stress-test findings.
Successful numerical replay does not imply that all
statistical performance targets were achieved.

The synthetic datasets are generated locally. Expression
matrices and cell-level prediction tables are not included
in the release.

Cross-platform reproducibility and real-data validity
remain unestablished.
