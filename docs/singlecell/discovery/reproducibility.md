# Cellular discovery reproducibility

The independent synthetic QC fixture was regenerated
using the published QC benchmark controller.

Five analytical stages and ten aggregate research tables
were reproduced.

The local historical verification compared 36 Leiden
partitions, 315,864 partition-cell assignments and 52,644
annotation labels.

Marker scores were compared using an absolute tolerance
of 1e-8.

See the aggregate reproducibility_results.json for actual
numerical differences and byte-identity results.

The comparison utility accepts historical discovery,
historical annotation, fresh replay and output paths.

Individual cell-level predictions and expression matrices
are not distributed with the release.

The results establish reproducibility in the tested locked
macOS arm64 environment. Cross-platform reproducibility
and real biological validity remain unestablished.
