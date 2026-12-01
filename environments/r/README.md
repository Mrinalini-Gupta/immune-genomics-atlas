# Statistical Genomics Environment

## Purpose

This environment supports reproducible transcriptomics,
statistical genomics and downstream multi-omics analyses
for ImmuneGenomics Atlas.

## Validated platform

- Apple Silicon ARM64
- R 4.6.0
- Bioconductor 3.24
- renv 1.3.1
- Apple Clang 21.0.0
- macOS SDK 27.2

## Core scientific packages

| Package | Validated version |
|---|---|
| DESeq2 | 1.54.0 |
| edgeR | 5.0.0 |
| limma | 4.0.0 |
| GenomicRanges | 1.66.0 |
| SummarizedExperiment | 1.44.0 |
| BiocParallel | 1.48.0 |
| SparseArray | 1.13.5 |
| BiocManager | 1.30.27 |
| ggplot2 | 4.0.4 |
| testthat | 3.3.2 |

The lockfile records 70 resolved package versions.

The DESCRIPTION manifest declares the intended
dependencies using explicit renv snapshot mode.

## Activate the environment

From the repository root:

    cd environments/r
    Rscript --vanilla -e 'source("renv/activate.R"); renv::status()'

## Restore the environment

From environments/r:

    Rscript --vanilla -e 'source("renv/activate.R"); renv::restore(prompt = FALSE)'

Use the recorded R version where possible.

Repository availability and system-level compilation
requirements may affect restoration.

## Validation performed

- All 70 locked package versions verified.
- All 12 declared scientific and environment dependencies loaded.
- Bioconductor source repository consistency verified.
- Original renv environment synchronised.
- Separate project library reconstructed using renv::restore().
- Restored package versions matched the original lockfile.
- SummarizedExperiment construction tested.
- BiocParallel serial computation tested.
- GenomicRanges interval overlap tested.
- Original lockfile checksum preserved.
- Restored environment synchronised following metadata reconciliation.

## macOS compiler troubleshooting

During installation, Apple Clang could not locate the
standard C++ header cstring.

The headers existed inside the active macOS SDK.

A temporary SDK configuration resolved compilation:

    export SDKROOT="$(xcrun --sdk macosx --show-sdk-path)"
    export CPLUS_INCLUDE_PATH="$SDKROOT/usr/include/c++/v1"

A temporary R Makevars file additionally supplied:

    CPPFLAGS += -isystem $(SDKROOT)/usr/include/c++/v1

The temporary file was selected using R_MAKEVARS_USER.

This workaround was validated through native C++ compilation,
R shared-library compilation and Bioconductor source builds.

No system-wide compiler configuration was modified.

## Bioconductor release consistency

The installed BiocParallel version was initially 1.47.0.
It was replaced with release source version 1.48.0.

SparseArray was initially installed at version 1.14.0.
The Bioconductor 3.24 source repository reported 1.13.5
during validation.

The environment was aligned with the source repository.

Source repository checks used:

    options(pkgType = "source")

BiocManager::valid() subsequently returned TRUE.

Package versions should not be changed merely to
suppress an installation warning.

## Corrupted archive recovery

An initial restoration failed because a downloaded
SummarizedExperiment binary archive was truncated.

Only the affected archive was quarantined.

The subsequent retrieval and restoration succeeded.

The original project library and lockfile were preserved.

## Restoration metadata

The restored library contained the same 70 package
versions as the original environment.

Fourteen Bioconductor package records nevertheless
produced renv metadata synchronisation warnings.

A source-configured snapshot reconciled the metadata
in the scratch restoration project without changing
package versions.

The original repository lockfile remained unchanged.

## Validation limitations

The restoration was performed on the same Mac using
a separate project library and an available package cache.

This demonstrates local version-level reproducibility,
not byte-identical installations or clean-machine
and cross-platform reproducibility.

Some binary packages were built under R 4.6.2 while
the installed runtime was R 4.6.0.

Package loading and the reported functional tests passed.

Linux, containerised and HPC execution remain unverified.

Scientific differential expression analyses and
formal statistical benchmarking are separate milestones.

## Data protection

Installed package libraries, package caches,
temporary compiler configurations and restoration
artifacts must not be committed.

No patient-derived data were used during validation.
