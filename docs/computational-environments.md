# Computational Environments

## Development platform

Initial workflow development and testing:

- Operating system: macOS
- Architecture: Apple Silicon ARM64
- CPU: 8 cores
- Physical memory: 8 GB

Large sequencing and single-cell workloads will require
appropriately provisioned remote computing resources.

## Core environment

Environment: iga-core

| Software | Tested version |
|---|---|
| Python | 3.11.18 |
| OpenJDK | 21.0.13.1 |
| Nextflow | 26.04.6 |
| pytest | 9.2.0 |
| pip | 26.2.2 |

Recreate using:

    conda env create -f environments/core.yml

## Snakemake environment

Environment: iga-snakemake

| Software | Tested version |
|---|---|
| Python | 3.12.16 |
| Snakemake | 9.27.1 |

Recreate using:

    conda env create -f environments/snakemake.yml

## Java configuration

The local Nextflow test runner explicitly selects the
OpenJDK runtime installed inside the core environment.

This avoids dependence on incompatible system Java
installations.

## Workflow tests

Run both workflow smoke tests using:

    make smoke

The Nextflow test verifies local process execution,
Bash execution and output channel handling.

The Snakemake test verifies dependency resolution,
synthetic genetic variant filtering, resource
declarations and incremental execution.

## Expected synthetic results

- Total variants: 6
- Significant variants: 3
- Significance threshold: p < 5e-8
- Significant variant IDs: sim002, sim004 and sim006

These values are synthetic test expectations,
not biological research findings.

## Output management

Every smoke-test run creates a new directory inside
scratch/.

Generated outputs and runtime logs are excluded
from Git version control.

## Reproducibility limitations

Environment specifications pin direct dependencies.

They are not complete platform-specific lock files.

Installation from these specifications on other
operating systems has not yet been validated.

Workflow resource declarations do not guarantee
hard operating-system memory limits.

No production genomic datasets have been analysed
as part of these smoke tests.

## Statistical genomics

The isolated R environment is maintained in `environments/r/`.

It uses R 4.6.0, Bioconductor 3.24 and renv, with
70 verified locked package versions.

A cache-assisted restoration into a separate project
library was successfully validated on Apple Silicon.

See the [R environment documentation](../environments/r/README.md)
for setup, validation evidence, compiler troubleshooting
and reproducibility limitations.

## Genomic command-line environment

The `iga-genetics` environment provides SAMtools,
BCFtools, HTSlib, BEDTools and PLINK 2.

See [genomic infrastructure](../environments/genetics.md)
for installation, exact platform locking and validation.

The functional test can be executed with `make genetics-smoke`.

## Exact platform locking

All four Conda environments have validated explicit
osx-arm64 lockfiles containing exact package builds
and repository checksums.

See [platform lockfiles](../environments/locks/README.md).

Independent restoration and Linux/HPC validation
remain outstanding.
