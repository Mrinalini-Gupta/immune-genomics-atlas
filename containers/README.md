# Portable scientific execution environment

Immune Genomics Atlas — Mrinalini Gupta

This directory provides a controlled container specification
for the published derived-evidence research explorer.

## Implemented components

| Component | Purpose |
|---|---|
| `Dockerfile` | Python standard-library execution image |
| `.dockerignore` | Restricts the Docker build context |
| `compose.yaml` | Local dashboard service configuration |
| `build_context.py` | Explicit allowlisted execution bundle |
| `runtime.py` | Integrity verification and application execution |
| `smoke_test.sh` | Actual Docker build and runtime checks |
| `validation_status.json` | Tested and untested execution scope |

## Build an approved execution context

Run from the repository root:

```bash
CONTEXT="$(mktemp -d)/iga-context"

python3 containers/build_context.py \
    --output "$CONTEXT"
```

The builder includes published numerical tables, original PNG
figures, notebooks, required documentation and application code.

It excludes the original Git history, raw biological datasets,
credentials, local analytical environments and historical scratch
directories.

The resulting bundle contains a SHA256 manifest for every
included runtime file.

## Execute without Docker

```bash
(
    cd "$CONTEXT/payload"
    PYTHONDONTWRITEBYTECODE=1 \
        python3 containers/runtime.py check
)
```

The isolated runtime checks file integrity, notebook numerical
outputs and the dashboard HTTP interface.

## Build and test using Docker

Docker must already be installed and running.

```bash
bash containers/smoke_test.sh "$CONTEXT"
```

The smoke test builds the image, executes numerical checks,
starts the dashboard and verifies HTTP delivery.

## Launch with Docker Compose

```bash
export IGA_CONTAINER_CONTEXT="$CONTEXT"

docker compose -f containers/compose.yaml up --build
```

Open <http://127.0.0.1:8765/dashboard/>.

Stop the service with:

```bash
docker compose -f containers/compose.yaml down
```

## Runtime isolation

The container specification uses a non-root user. The Compose
configuration requests a read-only root filesystem, dropped
Linux capabilities and a localhost-only published port.

These controls still require validation using an actual
container engine.

## Reproducibility scope

The isolated execution bundle was validated using the available
host Python interpreter.

Docker image construction and runtime execution have not yet
been tested. The base image is tag-pinned but not digest-pinned.

This container reproduces published summary calculations and
provides the scientific research explorer. It does not install
the complete original R, Nextflow, Snakemake or genomics software
environments, or reconstruct the complete raw-data pipeline.

Existing platform-specific analytical environments are
documented in [environments](../environments/README.md).

See [reproducibility status](../reproducibility/REPRODUCTION_STATUS.md)
and [container validation status](validation_status.json).
