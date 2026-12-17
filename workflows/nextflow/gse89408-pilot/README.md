# GSE89408 raw RNA-seq pilot

A modular Nextflow and R/Python workflow for technical
validation of paired-end bulk RNA-seq processing.

## Status

Historical raw sequencing workflows and their checkpoint
outputs have been validated.

The gene-level expression stage has passed a same-machine
replay with 12 byte-identical regenerated outputs.

Fresh end-to-end execution of the permanent replay
controller remains untested.

This workflow is separate from the publisher-supplied
cohort expression analysis.

## Directory structure

```text
gse89408-pilot/
├── README.md
├── replay.py
├── reproducibility.json
├── source_checksums.json
├── raw-qc/
│   ├── main.nf
│   ├── nextflow.config
│   ├── recover_missing_mate.py
│   ├── validate_qc.py
│   └── modules/
├── trimming/
│   ├── main.nf
│   ├── nextflow.config
│   ├── validate_trimming.py
│   ├── fastp-osx-arm64.lock.txt
│   └── modules/
├── salmon-index/
│   ├── main.nf
│   ├── nextflow.config
│   ├── salmon-osx-arm64.lock.txt
│   └── modules/
└── quantification/
    ├── main.nf
    ├── nextflow.config
    ├── runtime-lock.txt
    ├── validate_quantification.py
    ├── modules/
    └── mapping_review/
```

The gene-level expression source is maintained in
[src/R/transcriptomics/import_gse89408_expression.R](../../../src/R/transcriptomics/import_gse89408_expression.R).

## Computational stages

| Stage | Implementation |
| --- | --- |
| FASTQ acquisition recovery | Python |
| Raw sequencing QC | Nextflow, FastQC, MultiQC |
| Read preprocessing | Nextflow, fastp |
| Post-trimming QC | Nextflow, FastQC, MultiQC |
| Reference indexing | Nextflow, Salmon |
| Transcript quantification | Nextflow, Salmon |
| Mapping diagnostics | Python |
| Gene aggregation | R, tximport |
| Duplicate-aware matrices | R |
| Reproducibility verification | Python and R |

## Runtime requirements

- Python 3.11 or later.
- Conda with the existing `iga-core` environment.
- Nextflow and Java in the core environment for fresh mode.
- The `iga-ngs` environment for FastQC and MultiQC.
- fastp 0.24.3.
- Salmon 1.10.3.
- R and an isolated library containing tximport 1.42.0.
- Git for repository-state protection.
- Sufficient local storage for verified inputs and outputs.

The retained explicit fastp and Salmon locks target
macOS on Apple Silicon (`osx-arm64`).

They do not constitute a tested cross-platform
environment specification.

The R library must already be available and compatible
with the selected R runtime.

The controller does not install dependencies.

## Required external dependencies

The repository does not bundle sequencing datasets,
reference data, historical analysis outputs or installed
software environments.

The replay controller requires an existing local set
of historical inputs and validation checkpoints.

| Argument | Required directory |
| --- | --- |
| `--raw` | Dataset directory containing `fastq/` |
| `--metadata` | Audited metadata and `metadata_report.json` |
| `--reference` | GENCODE files, `tx2gene.tsv` and reference report |
| `--raw-qc` | Historical acquisition and raw QC checkpoint |
| `--trimming` | Historical preprocessing checkpoint |
| `--index` | Historical Salmon index checkpoint |
| `--quantification` | Historical quantification and mapping audit |
| `--sensitivity` | Historical sensitivity checkpoint and affected-gene list |
| `--expression` | Historical gene-expression results and checkpoint |
| `--r-library` | Existing isolated tximport library |
| `--fastp-env` | Existing fastp Conda prefix |
| `--salmon-env` | Existing Salmon Conda prefix |
| `--output` | New empty directory inside ignored repository scratch storage |

The current controller requires these directory arguments
even when the selected mode does not execute the
corresponding runtime.

The historical validation reports must contain their
original checksum mappings.

A clean clone alone is insufficient to reproduce the
historical results.

## Replay modes

| Mode | Operation | Validation status |
| --- | --- | --- |
| `verify` | Check historical integrity without executing analytical stages | Verification routine exercised during expression replay |
| `expression` | Verify historical inputs and rerun gene aggregation | Same-machine replay passed |
| `fresh` | Re-execute raw QC, preprocessing, indexing, quantification, mapping audit and aggregation | Implemented, not yet tested |

The recommended reproduction mode for the current
release is `expression`.

Fresh mode still requires verified historical dependencies.
It does not download the cohort, independently reconstruct
metadata and reference acquisition, or rerun the complete
historical mapping-sensitivity experiment.

Fresh mode is not a validated clean-room reproduction.

## Inspect the controller interface

From the repository root:

```bash
conda run -n iga-core python -B \
    workflows/nextflow/gse89408-pilot/replay.py --help
```

## Reproduce the expression-level checkpoint

Set the following shell variables to the corresponding
existing local directories before executing the example:

```text
IGA_RAW
IGA_META
IGA_REF
IGA_RAWQC
IGA_TRIM
IGA_IDX
IGA_QUANT
IGA_SENS
IGA_EXPR
IGA_LIBRARY
IGA_FASTP_ENV
IGA_SALMON_ENV
```

Then run from the repository root:

```bash
set -euo pipefail

ROOT="$PWD"

: "${IGA_RAW:?Set the raw data directory}"
: "${IGA_META:?Set the metadata directory}"
: "${IGA_REF:?Set the reference directory}"
: "${IGA_RAWQC:?Set the raw QC checkpoint}"
: "${IGA_TRIM:?Set the trimming checkpoint}"
: "${IGA_IDX:?Set the index checkpoint}"
: "${IGA_QUANT:?Set the quantification checkpoint}"
: "${IGA_SENS:?Set the sensitivity checkpoint}"
: "${IGA_EXPR:?Set the expression checkpoint}"
: "${IGA_LIBRARY:?Set the isolated R library}"
: "${IGA_FASTP_ENV:?Set the fastp environment}"
: "${IGA_SALMON_ENV:?Set the Salmon environment}"

CONDA="$(command -v conda)"
RSCRIPT="$(command -v Rscript)"

mkdir -p "$ROOT/scratch"

OUTPUT=$(mktemp -d \
    "$ROOT/scratch/gse89408-raw-replay.XXXXXX")

"$CONDA" run \
    --no-capture-output \
    --name iga-core \
    python -B \
    "$ROOT/workflows/nextflow/gse89408-pilot/replay.py" \
    --mode expression \
    --raw "$IGA_RAW" \
    --metadata "$IGA_META" \
    --reference "$IGA_REF" \
    --raw-qc "$IGA_RAWQC" \
    --trimming "$IGA_TRIM" \
    --index "$IGA_IDX" \
    --quantification "$IGA_QUANT" \
    --sensitivity "$IGA_SENS" \
    --expression "$IGA_EXPR" \
    --r-library "$IGA_LIBRARY" \
    --fastp-env "$IGA_FASTP_ENV" \
    --salmon-env "$IGA_SALMON_ENV" \
    --core-env iga-core \
    --conda "$CONDA" \
    --rscript "$RSCRIPT" \
    --output "$OUTPUT"

cat "$OUTPUT/validation.json"
```

The shell variables must identify the historical dependencies
described above. Absolute directory paths are recommended.

The controller writes new results into the selected
empty scratch directory.

Existing historical analytical outputs are not intended
to be overwritten.

Large FASTQ files are rehashed during verification.
No sequencing reads are downloaded by the controller.

## Expected expression replay evidence

A successful validated replay reports:

```text
historical_verification_and_expression_replay_passed
```

The associated expression checkpoint reports:

```text
gene_expression_same_machine_replay_passed
```

The reference same-machine run achieved:

| Validation | Result |
| --- | ---: |
| Permanent source checksums | 24 |
| Historical SHA-256 verification entries | 174 |
| Publisher FASTQ MD5 checks | 4 |
| Compared expression outputs | 12 |
| Byte-identical outputs | 12 |
| Full gene rows | 78,277 |
| Conservative gene rows | 77,681 |
| Technical pilot samples | 2 |

These are historical reference results, not a guarantee
of identical outcomes on other machines or software versions.

## Output conventions

Replay outputs remain under ignored scratch storage.

Typical expression-mode outputs include:

```text
validation.json
gene-expression/
    expression.log
    replay_validation.json
    results/
```

The results directory contains full and conservative
expression matrices, ambiguity flags, summaries and
serialized tximport objects.

These local analytical results must not be committed
without appropriate data-governance review.

## Source preservation

The 24 analytical sources were consolidated from
historically exercised development files.

Their SHA-256 checksums are recorded in
[source_checksums.json](source_checksums.json).

The replay controller and aggregate reproducibility
evidence are maintained separately.

The retained acquisition recovery script documents
the original sample substitution procedure; the replay
controller uses already verified effective FASTQ inputs.

## Scientific limitations

The workflow demonstrates computational and technical
validation, not clinical or disease-associated inference.

Mapping-quality review remains open.

The sparse Salmon index does not contain genome decoys.

Independent replication, cross-platform restoration
and fresh end-to-end replay remain unverified.

Dataset-specific redistribution rights have not
been established.

## Further documentation

- [Scientific methodology and findings](../../../docs/raw-rnaseq-pilot.md)
- [Aggregate reproducibility evidence](reproducibility.json)
- [Replay controller](replay.py)
- [Separate cohort analysis](../../../docs/bulk-transcriptomics-pilot.md)
- [Statistical workflow guide](../../snakemake/bulk_transcriptomics/README.md)
- [Data governance](../../../docs/research/data-governance.md)
