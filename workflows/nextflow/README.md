# Nextflow workflows

Nextflow DSL2 provides modular sequencing workflow
orchestration within ImmuneGenomics Atlas.

## Implemented workflows

| Workflow | Purpose | Validation |
|---|---|---|
| [Smoke test](smoke/main.nf) | Basic workflow execution | Tested |
| [NGS quality control](ngs-qc/README.md) | FastQC and MultiQC | Synthetic validation |
| [GSE89408 raw RNA-seq pilot](gse89408-pilot/README.md) | Paired-end QC, preprocessing and quantification | Historical execution validated |

## Raw RNA-seq pilot

The GSE89408 technical pilot contains modular workflows
for raw quality control, fastp preprocessing, Salmon
indexing and paired-end transcript quantification.

Gene-level expression is generated using tximport
and independently checked against transcript-level
estimated counts and TPM values.

The expression-level same-machine replay reproduced
all 12 historical output files byte-for-byte.

See:

- [Scientific methodology](../../docs/raw-rnaseq-pilot.md)
- [Reproduction guide](gse89408-pilot/README.md)
- [Aggregate validation evidence](gse89408-pilot/reproducibility.json)
- [Source integrity manifest](gse89408-pilot/source_checksums.json)

## Validation scope

The historical Nextflow task records have been validated.

Fresh end-to-end replay of the permanent controller
has not yet been tested.

The pilot requires verified external inputs,
historical checkpoints and compatible environments.

The two-sample workflow is not intended for
disease-associated expression inference.

## Synthetic workflow testing

From the repository root, with the required environments:

```bash
make smoke
make qc-smoke
```

These tests assess computational functionality using
synthetic inputs.

## Future development

- Fresh real-data workflow replay validation.
- Cross-platform and containerised execution.
- Production-scale resource profiling.
- Additional functional genomics workflows.
