# Computational reproducibility report

**Immune Genomics Atlas**

**Researcher:** Mrinalini Gupta

Source provenance, numerical reconstruction and portable execution.

[Research reports index](README.md) |
[Main repository](../README.md) |
[Scientific results](../results/README.md)

> This report describes exploratory computational research.
> The findings have not undergone independent biological
> replication or peer review. They are not clinical
> recommendations.

## Reproducibility framework

The repository separates original-source acquisition,
analytical input reconstruction, statistical model
reproduction, published derived evidence and
presentation infrastructure.

Different reproducibility checks support different
levels of confidence.

A reproduced summary calculation is not equivalent to
a reproduced model fit, and a reproduced model fit
is not equivalent to reconstructing the complete
raw-data-to-results pipeline.

## Recorded scientific validation

| Validation area | Recorded result |
|---|---|
| Canonical numerical reconstruction | 70/70 checks passed |
| Statistical model reconstruction | 87/87 checks passed |
| Primary bulk model benchmarks | 7/7 passed |
| Bulk upstream input reconstruction | 17/17 comparisons passed |
| Original single-cell archives | 2/2 verified |
| Archive member comparisons | 47/47 passed |
| Sparse matrix dimensions | 14/14 verified |
| Historical single-cell report consistency | 26/26 passed |
| Historical bulk replay stages | 11/11 verified |

These results were obtained at earlier validation
milestones and are documented in the corresponding
reproducibility records.

Historical checks are not represented as fresh full
model executions by this report.

## Scientific source and environment documentation

- [Acquisition instructions](../reproducibility/ACQUISITION.md)
- [Source acquisition manifest](../reproducibility/acquisition_manifest.tsv)
- [Canonical numerical reconstruction](../reproducibility/canonical/README.md)
- [Primary model reproduction](../reproducibility/models/README.md)
- [Upstream source verification](../reproducibility/upstream/README.md)
- [Reference resource status](../reproducibility/reference_resource_status.tsv)
- [Validation scope](../reproducibility/validation_scope.tsv)

## Dashboard implementation

The research dashboard provides direct access to
ten scientific modules, 53 PNG images and 71 numerical
evidence tables.

The original files are accessed through an explicit
scientific inventory containing checksums, dimensions
and table schemas.

The restricted local server passed five automated
validation tests covering published asset delivery,
source identity and private file access restrictions.

Browser-level interaction testing remains a separate task.

## Research notebooks

Ten notebooks contain 36 executed Python code cells.

Stored outputs were produced by the repository's
standard-library execution builder, and deterministic
re-execution was verified.

These notebooks reconstruct derived numerical evidence
without fitting new biological models.

## Portable execution infrastructure

The isolated host-tested bundle includes published
evidence, notebooks and the dashboard application.

It excludes raw datasets, Git history, credentials
and historical scratch directories.

Its file inventory is explicitly recorded and
verified using SHA256 checksums.

| Validation dimension | Recorded status |
|---|---|
| Isolated execution bundle | `PASS` |
| Bundle file identity | `PASS` |
| Notebook deterministic reexecution | `PASS` |
| Dashboard http tests | `PASS` |
| Private directory exclusion | `PASS` |
| Host python | `3.9.6` |
| Host platform | `Darwin` |
| Host architecture | `arm64` |
| Source commit | `a4ccc85549612648304b7d47f61428140e1832ab` |
| Bundle file count | `166` |
| Docker image build | `NOT_TESTED` |
| Docker runtime execution | `NOT_TESTED` |
| Docker base image digest | `NOT_PINNED` |
| Independent r environment installation | `NOT_TESTED` |
| Full raw data reproduction | `OUTSIDE_CONTAINER_SCOPE` |
| Browser interaction testing | `NOT_TESTED` |

## Reproduce the available infrastructure checks

From the repository root:

```bash
python3 notebooks/build_notebooks.py --check
python3 -m unittest discover -s notebooks/tests -v
python3 -m unittest discover -s dashboard/tests -v
python3 reproducibility/reproduce.py --module verify
```

Additional instructions are available in the
[dashboard](../dashboard/README.md),
[notebooks](../notebooks/README.md) and
[container infrastructure](../containers/README.md)
directories.

## Remaining limitations

Independent installation of the complete original
analytical environment has not been verified.

Complete upstream single-cell reconstruction remains
incomplete. The Docker specification has not been
executed using an actual container engine.

Some historical reference-resource releases remain
partially resolved.

## Conclusions

The repository provides extensive computational
evidence and explicit validation boundaries.

It is designed to support further reproducible
investigation without overstating the completeness
of the original analytical reconstruction.

## References and source provenance

Original studies, statistical methods and external resources
are attributed in the repository's consolidated reference
documentation.

- [Original data sources](../results/DATA_SOURCES.md)
- [Statistical and computational method references](../results/METHOD_REFERENCES.md)
- [Research bibliography](../docs/research/references.bib)
- [Research protocol](../docs/research/protocol.md)
- [Statistical analysis plan](../docs/research/statistical-analysis-plan.md)
- [Third-party notices](../THIRD_PARTY_NOTICES.md)
- [Reproducibility status](../reproducibility/REPRODUCTION_STATUS.md)
