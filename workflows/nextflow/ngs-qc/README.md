# Modular NGS Quality Control Pipeline

## Purpose

Demonstrate reproducible sequencing quality assessment
using modular Nextflow DSL2 processes.

## Components

- Python synthetic FASTQ fixture generator
- FastQC per-sample quality-control module
- MultiQC aggregate reporting module
- Python regression validation
- Nextflow execution trace

## Software

- Nextflow 26.04.6
- FastQC 0.12.1
- MultiQC 1.35
- OpenJDK 21

## Environment setup

    conda env create -f environments/core.yml
    conda env create -f environments/ngs.yml

## Execute the synthetic pipeline

From the repository root:

    make qc-smoke

## Expected results

| Sample | Reads | Read length | Per-base quality |
|---|---:|---:|---|
| high_quality | 500 | 75 | PASS |
| degraded_quality | 500 | 75 | FAIL |

The degraded sample is an intentional negative control.

## FASTQ encoding regression test

An earlier synthetic high-quality fixture used only
ASCII I characters to represent Phred+33 Q40 bases.

FastQC inferred Illumina 1.5 encoding, interpreting
those characters as lower quality scores.

The corrected fixture introduces one Q20 base,
allowing Phred+33 encoding to be detected.

The original failed experiment was retained locally.

The regression validator checks encoding, sample
counts, sequence length and expected module status.

This correction applies to synthetic test data only.
Real sequencing quality scores must not be altered
simply to obtain a passing QC result.

## Outputs

All generated files are stored in a unique ignored
scratch directory:

- FastQC HTML and ZIP reports
- MultiQC HTML report and supporting data
- QC validation summary
- Nextflow execution trace
- Workflow logs and task work directories

## Limitations

This is a synthetic single-end sequencing QC test.

General input metadata validation, paired-end reads,
adapter trimming, alignment and quantification
will be implemented separately.

The workflow uses named local Conda environments.
Containerised execution and Linux portability
remain to be validated.

No patient-derived data have been analysed.
