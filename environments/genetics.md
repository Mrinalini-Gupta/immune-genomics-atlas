# Genomic Command-Line Environment

## Purpose

The iga-genetics environment supports variant processing,
alignment manipulation, genomic interval analysis,
genotype quality control and future statistical genetics
workflows for ImmuneGenomics Atlas.

## Validated packages

| Package | Version |
|---|---|
| Python | 3.12.16 |
| SAMtools | 1.25 |
| BCFtools | 1.25 |
| HTSlib | 1.25 |
| BEDTools | 2.31.1 |
| PLINK 2 | 2.0.0b1.post4 |

## Environment creation

From the repository root:

    conda env create -f environments/genetics.yml

The YAML records direct dependency versions.

## Exact Apple Silicon environment

The explicit osx-arm64 lockfile records resolved Conda
package builds, public download URLs and MD5 checksums.

To reconstruct it under a new environment name:

    conda create --name iga-genetics-restored --file environments/locks/genetics-osx-arm64.lock.txt

The explicit lockfile is platform-specific.

## Functional validation

Run:

    make genetics-smoke

The smoke test generates entirely synthetic genomic data.

Validated operations:

- SAM-to-BAM conversion.
- BAM sorting, indexing and integrity checking.
- Mapped and unmapped read counting.
- BGZF compression and TABIX indexing.
- Indexed VCF region retrieval.
- BCFtools quality filtering.
- Conversion of VCF positions to BED coordinates.
- BEDTools genomic interval intersection.
- PLINK 2 PGEN genotype conversion.
- Independent allele-count verification.

## Expected results

| Validation | Expected result |
|---|---|
| Total sequencing reads | 2 |
| Mapped reads | 1 |
| Unmapped reads | 1 |
| Input variants | 3 |
| Retained variants | 2 |
| Regulatory overlaps | 1 |
| Diploid genotype samples | 4 |

| Variant | Reference | Alternative | ALT count | Total alleles | ALT frequency |
|---|---|---|---:|---:|---:|
| sim001 | A | G | 3 | 8 | 0.375 |
| sim002 | C | T | 4 | 8 | 0.500 |

Two separate executions reproduced identical synthetic
inputs, variant filtering results, interval intersections
and allele-count outputs.

## Resource constraints

PLINK smoke tests use at most two compute threads
and request a 1024 MiB main workspace.

## Limitations

The smoke test uses a small synthetic dataset.

It does not validate genome-wide association testing,
ancestry inference, linkage disequilibrium estimation,
variant normalisation against a reference genome,
imputation or statistical fine-mapping.

The explicit Conda lockfile has been generated and
structurally validated but has not yet been restored
into a separate environment.

Linux and HPC execution remain unverified.

No human genotype or patient phenotype data are used.

All runtime data and logs remain under scratch/.
