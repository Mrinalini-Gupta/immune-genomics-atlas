# Rheumatoid arthritis GWAS pilot

## Purpose

A reproducible technical processing workflow for European-ancestry
rheumatoid arthritis GWAS summary statistics from Ishigaki et al.
(Nature Genetics, 2022).

- Accession: GCST90132223
- DOI: 10.1038/s41588-022-01213-w
- Genome assembly: GRCh37
- Analysis scope: autosomal SNP pilot

## Workflow

1. Streaming structural and statistical field audit.
2. Disk-backed variant identity and coordinate audit.
3. Rounding-aware Wald consistency diagnostic.
4. Indexed human reference sequence verification.
5. Conservative SNP-only standardisation.
6. BGZIP compression and tabix indexing.
7. Manhattan, QQ and chromosome coverage diagnostics.
8. Exact-decimal association extraction.
9. MHC-excluded sensitivity analysis.

## Computational environments

The workflow uses the iga-genetics Conda environment and the
native R environment recorded under environments/r.

The existing Apple Silicon environment lockfiles are required
for the currently tested platform.

## Run synthetic tests

    bash scripts/bash/run_gwas_pilot.sh --self-test

## Replay the complete workflow

    bash scripts/bash/run_gwas_pilot.sh \
        /absolute/path/to/raw_gwas.tsv.gz \
        /absolute/path/to/hg19.fa \
        /absolute/path/to/hg19.chrom.sizes \
        /absolute/path/to/hg38.chrom.sizes

The reference FASTA must have a matching SAMtools FASTA index
and its original verified hg19.fa.gz archive.

This is a dataset-specific pilot runner. Expected input hashes,
record counts and selected output statistics are checked against
the validated local experiment.

The individual processing modules and integrated runner passed
real-data execution on Apple Silicon. A fresh same-machine
end-to-end replay was completed on 2 December 2026.

## Scientific decisions

- Original decimal p-values are preserved.
- Genome-wide significance uses p < 5e-8.
- Extended MHC exclusion uses chr6:25-35 Mb, inclusive, GRCh37.
- Palindromic SNPs are retained for within-study diagnostics.
- Indels and multi-base substitutions are deferred.
- Invalid allele records are quarantined.
- Conflicting repeated allele identities are not silently merged.
- Missing frequency and sample-size fields are not imputed.
- Significant SNPs must not be interpreted as independent loci.

## Limitations

The workflow does not perform full indel normalisation,
cross-dataset allele harmonisation, LD clumping, fine-mapping
or causal gene assignment.

The Manhattan plot uses a reproducible 1% background sample
alongside threshold-crossing SNPs. Some chromosome labels
require improved spacing. Zoomed plots clip stronger signals.

The genomic inflation factor cannot independently distinguish
polygenicity from population structure or other confounding.

The workflow reprocesses published associations and does not
constitute an independent genetic replication study.

## Data governance

Original and derived variant-level data, reference sequences,
local figures and generated outputs remain outside Git.

The metadata checksum exception IGA-DATA-001 remains open.
Dataset-specific licence confirmation remains outstanding.

The current experiment is restricted to local technical
diagnostics. The software licence does not grant rights
to redistribute the original research data.

## References

- https://doi.org/10.1038/s41588-022-01213-w
- https://www.ebi.ac.uk/gwas/studies/GCST90132223
- https://www.ebi.ac.uk/gwas/docs/faq/
- https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/


## Integrated reproducibility validation

- Date: 2 December 2026
- Tested source commit: 958c313
- Platform: macOS Apple Silicon
- Wall-clock runtime: 7 minutes 20.643 seconds
- Original records: 13,297,690
- Retained unique SNPs: 11,840,928
- Significant SNPs: 31,944
- Significant MHC SNPs: 28,526
- Significant non-MHC SNPs: 3,418
- Genomic inflation factor: 1.13398352948459
- MHC-excluded inflation factor: 1.12174100335334
- All seven diagnostic figures regenerated.
- Compressed SNP data, index and selected association tables
  verified byte-identical to the initial execution.

This establishes same-machine end-to-end reproducibility,
not independent biological replication or cross-platform
validation.

The metadata checksum and dataset-specific licence
exceptions remain open.
