# Regional LD Workflow

## Scientific scope

A dataset-specific, local technical pilot integrating
GRCh37 rheumatoid arthritis GWAS summary statistics
with the 1000 Genomes Phase 3 European reference panel.

## Relatedness screening

- All 22 autosomes processed.
- 503 European reference individuals.
- 6,042,565 common SNPs used for KING estimation.
- 126,253 sample pairs evaluated.
- Screening threshold: 0.0884.
- No pairs exceeded the autosomal threshold.
- No individuals automatically excluded.

This does not establish that every individual is unrelated.

## Regional LD methodology

1. Exact chromosome-position-REF-ALT matching.
2. Reference minor allele frequency at least 1%.
3. Conservative exclusion of palindromic SNPs.
4. ALT-effect allele alignment.
5. Unphased ALT dosage Pearson correlations.
6. Signed LD matrix and regional diagnostic figures.

The LD matrix is singular when the number of variants
exceeds the number of independent centred sample vectors.

No causal variants or therapeutic targets have been inferred.

## Reproduction

The regional runner accepts six explicit paths:

```bash
bash scripts/bash/run_regional_ld_pilot.sh \
    GWAS SOURCE FILTERED KING RAW OUTPUT
```

Inputs are the validated standardised GWAS, preliminary
reference QC directory, filtered reference directory,
autosomal relatedness directory, raw reference metadata
directory and a fresh output directory.

The runner checks input hashes and sample membership before
performing harmonisation, genotype extraction, dosage
validation and LD computation.

## Validation status

The regional workflow passed a fresh same-machine replay,
including exact comparison of selected tabular outputs,
identical genotype matrices and numerical LD comparisons.

Independent Pearson correlation checks also passed.

The autosomal relatedness acquisition and aggregation
driver has been preserved separately at:

src/python/genetics/run_genomewide_relatedness.py

It uses IGA_ROOT and IGA_WORK environment variables and
requires the earlier chromosome 1 checkpoint directories.

The complete reference acquisition workflow has not yet
been independently replayed from raw inputs in a new
environment.

## Limitations

- Dataset-specific implementation.
- Native macOS R environment.
- External reference LD rather than in-sample LD.
- GWAS allele frequencies and per-variant sample sizes absent.
- Rare and ambiguous variants excluded from primary LD.
- Cross-platform execution not validated.
- Fine-mapping readiness checks remain pending.
- Original GWAS governance exceptions remain open.

Raw genotype data, individual-level outputs, association
tables, matrices and scientific figures remain local.

This is technical validation, not biological replication.
