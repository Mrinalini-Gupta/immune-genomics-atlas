# IGA-DATA-001

## Publisher metadata checksum discrepancy

**Status:** Open

**Dataset:** GCST90132223

**Identified:** 2 December 2026

## Observed discrepancy

The publisher's MD5 checksum for the metadata YAML
does not match the metadata currently downloaded.

- Expected MD5: 8c12725af37f63296c5742a84238bb97
- Observed MD5: 6c548e06b54c83eb5a460d2e9bedca59

Two separate downloads produced byte-identical metadata
and checksum files.

The exact cause of the discrepancy is unconfirmed.

## Verified evidence

The scientific GWAS data matches the publisher's MD5:

    6150b0bc3448467e9112a39cfea16616

The complete compressed file passed gzip integrity checks.

The YAML parsed successfully and contained consistent
study identity, ancestry, sample size, genome assembly
and embedded scientific file checksum fields.

The initial 1,000-variant inspection reported no
invalid rows under the preliminary schema checks.

## Project decision

Permit local technical quality control of the verified
scientific dataset.

Do not classify the metadata checksum as verified.

Preserve original publisher files and repeat-download
evidence without modification.

Hold raw data redistribution and commercial use
pending dataset-specific terms confirmation.

## Closure criteria

Obtain provider confirmation of the metadata discrepancy
or an updated metadata and checksum combination that
passes verification.

Provider contact remains pending.

## References

- https://www.ebi.ac.uk/gwas/studies/GCST90132223
- https://doi.org/10.1038/s41588-022-01213-w
- https://www.ebi.ac.uk/gwas/docs/faq/

## Local evidence

    scratch/gwas-metadata-review.KOFwFS/
    data/raw/gwas/ishigaki_2022/GCST90132223/

These directories are excluded from version control.
