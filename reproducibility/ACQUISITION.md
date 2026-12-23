# Original research input acquisition

## Original RA GWAS source

Accession: GCST90132223.

The original GRCh37 source filename, expected compressed
file size and SHA256 checksum are recorded in
[acquisition_manifest.tsv](acquisition_manifest.tsv).

The checksum identifies the locally recovered research
input, not every file distributed under the same accession.

## List available acquisition contracts

    python3 reproducibility/acquire.py list

## Verify an existing original input

    python3 reproducibility/acquire.py verify \
      --input-id GWAS_RAW \
      --file /path/to/GCST90132223_buildGRCh37.tsv.gz

## Download the frozen source input

Review the original study attribution and source usage
conditions before executing the download command.

    python3 reproducibility/acquire.py download \
      --input-id GWAS_RAW \
      --output data/raw/gwas/GCST90132223 \
      --accept-source-terms

The downloader rejects files whose size or SHA256 checksum
differs from the frozen research input.

If the source file has changed upstream, do not silently
replace the expected checksum.

The local validation test used an existing source file.
A fresh network download has not yet been validated.

## GEO sources

The primary GEO accession records are:

- GSE89408: bulk synovial RNA sequencing.
- GSE200815: RA and PsA synovial single-cell data.
- GSE246416: selected healthy-control captures.

Exact acquisition-file identities and transformation
dependencies remain under historical source review.

See the [dataset manifest](../data/manifests/datasets.yaml).

## Derived analytical checkpoints

Historical model objects, sample-level pseudobulk matrices,
annotation records and candidate evidence are not equivalent
to original public dataset downloads.

Their identities and dependencies must be reconciled
separately before claiming independent reconstruction.

Private sample-level inputs and complete local checkpoints
are excluded from the public Git release.

## Source conditions

This acquisition implementation does not establish the
redistribution eligibility of derived research outputs.

Original investigators and applicable source conditions
must be acknowledged independently of the software licence.
