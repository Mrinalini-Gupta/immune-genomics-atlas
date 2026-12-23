# Canonical scientific reproduction

## Validated calculations

- Original-source RA GWAS significant-record counts.
- MHC exclusion sensitivity using GRCh37 coordinates.
- Underflow-safe source probability representation.
- Exact differential abundance permutation inference.
- Benjamini-Hochberg adjustment across primary populations.
- Cross-transcriptomic gene-level Spearman correlations.
- GO Biological Process and Reactome pathway correlations.
- Atlas annotation uncertainty summaries.

## Input contracts

The input contract specifies:

- input_id
- historical_local_path
- bytes
- sha256

A portable example is provided in
[input_contract_template.tsv](input_contract_template.tsv).

The example records the original analytical input
identities and suggested relative input locations.

The original GWAS file can be acquired independently
using the repository acquisition utility.

The other five inputs are derived analytical checkpoints.
They are not independently reconstructable through
the acquisition utility at present.

The original historical checkpoint files are not included
in the public repository.

All input files must match their frozen size and SHA256.

## Execution

After supplying the required inputs under the chosen
input root, run:

    python3 reproducibility/canonical/run.py \
      --contracts reproducibility/canonical/input_contract_template.tsv \
      --input-root /path/to/verified_inputs \
      --output /path/to/new_output_directory \
      --rscript Rscript \
      --module all

Individual execution modes are gwas and statistics.

## Validation

See [validation_checks.tsv](validation_checks.tsv)
for comparisons against the historical research findings.

The original GO_BP database identifier is preserved.

Historical correlation benchmarks are rounded values
compared using an explicit numerical tolerance.

## Scientific scope and limitations

The GWAS calculation processes the original public
summary-statistics file. It does not estimate genetic
association models from individual genotype data.

Differential abundance inference is reproduced from
archived permutation distributions rather than newly
enumerated biological-sample assignments.

Transcriptomic correlations are reconstructed from
previously estimated expression effects and enrichment
scores.

Annotation uncertainty is reconstructed from aggregate
annotation counts rather than fresh cell clustering.

The isolated execution used explicitly supplied
historical inputs and the existing software environment.

Complete raw-data-to-results reproducibility and
independent environment installation are not established.

This is computational reproduction of selected findings,
not independent biological replication.
