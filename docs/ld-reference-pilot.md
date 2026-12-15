# European LD Reference Panel: Chromosome 1 Pilot

## Checkpoint: 2 December 2026

### Reference acquisition

- Source: 1000 Genomes Phase 3 v5b, GRCh37.
- Chromosome: 1.
- Original individuals: 2,504.
- European individuals: 503.
- Publisher VCF and index MD5 checksums verified.
- Initial corrupted download replaced successfully.
- Original genotype data retained locally.

### Genotype quality control

- Biallelic SNPs: 6,196,151.
- Reference allele mismatches: 0.
- Duplicate variant keys: 0.
- Genotype missingness: 0%.
- MAF >= 1% retained SNPs: 661,226.
- Individuals retained: 503.

### Independent computational validation

- Genotype calls independently compared: 8,821,111.
- Genotype dosage mismatches: 0.
- KING sample pairs compared: 126,253.
- Estimates outside tolerance of 1e-6: 0.

### Marker selection sensitivity

| Marker set | SNPs | Median kinship | Flagged pairs |
|---|---:|---:|---:|
| LD-pruned | 17537 | 0.0821872 | 41823 |
| Random common | 17537 | -0.00783956 | 1 |
| All common | 461074 | -0.00846847 | 1 |

The random control used seed 20261202.

LD-pruned markers exhibited elevated heterozygosity and
reduced opposite-homozygote counts relative to expected
genotype proportions.

Alternative marker sets substantially reduced the systematic
kinship elevation. The exact mechanism remains unresolved.

One pair exceeded the screening threshold across all three
marker sets. Genome-wide confirmation is required.

No individuals were removed.

### Scientific status

The frequency-filtered panel remains provisional.
Chromosome-specific kinship estimates do not establish
genome-wide relatedness.

Diagnostic source scripts have been preserved. They use
environment-variable paths to existing local artifacts.
A standalone integrated reference workflow is still pending.

### Local checkpoint directories

- scratch/ld-reference-chr1-qc.qNkjXy
- scratch/ld-reference-chr1-filtered.IMqLPK
- scratch/ld-kinship-investigation.mQs2DP
- scratch/ld-marker-sensitivity.cToZDi

### Next steps

1. Genome-wide relatedness confirmation.
2. Review the consistently flagged pair.
3. Complete reference panel provenance and metadata checks.
4. GWAS-reference variant harmonisation.
5. PTPN22 regional LD matrix.
6. Regional association visualisation.
7. Integrated reference workflow and reproducibility tests.

GWAS governance exceptions remain open.
LD analysis has not yet started.

## Update: 15 December 2026

Autosomal relatedness screening completed across all
22 chromosomes. No pair exceeded the 0.0884 threshold.
All 503 reference individuals retained.

The regional harmonisation and signed LD workflow passed
same-machine replay and independent correlation checks.

See [Regional LD workflow](ld-regional-workflow.md).

Genome-wide LD construction, cross-platform validation,
fine-mapping and governance review remain outstanding.
