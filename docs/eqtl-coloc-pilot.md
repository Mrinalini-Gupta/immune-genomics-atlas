# eQTL and Bayesian Colocalisation Pilot

## Data sources

- Ishigaki et al. rheumatoid arthritis GWAS, GCST90132223.
- EMBL-EBI eQTL Catalogue Release 8.
- BLUEPRINT study QTS000002.
- Monocytes QTD000021, n = 191.
- Neutrophils QTD000026, n = 196.
- CD4-positive T cells QTD000031, n = 167.
- 1000 Genomes Phase 3 European LD reference.

## Technical pilot results

- Initial association records: 167943.
- Unique regional associations: 153620.
- Additional rsID annotation rows: 14323.
- Conflicting duplicate groups: zero.
- Gene-cell contexts: 74.
- Expanded associations: 482082.
- Provider variant-count agreement: 74 of 74.
- Distinct expanded variants: 16342.
- Exactly harmonised variants: 10724.
- Harmonised associations: 310825.
- Matched associations represented in chr1 reference: 299023.

Reciprocal genome conversion, reference-allele checks and
conservative exact SNP matching were applied.

No automatic allele flips were performed.

## Synthetic colocalisation

The independent Python approximate Bayes factor implementation
was tested against exhaustive enumeration and coloc 5.2.3.

Six deterministic synthetic scenarios and seven shared-effect
prior settings were evaluated.

There were 210 hypothesis probability comparisons and 3360
conditional SNP probability comparisons.

All comparisons satisfied the absolute numerical tolerance
of 1e-8.

The high-LD stress test produced high posterior support for
H4 despite two distinct simulated causal variants. This
demonstrates a limitation of causal discrimination, rather
than an implementation error.

## Workflow automation

The dedicated Snakemake workflow is:

    workflows/snakemake/coloc/Snakefile

It executes synthetic Python validation, conditional SNP
probability generation, official R comparison and final
validation as dependent rules.

The local execution, DAG and incremental execution were tested.

The workflow requires existing compatible Python and R runtimes
and a materialised library matching environments/r-coloc/renv.lock.

## Scope and limitations

The eQTL pilot acquisition and harmonisation scripts are preserved
under src/python/genetics/eqtl_pilot.

Some retain pilot-specific local checkpoint paths and require
parameterisation before portable end-to-end execution.

The new Snakemake workflow orchestrates synthetic colocalisation,
not the entire real-data genetics pipeline.

Independent lockfile restoration and cross-platform validation
remain outstanding.

Expanded LD reference membership was assessed, but an expanded
LD matrix was not constructed.

IGA-DATA-001 remains open. Real-data colocalisation and real-data
Bayesian fine-mapping remain on hold.

No therapeutic target claims are made.

## References

- Giambartolomei et al. (2014).
  Bayesian test for colocalisation between pairs of genetic
  association studies using summary statistics.
  DOI: 10.1371/journal.pgen.1004383.
- Ishigaki et al. (2022).
  Multi-ancestry genome-wide association analyses identify
  novel genetic mechanisms in rheumatoid arthritis.
  DOI: 10.1038/s41588-022-01213-w.
- eQTL Catalogue: https://www.ebi.ac.uk/eqtl/
- coloc: https://cran.r-project.org/package=coloc
