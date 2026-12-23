# ImmuneGenomics Atlas


<!-- IGA-LIVE-DASHBOARD -->

[![Launch Interactive Dashboard](https://img.shields.io/badge/Launch-Interactive%20Dashboard-176d70?style=for-the-badge&logo=github)](https://mrinalini-gupta.github.io/immune-genomics-atlas/)

**[Explore the live scientific research dashboard](https://mrinalini-gupta.github.io/immune-genomics-atlas/)**

Browse scientific figures, numerical evidence, interactive charts
and research documentation without installing any software.

[Scientific reports](reports/README.md) ·
[Executed notebooks](notebooks/README.md) ·
[Reproducibility](reproducibility/README.md)


<!-- IGA-INFRASTRUCTURE-NAVIGATION -->

## Explore the research

| Research resource | Description |
|---|---|
| [Scientific results](results/README.md) | Ten analytical modules, 52 scientific PNG figures and 71 numerical tables |
| [Integrated reports](reports/README.md) | Eight research reports with embedded figures and executed numerical evidence |
| [Interactive dashboard](dashboard/README.md) | Searchable tables, original figures and interactive scientific charts |
| [Executed notebooks](notebooks/README.md) | Ten notebooks containing 36 executed computational cells |
| [Portable execution](containers/README.md) | Controlled, checksum-verified execution bundle and Docker specification |
| [Reproducibility](reproducibility/README.md) | Original-source verification and statistical reproduction evidence |
| [Benchmarks](benchmarks/README.md) | Computational and statistical benchmark records |
| [Automated workflows](.github/workflows/README.md) | Continuous integration and optional dashboard deployment |

### Launch the research dashboard locally

```bash
python3 dashboard/serve.py --port 8765
```

Open <http://127.0.0.1:8765/dashboard/>.

The dashboard uses the original published PNG images and numerical
tables. It does not require additional Python or JavaScript packages.

### Read the integrated scientific investigation

Start with the [integrated scientific results](reports/01_integrated_scientific_results.md)
and the [research limitations](reports/08_research_limitations.md).

### Execution and validation scope

The dashboard, executed notebooks, generated reports and isolated
host execution bundle have passed their local validation suites.

GitHub Actions provides additional cross-platform checks.
Docker execution and hosted deployment must be verified from
actual workflow results.

These infrastructure components do not constitute a new
biological analysis or independent replication.

<!-- IGA-INFRASTRUCTURE-NAVIGATION-END -->


**Integrative computational genomics and statistical investigation of inflammatory arthritis**

An exploratory research project integrating bulk RNA sequencing,
synovial single-cell transcriptomics, genome-wide association
statistics and regulatory genomic evidence.

The project combines reproducible computational workflows with
biological-sample statistical inference, numerical validation,
functional enrichment and candidate-ranking sensitivity analysis.

[Explore the research results](results/README.md)

## Scientific results and reproducibility

The Immune Genomics Atlas is an exploratory computational
investigation of inflammatory arthritis integrating bulk
transcriptomics, single-cell expression, statistical genetics,
pathway analysis and candidate prioritisation.

### Explore the research

| Research component | Results and scientific interpretation |
|---|---|
| Bulk transcriptomics | [Results](results/bulk_transcriptomics/README.md) |
| Single-cell atlas | [Results](results/single_cell_atlas/README.md) |
| Differential abundance | [Results](results/differential_abundance/README.md) |
| Pseudobulk expression | [Results](results/pseudobulk_expression/README.md) |
| Functional enrichment | [Results](results/functional_enrichment/README.md) |
| Cross-transcriptomic integration | [Results](results/cross_transcriptomic_integration/README.md) |
| Statistical genetics | [Results](results/statistical_genetics/README.md) |
| Regulatory genomics | [Results](results/regulatory_genomics/README.md) |
| Candidate prioritisation | [Results](results/candidate_prioritisation/README.md) |
| Statistical validation | [Results](results/statistical_validation/README.md) |

### Reproduce and evaluate the analyses

- [Complete results index](results/README.md)
- [Analysis guide](results/ANALYSIS_GUIDE.md)
- [Reproduction workflows](reproducibility/README.md)
- [Scientific reproduction status](reproducibility/REPRODUCTION_STATUS.md)
- [Primary bulk model refitting](reproducibility/models/README.md)
- [Original-source reconstruction](reproducibility/upstream/README.md)
- [Data sources](results/DATA_SOURCES.md)
- [Method references](results/METHOD_REFERENCES.md)
- [Third-party resource notices](THIRD_PARTY_NOTICES.md)

The results describe exploratory statistical associations.
They do not establish independent biological replication,
clinically validated biomarkers or therapeutic efficacy.

Complete original-read reconstruction, fresh full single-cell
preprocessing replay and independent environment installation
remain outside the established reproduction scope.


## Research objectives

1. Characterise inflammatory arthritis-associated expression differences.
2. Investigate synovial cell-population heterogeneity and annotation uncertainty.
3. Evaluate biological-sample abundance and pseudobulk expression evidence.
4. Integrate functional pathway, genetic and regulatory genomic context.
5. Assess the statistical and computational robustness of exploratory findings.

## Research architecture

![Research architecture](results/overview/research_architecture.png)

[Vector architecture figure](results/overview/research_architecture.png)

## Principal findings

| Research component | Result |
|---|---:|
| Bulk transcriptomic features tested | 20,177 |
| Reproduced historical edgeR discoveries | 14,885 |
| Shared directional formal twofold minimum-effect features | 1,744 |
| Exploratory synovial candidate cell profiles | 190,846 |
| Primary pseudobulk lineage-gene tests | 31,456 |
| Native significant synovial pathway records | 1,274 |
| Representative pathways after redundancy reduction | 657 |
| Source-wide autosomal GWAS association records | 13,297,690 |
| Direction-robust regulatory signatures | 495 |
| Exploratory candidate genes | 458 |
| Genes retaining top-25 membership across all nine ablation scenarios | 2 |
| Validated therapeutic targets established | 0 |

## Scientific results

### Bulk transcriptomics

The primary age- and sex-adjusted analysis compares
140 rheumatoid arthritis (RA) samples with 25 healthy controls.

Complementary minimum-effect testing with DESeq2 and limma
identifies 1,744 shared directional features supported
at an absolute log2 fold-change threshold of one.

![Bulk minimum-effect inference](results/bulk_transcriptomics/figures/H02_Bulk_directional_consensus.png)

[Full bulk transcriptomic results](results/bulk_transcriptomics/README.md)

### Synovial single-cell atlas

Exploratory annotation and embedding analyses retain
uncertainty in the assignment of cellular identities.

![Synovial cell populations](results/single_cell_atlas/figures/UMAP_provisional_cell_types.png)

[Single-cell atlas results](results/single_cell_atlas/README.md)

### Biological-sample statistical inference

Differential abundance and pseudobulk expression analyses
use biological samples rather than individual cells as
independent statistical units.

No primary differential-abundance population comparison
achieves BH FDR below 0.05.

![Abundance effects](results/differential_abundance/figures/A01_Differential_abundance_effects.png)

[Abundance analysis](results/differential_abundance/README.md) |
[Pseudobulk expression](results/pseudobulk_expression/README.md)

### Functional integration

Matched pathway enrichment scores exhibit descriptively
higher cross-study correlations than individual gene effects.

The bulk RA-versus-healthy and synovial RA-versus-PsA
contrasts remain biologically distinct.

![Cross-study pathways](results/cross_transcriptomic_integration/figures/C02_Cross_study_pathway_concordance.png)

[Functional enrichment](results/functional_enrichment/README.md) |
[Cross-transcriptomic integration](results/cross_transcriptomic_integration/README.md)

### Statistical genetics

Stable log-scale probability representation preserves
extreme GWAS association evidence.

The broad MHC region accounts for approximately
88.8% of genome-wide significant reported association
records in the source-wide analysis.

![RA Manhattan plot](results/statistical_genetics/figures/I09_Manhattan_central_range.png)

The central-range display is a visual zoom.
Full-scale figures preserve the extreme associations.

[Full statistical genetics results](results/statistical_genetics/README.md)

### Regulatory genomics and candidate prioritisation

Regulatory signature direction consistency and genomic
context provide exploratory evidence for candidate review.

Active evidence-layer ablation evaluates the sensitivity
of a fixed universe of 458 unique candidate genes.

![Candidate sensitivity](results/candidate_prioritisation/figures/I11_Active_ablation_top25_Jaccard.png)

[Regulatory genomics](results/regulatory_genomics/README.md) |
[Candidate prioritisation](results/candidate_prioritisation/README.md)

## Statistical integrity

The project includes:

- Biological-sample inference.
- Multiple-testing correction.
- Formal minimum-effect hypothesis testing.
- Complementary statistical model comparison.
- Exact permutation inference.
- Leave-one-sample-out sensitivity analysis.
- Stable GWAS probability representation.
- Source checksum verification.
- Evidence-layer ablation.

[Statistical and numerical validation](results/statistical_validation/README.md)

## Repository organisation

| Directory | Purpose |
|---|---|
| `results/` | Scientific figures, results narratives and numerical evidence |
| `docs/` | Research protocol, governance and methodological documentation |
| `workflows/` | Computational workflow implementations |
| `src/` | Analytical source code |
| `environments/` | Computational environment specifications |
| `tests/` | Repository and workflow validation |

## Computational methods

R, Bioconductor, Python, Nextflow, Snakemake,
statistical genomics, RNA-seq processing,
single-cell analysis and integrative bioinformatics.

## Reproducibility

The project preserves analytical source code,
environment specifications, numerical validation
and frozen research checkpoints.

Reproduction from saved analytical checkpoints is
distinct from independent end-to-end reconstruction
from original raw data.

## Interpretation and limitations

The findings are exploratory and method-dependent.

The studies involve distinct cohorts and disease contrasts.
Small biological-sample counts, residual confounding,
pathway overlap and sparse genetic context limit interpretation.

Candidate ranking scores are research-review heuristics,
not probabilities of therapeutic validity.

No causal disease effects, independent biological validation
or therapeutic efficacy have been established.

## Data availability and references

Data access and redistribution conditions are documented
separately from the software licence.

This local publication candidate requires final verification
of source attribution, redistribution permissions and
checkpoint-dependent analytical code.

## Citation

See [CITATION.cff](CITATION.cff) in the original repository.

## Licence

See [LICENSE](LICENSE) for software licensing terms.
Third-party datasets and reference resources retain
their applicable conditions.


## Research sources and reproducibility

- [Data sources and references](results/DATA_SOURCES.md)
- [Reproducibility and analytical requirements](results/REPRODUCIBILITY.md)

## Scientific references and publication review

- [Research bibliography](docs/research/references.bib)
- [Scientific publication review](results/PUBLICATION_REVIEW.md)

## Statistical methods and analysis guide

- [Methodological references](results/METHOD_REFERENCES.md)
- [Authoritative analytical source](results/ANALYSIS_GUIDE.md)

## Portable scientific reproduction

Selected atlas and TMEM196 outputs can be regenerated from checksum-verified aggregate research inputs without historical scratch checkpoints.

- [Portable reproduction instructions](reproducibility/README.md)
- [Validated reproduction scope](reproducibility/validation_scope.tsv)

This does not establish full raw-data-to-results reproducibility.
