# Statistical Analysis Plan

Version: 0.1.0

Status: Provisional; subject to dataset and metadata audit.

## 1. Statistical principles

- Report effect estimates and uncertainty.
- Apply appropriate multiple-testing correction.
- Document model assumptions and diagnostic results.
- Distinguish statistical significance from biological relevance.
- Record exclusions and missing-data handling.
- Maintain reproducible random seeds and software versions.

## 2. GWAS summary statistics

### Primary analysis

- Verify genome assembly and coordinate conventions.
- Validate effect and non-effect alleles.
- Identify missing and duplicated variants.
- Inspect effect sizes, standard errors and p-values.
- Generate Manhattan and QQ plots.
- Characterise previously reported association loci.

### Statistical threshold

The conventional genome-wide significance threshold
will be p < 5e-8.

This threshold is not a substitute for independent replication.

### Individual-level genotype demonstration

Where permitted reference genotypes are available:

- Assess genotype missingness.
- Assess minor allele frequency.
- Evaluate Hardy-Weinberg equilibrium where appropriate.
- Conduct LD pruning.
- Perform genotype principal component analysis.
- Demonstrate association modelling using simulated phenotypes.

Simulated phenotypes must be explicitly labelled.

Reference genotypes without RA phenotypes will not be used
to claim real rheumatoid arthritis GWAS results.

## 3. Fine-mapping

- Select predefined association regions.
- Use genome-build-compatible and ancestry-matched LD.
- Investigate candidate variants using SuSiE or equivalent methods.
- Report posterior inclusion probabilities.
- Construct nominal 95% credible sets where supported.
- Assess sensitivity to LD reference and model assumptions.

The extended MHC region will initially be excluded from
standard fine-mapping analyses because of its complex LD.
It will be considered separately.

## 4. Molecular QTL integration

- Select biologically relevant tissues and cell types.
- Harmonise variant coordinates and alleles.
- Match stable gene identifiers.
- Document molecular QTL sample sizes.
- Record tissue, cell type and ancestry information.

## 5. Colocalisation

- Evaluate shared genetic signals between GWAS and eQTL data.
- Report all relevant posterior hypotheses.
- Use PP.H4 >= 0.80 as a provisional evidence threshold.
- Assess prior sensitivity.
- Investigate multiple causal signals when appropriate.

High colocalisation probability supports a shared genetic
signal under model assumptions. It does not independently
establish gene-expression mediation.

## 6. Mendelian randomisation

- Select suitable cis genetic instruments.
- Assess instrument strength.
- Harmonise exposure and outcome alleles.
- Account for LD among correlated instruments.
- Use the Wald ratio for suitable single-instrument analyses.
- Use appropriate multi-instrument estimators where feasible.
- Assess sensitivity to horizontal pleiotropy where identifiable.
- Investigate sample overlap and weak-instrument bias.
- Apply multiple-testing correction.

Causal interpretations require relevance, independence
and exclusion restriction assumptions.

## 7. Polygenic risk scoring

- Obtain permitted published scoring weights.
- Harmonise genotypes and effect alleles.
- Calculate individual-level scores on reference genotypes.
- Assess computational reproducibility.
- Explore score distributions across ancestry groups.

Clinical prediction, discrimination and calibration will
only be assessed if suitable phenotype data are available.

## 8. Bulk RNA sequencing

### Quality control

- Validate sample identifiers and count matrices.
- Investigate library size and expression distributions.
- Examine sample-level PCA.
- Identify documented technical factors.
- Predefine exclusion criteria.

### Primary comparison

Rheumatoid arthritis versus eligible healthy controls,
subject to verified metadata and adequate sample sizes.

Early and established RA may be examined separately
in secondary analyses where supported.

### Statistical model

Use negative binomial generalised linear models
through DESeq2 or edgeR.

Include relevant available covariates where identifiable
and scientifically justified.

Primary significance threshold: Benjamini-Hochberg
false discovery rate below 0.05.

Report fold changes and associated uncertainty.

### Sensitivity analyses

- Alternative normalisation approaches
- Alternative differential expression packages
- Influence of outlying samples
- Available demographic and technical covariates
- Disease-stage-specific comparisons

## 9. Single-cell RNA sequencing

- Assess donor and cell metadata.
- Evaluate cell-level quality metrics.
- Detect potential doublets where appropriate.
- Normalise expression and identify variable features.
- Investigate dimensionality reduction and clustering.
- Annotate cell types using marker genes and reference resources.
- Assess donor-specific variation and batch effects.
- Conduct donor-level pseudobulk analyses when supported.

Donors, rather than individual cells, will serve as the
biological replicates for donor-level disease comparisons.

Disease-versus-control analyses will only be performed
where appropriate independent comparator donors exist.

## 10. Functional enrichment

- Gene Ontology
- Reactome pathways
- Ranked gene set enrichment analysis
- Functional variant annotation

Define appropriate background gene sets.

Apply multiple-testing correction to enrichment results.

## 11. Multi-omics integration

Create a structured gene-level evidence table containing:

- Genetic association evidence
- Fine-mapping evidence
- Colocalisation probabilities
- MR effect estimates
- Bulk expression results
- Cell-type-specific expression
- Functional annotation
- Data coverage and missingness

Avoid treating missing evidence as evidence against a gene.

Account for dependence and potential double-counting
between related evidence sources.

Compare alternative prioritisation approaches and assess
sensitivity to evidence weighting.

## 12. Validation framework

### Scientific validation

- Reproduce selected published association signals.
- Compare findings across available data sources.
- Assess sensitivity to analytical assumptions.
- Evaluate candidate rankings against independently
  defined established therapeutic targets.

Avoid using the same target annotations both to construct
and independently validate a ranking.

### Computational validation

- Unit tests
- Integration tests
- Regression tests
- Reproducible execution
- Software version tracking
- Runtime and peak memory profiling

## 13. Amendments

All changes to this analysis plan will be recorded in Git.

The analysis plan will be revised following data inspection,
before formal hypothesis testing where possible.

Exploratory findings will be identified explicitly.
