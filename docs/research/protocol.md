# ImmuneGenomics Atlas — Scientific Research Protocol

## Protocol metadata

- Author: Mrinalini Gupta
- Version: 0.1.0
- Date: 2026-12-01
- Status: Prospective development protocol
- Study design: Secondary analysis of existing research datasets
- Disease: Rheumatoid arthritis
- Species: Homo sapiens

## 1. Background

Rheumatoid arthritis is a complex autoimmune disease characterised
by chronic inflammation, synovial pathology and interactions
between genetic susceptibility and environmental factors.

Genome-wide association studies have identified numerous
disease-associated loci. However, identifying an associated
variant does not necessarily establish its causal mechanism,
target gene or relevant cellular context.

Integration of genetic, regulatory and transcriptomic evidence
may improve the interpretation of disease-associated loci.

## 2. Primary research question

Can integration of genetic association, gene regulation and
cell-type-specific transcriptional evidence improve the
prioritisation of candidate therapeutic targets for
rheumatoid arthritis?

## 3. Research objectives

### O01 — Genetic architecture

Characterise disease-associated variants and loci using
published rheumatoid arthritis GWAS summary statistics.

### O02 — Variant-to-gene mapping

Investigate potential causal variants and candidate genes
using linkage disequilibrium, statistical fine-mapping,
functional annotation and molecular QTL evidence.

### O03 — Causal inference

Investigate genetically predicted gene expression in relation
to rheumatoid arthritis susceptibility using appropriate
Mendelian randomisation methods.

### O04 — Bulk transcriptomics

Characterise disease-associated transcriptional changes
in synovial tissue.

### O05 — Single-cell transcriptomics

Investigate immune and stromal cell populations and the
cellular specificity of candidate gene expression.

### O06 — Multi-omics integration

Combine complementary genetic, regulatory, transcriptional
and functional evidence into transparent gene-level profiles.

### O07 — Target prioritisation

Evaluate whether integrated evidence improves candidate
target ranking relative to simpler baseline approaches.

### O08 — Bioinformatics engineering

Develop tested, modular and reproducible workflows for
local, containerised and scalable computational execution.

## 4. Research hypotheses

### H01

Disease-associated genetic loci implicate specific biological
pathways related to immune function and synovial pathology.

### H02

A subset of disease-associated loci shares genetic association
signals with gene expression quantitative trait loci.

### H03

Genetically predicted expression of selected genes is associated
with rheumatoid arthritis risk under the assumptions of
Mendelian randomisation.

### H04

Synovial gene expression differs between rheumatoid arthritis
and eligible comparator groups.

### H05

Candidate genes exhibit expression patterns that are specific
to particular immune or stromal cell populations.

### H06

Multi-omics evidence integration improves candidate target
prioritisation relative to individual evidence sources.

## 5. Planned data sources

### DS01 — Rheumatoid arthritis GWAS

- Study: Ishigaki et al., 2022
- Published population: 276,020 individuals
- Ancestry groups: Five
- Data type: GWAS summary statistics
- DOI: 10.1038/s41588-022-01213-w
- Source: https://github.com/immunogenomics/RA_GWAS

### DS02 — Bulk synovial transcriptomics

- Accession: GSE89408
- Published sample count: 218
- Data type: Bulk RNA sequencing
- Source: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE89408

### DS03 — Synovial single-cell atlas

- Study: Zhang et al., 2023
- Published donor count: 79
- Published cell count: 314,011
- Data type: Single-cell transcriptomics and surface protein data
- DOI: 10.1038/s41586-023-06708-y

### DS04 — Molecular QTL data

- Resource: EMBL-EBI eQTL Catalogue
- Data type: Gene expression and splicing QTL summary statistics
- Source: https://www.ebi.ac.uk/eqtl/

### DS05 — Reference genotype data

- Resource: International Genome Sample Resource
- Data type: Reference genetic variation
- Purpose: LD reference and computational method demonstration
- Source: https://www.internationalgenome.org/

### DS06 — Functional annotation

- Resources: Ensembl, Reactome and Open Targets
- Purpose: Variant annotation and biological interpretation

All dataset versions, access conditions, available metadata
and eligible analysis populations will be verified before use.

Published study sizes do not represent the number of
observations already acquired or analysed by this project.

## 6. Analytical design

The project will use a staged design:

1. Dataset acquisition and provenance verification.
2. Genomic and transcriptomic quality control.
3. Genetic association analysis.
4. Statistical fine-mapping.
5. Molecular QTL integration.
6. Colocalisation and causal inference.
7. Bulk transcriptomic analysis.
8. Single-cell transcriptomic analysis.
9. Functional genomic interpretation.
10. Evidence integration.
11. Validation and sensitivity analyses.

## 7. Computational architecture

Nextflow DSL2 will primarily orchestrate raw sequencing
quality control, alignment and quantification.

Snakemake will primarily orchestrate statistical genetics,
downstream transcriptomic analyses and evidence integration.

R will support statistical modelling, Bioconductor workflows
and scientific visualisation.

Python will support data engineering, single-cell analysis,
computational integration and interactive visualisation.

Bash will support command-line automation and genomic
file processing.

## 8. Expected outputs

- Reproducible genomic data acquisition workflows
- NGS processing pipelines
- GWAS and fine-mapping results
- Molecular QTL integration results
- Colocalisation and MR evidence
- Bulk differential expression results
- Single-cell expression profiles
- Gene-level evidence tables
- Candidate target prioritisation
- Computational performance reports
- Scientific manuscript
- Interactive research dashboard

## 9. Limitations

- Association does not establish causation.
- Statistical fine-mapping depends on LD accuracy.
- Colocalisation depends on model assumptions and data quality.
- Mendelian randomisation requires valid genetic instruments.
- Bulk expression may reflect variation in cell composition.
- Single-cell observations from the same donor are correlated.
- Disease-associated expression may be a consequence rather
  than a cause of disease.
- Data availability may restrict covariate adjustment.
- Cross-ancestry portability may be limited.
- Target prioritisation does not establish clinical efficacy.

## 10. Scientific integrity

All analytical changes will be documented.

Exploratory analyses will be distinguished from analyses
specified before examining their results.

Null findings, failed validation and contradictory evidence
will be retained and reported.

No results will be presented as experimental discoveries
unless supported by appropriate evidence.

## 11. Scope

This is an independent computational research project.

It does not involve recruitment of patients, clinical
interventions or experimental validation of therapeutic targets.

The project is not intended for clinical decision-making.
