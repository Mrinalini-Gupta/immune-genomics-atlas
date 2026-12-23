# Professional portfolio summary

## Project title

Immune Genomics Atlas

Integrated computational genomics, statistical bioinformatics
and reproducible research software.

## Short project description

An integrated bioinformatics portfolio project combining
bulk RNA-seq, single-cell transcriptomics, statistical
genomics, functional enrichment, regulatory networks,
reference-based multi-omics integration and exploratory
candidate prioritisation.

Implemented using Python, R, Nextflow, Snakemake,
Conda and Git, with checksum-based provenance,
synthetic benchmarking and independent numerical audits.

## CV project entry

**Immune Genomics Atlas | Computational Bioinformatics
Research Project**

- Developed multi-stage bulk and single-cell transcriptomics
  workflows using Python, R, Nextflow and Snakemake.
- Constructed an exploratory human synovial atlas comprising
  190,846 candidate cellular profiles and 33,538 gene features,
  with systematic quality-control and annotation sensitivity.
- Applied sample-level pseudobulk modelling using edgeR,
  DESeq2 and limma, alongside GSEA, ORA and CAMERA.
- Integrated transcriptomic, regulatory, GWAS and reference
  epigenomic evidence to prioritise 458 exploratory genes.
- Developed a dependency-free Python evidence-auditing CLI
  with 16 unit tests and independent verification of 2,160
  weighted scores and 1,832 candidate ranking records.
- Preserved negative results and documented limitations,
  data governance and computational reproducibility.

## LinkedIn project description

Developed an integrated immune-genomics portfolio project
investigating inflammatory arthritis using bulk and
single-cell transcriptomic datasets.

The project combines sequencing quality control,
statistical genomics, functional pathway analysis,
regulatory evidence, reference-based multi-omics integration
and research software engineering.

A major focus was reproducibility: sample-level statistical
analysis, sensitivity evaluation, checksum-based provenance,
synthetic tests and independent numerical verification.

The project represents exploratory research and transparent
hypothesis generation rather than clinically validated
therapeutic discovery.

## Technical interview explanation

The project addresses how multiple transcriptomic and
external biological evidence sources can be combined without
overstating their independence or biological validity.

I used sample-level pseudobulk analysis to avoid treating
individual cells as independent biological replicates.

I compared alternative annotation and cell-retention
policies, evaluated sample-omission sensitivity, and
used several statistical expression and enrichment methods.

I subsequently integrated the evidence with curated
regulatory interactions and genomic reference annotations.

Because the disease contrasts differ between studies,
I treated the cross-study comparisons as exploratory
triangulation rather than independent replication.

The final research software independently verifies saved
evidence and ranking calculations, while acknowledging
that a complete raw-data pipeline rerun remains a
separate computational objective.

## Skills demonstrated

- Bulk and single-cell RNA-seq analysis.
- Statistical bioinformatics and differential expression.
- Sample-level experimental design.
- Functional genomics and pathway interpretation.
- Genomic coordinate harmonisation.
- Reference-based multi-omics evidence integration.
- Sensitivity analysis and multiple-testing correction.
- Python and R research programming.
- Workflow orchestration with Nextflow and Snakemake.
- Reproducibility, provenance and data governance.
- Software testing and command-line application development.
- Scientific documentation and interpretation.

## Claims to avoid

Do not describe the candidate genes as validated therapeutic
targets, the atlas as clinically validated, or the external
annotations as matched-patient multi-omics measurements.

Do not claim that the portable verifier independently
reconstructs every analytical result from raw sequencing data.

A public code repository and exploratory research portfolio
are not equivalent to a peer-reviewed research publication.
