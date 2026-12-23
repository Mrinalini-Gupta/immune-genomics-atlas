# Integrated immune-genomics analysis of inflammatory arthritis

## Abstract

Inflammatory arthritis involves heterogeneous cellular
populations and molecular processes within synovial tissue.
This exploratory computational research project integrates
bulk and single-cell transcriptomic evidence with curated
transcriptional regulatory networks, human genetic
associations and reference epigenomic annotations.

The workflow combines sequencing quality control,
synthetic benchmarking, provisional cellular annotation,
sample-level differential abundance, pseudobulk differential
expression, functional enrichment and descriptive
cross-study integration.

A total of 190,846 candidate cellular profiles and
33,538 original gene features were represented in the
exploratory single-cell atlas. A conservative sensitivity
population contained 127,173 candidate profiles.

Cross-transcriptomic analysis identified 116 supported
pathway-lineage candidates and 458 unique exploratory
candidate genes. Four heuristic prioritisation scenarios
identified 21 consistently high-ranked research priorities.

However, no stringent gene-level candidate, FDR-supported
regulatory signature or complete promoter-based multi-omics
candidate was established.

These results illustrate the importance of statistical
uncertainty, annotation sensitivity and transparent
reproducibility in computational genomics.

## 1. Research objectives

The project was designed to:

1. Develop reproducible bulk and single-cell workflows.
2. Assess analytical behaviour using synthetic benchmarks.
3. Characterise human synovial transcriptional heterogeneity.
4. Evaluate sample-level statistical evidence and sensitivity.
5. Integrate molecular evidence across biological resources.
6. Develop transparent exploratory candidate prioritisation.
7. Preserve validated implementations and audit software.

## 2. Data resources

| Resource | Analytical role |
|---|---|
| GSE89408 | Historical bulk synovial transcriptomics |
| GSE200815 | RA and PsA single-cell transcriptomics |
| GSE246416 | Healthy-control single-cell transcriptomics |
| CollecTRI | Signed regulatory reference |
| GWAS Catalog | Disease-associated genetic variants |
| ENCODE SCREEN V3 | GRCh38 candidate regulatory elements |
| Open Targets 26.12 | External association and tractability context |

The human datasets are externally deposited research data.

The single-cell and bulk studies represent different
disease contrasts and cannot be interpreted as matched
patient measurements or same-contrast independent
replication.

## 3. Computational methods

### 3.1 Bulk transcriptomics

The bulk workflow includes sequencing quality control,
transcript quantification and statistical expression analysis.

The primary analysis uses edgeR, with alternative
expression-model sensitivity analyses.

Historical identifier reconciliation retains supported
unique mappings and excludes unresolved ambiguity.

Functional interpretation uses directional over-representation
analysis and ranked gene-set enrichment.

### 3.2 Synthetic single-cell benchmarking

Synthetic experiments evaluate quality-control behaviour,
doublet-detection sensitivity, clustering, annotation and
sample-level statistical analysis.

Negative and stress-test outcomes are retained.

Synthetic performance does not establish real-data
biological accuracy.

### 3.3 Real single-cell atlas

The exploratory atlas includes droplet assessment,
cell-candidate selection, ambient uncertainty analysis,
doublet-method sensitivity, normalisation, feature
selection, dimensionality reduction and clustering.

Broad lineage and subtype labels are provisional.

The workflow compares alternative cell-retention and
annotation policies rather than assuming a single
definitive biological population.

### 3.4 Statistical genomics

Primary expression modelling focuses on fibroblast,
endothelial and myeloid populations.

Raw counts are aggregated at the patient-associated
sample level for pseudobulk analysis.

The main statistical methods are:

- edgeR quasi-likelihood modelling.
- DESeq2 differential expression.
- limma-voom modelling.
- Exact sample-label permutation tests for abundance.
- Benjamini-Hochberg multiplicity adjustment.
- Sample-omission and annotation sensitivity analyses.

Clinical donor independence and complete clinical
covariates have not been independently certified.

The RA-versus-PsA expression comparisons are exploratory
and unadjusted.

### 3.5 Functional pathway analysis

The pathway workflow includes:

- Ranked gene-set enrichment analysis.
- Directional over-representation analysis.
- CAMERA competitive gene-set testing.
- Common tested-universe sensitivity.
- Leading-edge gene interpretation.
- Reference-membership pathway redundancy reduction.

Overlapping gene sets and statistical methods do not
represent independent pieces of biological evidence.

### 3.6 Cross-transcriptomic integration

Bulk RA-versus-HC and single-cell RA-versus-PsA effects
are harmonised using stable Ensembl identifiers.

Concordance is evaluated descriptively at gene and
pathway levels.

This is cross-study triangulation, not a meta-analysis.

### 3.7 Transcriptional regulation

The regulatory workflow uses 35,924 eligible signed
CollecTRI interactions.

A custom signed within-sample rank score is evaluated
across 24 native and matched regulatory designs.

The analysis includes exact sample-label permutations,
sample omission, annotation sensitivity and expression-rank
direction comparison.

The signatures do not directly measure transcription-factor
activity or demonstrate regulatory causality.

### 3.8 Reference-based multi-omics integration

The multi-omics module integrates exact disease ontology
GWAS associations and GRCh38 candidate regulatory
element coordinates.

Genomic context is assessed through gene-body membership,
TSS proximity and regulatory-element overlap.

The distance sensitivity thresholds are 2, 10 and 100 kb.

The analysis does not perform fine-mapping, colocalisation,
Mendelian randomisation or matched-patient epigenomics.

### 3.9 Research prioritisation

The prioritisation workflow combines pathway recurrence,
expression support, directional stability, regulatory
context, genetic proximity and external association scores.

Four weighting scenarios assess sensitivity to heuristic
choices:

- Local transcriptomic evidence.
- Balanced evidence.
- Genetic emphasis.
- Removal of local genetic context for broad MHC-region genes.

Therapeutic modality annotations provide separate
tractability context and do not establish efficacy,
safety or therapeutic intervention direction.

## 4. Results

### 4.1 Single-cell and expression analysis

| Metric | Result |
|---|---:|
| Deposited sample-associated captures | 14 |
| Original gene features | 33,538 |
| Exploratory candidate profiles | 190,846 |
| Conservative candidate profiles | 127,173 |
| Expression designs | 31 |
| Main method fits | 93 |
| Primary sample-omission fits | 26 |
| Complete gene-design records | 1,039,678 |
| Primary edgeR discoveries | 35 |
| Primary abundance FDR discoveries | 0 |

All 35 primary edgeR discoveries occurred in the
myeloid population.

No primary gene was significant in all three expression
methods in the same direction.

### 4.2 Pathway and integration analysis

| Metric | Result |
|---|---:|
| GSEA ranking analyses | 55 |
| GSEA pathway records | 313,707 |
| ORA pathway records | 349,044 |
| CAMERA pathway records | 17,462 |
| Primary GSEA discoveries | 1,274 |
| Single-cell multi-evidence pathways | 421 |
| Cross-study multi-evidence pathways | 116 |
| Reference redundancy groups | 62 |
| Unique exploratory candidate genes | 458 |
| Stringent cross-study gene candidates | 0 |

Gene-level cross-study correlations were weak.

Pathway-level concordance was generally stronger for
Reactome than GO Biological Process.

### 4.3 Regulatory analysis

| Population | Regulators tested | Direction robust | FDR discoveries |
|---|---:|---:|---:|
| Endothelial | 335 | 122 | 0 |
| Fibroblast | 418 | 190 | 0 |
| Myeloid | 369 | 183 | 0 |

Of 1,122 primary regulator-lineage records, 495
met the directional robustness criteria.

None passed the primary regulatory FDR threshold.

The analysis identified 1,485 candidate regulatory
connections, including 222 direction-robust connections.

### 4.4 Multi-omics evidence

| Metric | Result |
|---|---:|
| GWAS associations screened | 1,213,683 |
| RA-associated variants retained | 508 |
| PsA-associated variants retained | 62 |
| ENCODE elements screened | 1,063,878 |
| Variant-gene genomic context records | 1,248 |
| Reference promoter-gene links | 24,815 |
| Candidate genes with regulatory direction support | 83 |
| Candidate genes with RA genetic proximity | 12 |
| Candidate genes with PsA genetic proximity | 4 |
| Candidate genes with variant-cCRE context | 5 |
| Complete promoter-based context candidates | 0 |

Genomic proximity is not a causal gene assignment.

The retained variants are not independent LD-clumped
signals.

### 4.5 Candidate prioritisation

All 458 genes were represented in four weighting scenarios,
producing 1,832 gene-scenario ranking records.

Twenty-one genes consistently met the top-25 rank
criterion across all four scenarios.

Pairwise ranking correlations ranged approximately from
0.888 to 1.000.

The balanced and local-MHC-exclusion rankings were
identical under the implemented sensitivity rule.

No candidate was classified as a validated therapeutic
target.

## 5. Reproducibility and software engineering

The historical Snakemake audit verified 1,198 protected
input files across nine source checkpoints.

It independently recalculated 42 abundance tests,
112 full-gene count conservation checks, 349,044 ORA
probabilities and the specified multiple-testing families.

Fresh integration replay reproduced all 23 selected
tables byte-for-byte, covering 235,109 rows and
9,138,432 table values.

The final standard-library Python application,
iga-evidence version 0.1.0, verified the three additional
functional-genomics checkpoints and independently
audited 2,160 weighted scores and 1,832 ranking records.

All 16 software unit tests passed.

The maximum absolute weighted-score discrepancy was
approximately 1.11e-16.

The application produced identical receipts from different
working directories on the tested local runtime.

## 6. Limitations

- Human donor independence remains unverified clinically.
- Clinical covariates are incomplete.
- Healthy-control and disease-series differences are confounded.
- Cellular annotations are provisional.
- Marker-conditioned selection can affect expression comparisons.
- Small sample sizes limit statistical power.
- Some findings are sensitive to annotation and sample omission.
- Six GSEA p-values were missing and retained as missing.
- Numerical and package-version warnings occurred in earlier runs.
- Bulk and single-cell disease contrasts differ.
- Pathway memberships and evidence sources overlap.
- Regulatory signatures do not establish actual TF binding.
- GWAS proximity does not establish causal genes.
- Reference cCREs are not patient-specific epigenomic measurements.
- Candidate ranking weights are heuristic.
- Tractability annotations do not demonstrate clinical benefit.
- The checkpoint audit is not full raw-data reconstruction.
- Independent biological and clinical validation remains necessary.

## 7. Conclusion

The Immune Genomics Atlas demonstrates an integrated
computational genomics workflow spanning sequencing
analysis, single-cell methods, statistical genomics,
functional evidence integration and research software.

The project provides a reproducible hypothesis-generation
framework while retaining negative results and clearly
documenting analytical uncertainty.

The principal deliverable is a transparent research workflow
and associated software, not a validated clinical discovery.

## Data and software availability

Human-derived analytical tables, clinical records,
downloaded reference databases and local scientific
figures are excluded from the public release.

The repository includes reviewed analytical source snapshots,
aggregate methodological documentation, reproducibility
contracts and synthetic tests.

Real-data auditing requires access to the original local
checkpoints.
