# Synthetic RNA-seq Differential Expression

## Objective

Validate statistical transcriptomics methods against
known simulation ground truth before analysing human
rheumatoid arthritis datasets.

## Experimental design

- Random seed: 20261201
- Genes: 2,000
- Samples: 12
- Controls: 6
- Disease samples: 6
- Upregulated genes: 100
- Downregulated genes: 100
- Null genes: 1,800
- True nonzero log2 fold changes: +2 and -2
- Negative binomial count generation
- Gene-specific dispersion
- Sample-specific sequencing depth variation
- Benjamini-Hochberg adjusted p-value threshold: 0.05

All data are entirely synthetic.

## Statistical methods

- DESeq2: negative binomial GLM and Wald inference.
- edgeR: TMM normalisation and quasi-likelihood testing.
- limma-voom: precision-weighted linear models and empirical Bayes.

## Reproduce the experiment

From the repository root:

    bash scripts/bash/run_synthetic_de.sh

The final output line identifies the generated results directory.

Validate the results independently:

    python3 tests/validate_synthetic_de.py OUTPUT_DIRECTORY

## Validated results

| Method | TP | FP | TN | FN | Sensitivity | Precision | Observed FDP | RMSE |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| DESeq2 | 200 | 22 | 1778 | 0 | 1.0000 | 0.9009 | 0.099099 | 0.274188 |
| edgeR | 200 | 13 | 1787 | 0 | 1.0000 | 0.9390 | 0.061033 | 0.273897 |
| limma-voom | 200 | 10 | 1790 | 0 | 1.0000 | 0.9524 | 0.047619 | 0.280576 |

All three methods recovered all 200 simulated differential
expression signals with 100 percent directional accuracy.

## Median estimated log2 fold changes

| Ground truth | DESeq2 | edgeR | limma-voom |
|---|---:|---:|---:|
| +2 | 1.961 | 1.963 | 1.979 |
| -2 | -2.040 | -2.030 | -2.009 |
| 0 | 0.001 | 0.004 | 0.008 |

## Method agreement

Pairwise Jaccard similarities:

- DESeq2 and edgeR: 0.959459
- DESeq2 and limma-voom: 0.945946
- edgeR and limma-voom: 0.976636

## Scientific visualisations

- Principal component analysis
- Comparative volcano plots
- DESeq2 MA plot
- Expression heatmap
- Statistical performance comparison

## Independent numerical validation

The Python regression validator checks:

- Count matrix integrity
- Sample metadata and simulation ground truth
- Benjamini-Hochberg adjusted p-values
- Classification counts
- Sensitivity, specificity and precision
- Observed false discovery proportion
- Directional accuracy
- Fold-change RMSE
- Jaccard similarity
- Required output artifacts

Repeated fixed-seed executions reproduced identical
simulation inputs and matching performance statistics.

## Environment and compatibility

The experiment uses the locked R 4.6.0 and
Bioconductor 3.24 environment.

The validated execution reported 12 package build
warnings:

- Eleven packages built under R 4.6.2.
- ggplot2 built under R 4.6.1.

All scientific models, functional checks and independent
numerical regression tests passed despite these warnings.

The warnings are retained in the runtime warning log.
They do not constitute proof of general binary compatibility.

API advisories concerning calcNormFactors and voom
were also observed. The validated implementations are
retained for this pilot. Migration to newer APIs
requires separate regression testing.

## Limitations

This experiment represents a single balanced,
strong-effect simulation.

The results do not establish general statistical
method superiority or expected false discovery rate.

Repeated simulations across sample sizes, effect
sizes, dispersion levels and confounding structures
are required for formal statistical benchmarking.

No patient-derived rheumatoid arthritis data were used.
No clinical or therapeutic target conclusions can
be drawn from this experiment.

Runtime outputs remain under scratch/ and are
excluded from version control.
