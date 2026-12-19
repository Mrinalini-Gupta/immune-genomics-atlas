# Synthetic QC and doublet detection benchmark

## Study design

Three synthetic scenarios were evaluated.
Each contains 9,540 droplets from 18 simulated donors
and 3,000 genes.

Eight candidate scoring methods and 39,326 operating
thresholds were evaluated on the development cohort.

The selected score combines 25% within-donor
Scrublet percentile rank and 75% within-donor
detected-gene percentile rank.

The frozen operating threshold is 0.8424556213017751,
using a strict greater-than classification rule.

Independent and stress-test predictions were generated
without selecting a new model or threshold.

## Historical performance

| Scenario | Method | AUROC | AP | Clean retention | Heterotypic removal | Homotypic removal | Overall removal |
|---|---|---:|---:|---:|---:|---:|---:|
| development | baseline | 0.8064 | 0.5600 | 99.71% | 41.39% | 0.00% | 56.77% |
| development | candidate | 0.9643 | 0.7336 | 95.02% | 91.94% | 41.11% | 82.63% |
| independent | baseline | 0.8012 | 0.5356 | 99.74% | 32.78% | 0.00% | 52.22% |
| independent | candidate | 0.9629 | 0.7310 | 95.08% | 93.33% | 35.00% | 80.61% |
| stress | baseline | 0.7456 | 0.3149 | 99.44% | 16.67% | 0.00% | 38.48% |
| stress | candidate | 0.7090 | 0.1371 | 90.94% | 31.39% | 14.44% | 46.46% |

## Interpretation

The hybrid model met all four pooled model targets
on development and same-family independent data.
It failed all four model targets under stress.

Higher donor variability, heterogeneous library
sizes and doublet count thinning were introduced
jointly. Their separate effects cannot be inferred.

The original Scrublet baseline achieved better AUROC
and average precision than the hybrid under stress.

## Limitations

- Synthetic experiments do not establish biological validity.
- The development threshold is selected using known labels.
- Independent validation uses the same simulation family.
- Only one realisation per benchmark scenario is evaluated.
- Low-depth detection missed its independent and stress targets.
- Cell-type-specific retention differences can bias composition.
- Homotypic doublets remain difficult to identify.
- Doublet prevalence was fixed across simulated donors.
- Real-data QC approval has not been granted.

The negative stress-test results are part of the benchmark
and must not be removed from the publication.
