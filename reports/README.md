# Integrated scientific research reports

**Immune Genomics Atlas — Mrinalini Gupta**

This collection consolidates the published exploratory
research into scientific reports, with original figures,
executed numerical evidence and methodological interpretation.

The reports are readable directly on GitHub. They are
not submitted manuscripts or peer-reviewed publications.

## Research reports

| Report | Embedded scientific figures |
|---|---:|
| [Integrated scientific results](01_integrated_scientific_results.md) | 4 |
| [Bulk transcriptomic research](02_bulk_transcriptomic_report.md) | 5 |
| [Single-cell research](03_single_cell_research_report.md) | 5 |
| [Statistical genetics](04_statistical_genetics_report.md) | 4 |
| [Multi-omics integration](05_multiomics_integration_report.md) | 6 |
| [Statistical robustness](06_statistical_robustness_report.md) | 3 |
| [Computational reproducibility](07_reproducibility_report.md) | 0 |
| [Research limitations](08_research_limitations.md) | 0 |

## Rebuild and verify

From the repository root:

```bash
python3 reports/build_reports.py
python3 reports/build_reports.py --check
python3 -m unittest discover -s reports/tests -v
```

Reports reference existing PNG images rather than
creating duplicate figure files.

Numerical output blocks are obtained from executed
scientific notebooks. Narrative interpretations are
maintained explicitly in the report generator.

## Supporting research infrastructure

- [Original results](../results/README.md)
- [Interactive dashboard](../dashboard/README.md)
- [Executed notebooks](../notebooks/README.md)
- [Container infrastructure](../containers/README.md)
- [Reproducibility documentation](../reproducibility/README.md)
- [Report manifest](report_manifest.json)

No new statistical models are fitted during report generation.
