
import os
import csv
import html
import textwrap
from pathlib import Path

out = Path(os.environ["OUT"])
results = out / "results"

documents = {

"bulk_transcriptomics": {

"title": "Bulk transcriptomic analysis",

"question": """
How extensive are RA-associated transcriptomic differences,
and do the findings persist under complementary statistical
models and formal minimum-effect inference?
""",

"methods": """
The primary analysis compared 140 RA samples with 25 healthy
controls using age- and sex-adjusted expression models.
The historical edgeR quasi-likelihood model was evaluated
alongside limma-voom and DESeq2.

Formal minimum-effect hypotheses were evaluated at absolute
log2 fold-change thresholds of 0.5 and 1. BH correction was
applied separately within each method and threshold.
""",

"findings": """
Among 20,177 tested features, the historical edgeR analysis
identified 14,885 discoveries at FDR below 0.05.
The saved fitted object reproduced this discovery set exactly.

DESeq2 and limma identified 14,626 and 14,177 ordinary
discoveries, respectively. Formal minimum twofold inference
identified 3,257 and 2,023 discoveries, with 1,744
same-direction features supported by both methods.

The early and established RA contrasts showed strong
cross-sectional expression-effect concordance. The direct
established-versus-early comparison produced substantially
fewer discoveries than either disease-versus-healthy contrast.

All 289 unavailable DESeq2 probability tests were associated
with Cook's-distance filtering. Disabling that filter
diagnostically did not alter the released inference.
""",

"interpretation": """
The extensive transcriptomic signal is not restricted to one
statistical implementation. However, formal minimum-effect
tests considerably reduce the discovery burden relative to
ordinary significance combined with observed fold-change
filtering.

Agreement across frameworks represents complementary analysis
of the same cohort, rather than independent replication.
""",

"limitations": """
Age imbalance, technical differences and potential differences
in treatment and cellular composition remain important.
These models do not establish causal disease effects.
Extreme expression estimates require particular caution.
Disease-stage comparisons are cross-sectional rather than
longitudinal.
"""
},

"single_cell_atlas": {

"title": "Real synovial single-cell atlas",

"question": """
Can exploratory synovial cell profiles be organised into
interpretable broad lineages while retaining annotation
uncertainty?
""",

"methods": """
The atlas combines reference-cluster information, marker
evidence and exploratory dimensionality reduction.
Annotation uncertainty is retained rather than forcing
every profile into a definitive cell identity.
""",

"findings": """
The completed atlas provides provisional broad cell identities,
individual annotation-evidence classifications and balanced
embedding comparisons.

The broader research checkpoint contains 190,846 exploratory
candidate cell profiles. These profiles are not equivalent to
190,846 independent biological samples.
""",

"interpretation": """
The embedding provides a descriptive view of cellular
heterogeneity. Ambiguous and discordant marker evidence
highlights uncertainty in assigning biological identity.
""",

"limitations": """
UMAP proximity is not a statistical test of cell-type
identity or disease association. The collected atlas figures
require appropriate source-data redistribution review.
"""
},

"differential_abundance": {

"title": "Biological-sample differential abundance",

"question": """
Do selected synovial population abundances differ between
RA and PsA biological samples?
""",

"methods": """
Six selected population-level abundance comparisons were
evaluated using four RA and five PsA samples. Exact permutation
tests enumerate the 126 possible disease-label allocations.
BH adjustment addresses the six population comparisons.

Leave-one-sample-out effects describe sensitivity to individual
samples and are not confidence intervals.
""",

"findings": """
No population achieved BH FDR below 0.05.

Fibroblast abundance showed an observed RA-minus-PsA difference
of approximately -16.51 percentage points, while endothelial
abundance showed approximately +9.72 percentage points.

These are exploratory effect estimates rather than
statistically established disease-associated abundance changes.
""",

"interpretation": """
Potential differences warrant investigation in larger cohorts,
but the current biological-sample evidence is insufficient
to establish population-specific disease associations.
""",

"limitations": """
Exact permutation inference assumes appropriate exchangeability.
Small sample sizes and unavailable clinical adjustment limit
interpretation. The selected populations do not constitute
a complete compositional analysis.
"""
},

"pseudobulk_expression": {

"title": "Single-cell pseudobulk expression",

"question": """
Which lineage-specific expression differences are supported,
and how sensitive are the results to model implementation
and minimum-effect testing?
""",

"methods": """
Biological-sample pseudobulk models were evaluated in
endothelial, fibroblast and myeloid populations.

Historical, modern and legacy edgeR quasi-likelihood results
were compared with complementary DESeq2 and limma inference.
Minimum-effect and pooled testing-family analyses were
evaluated separately.
""",

"findings": """
The three populations contribute 31,456 primary lineage-gene
testing records.

The controlled modern edgeR myeloid model identified 37 local
discoveries compared with 35 historically and one under
the legacy implementation.

DESeq2 identified 25 pooled minimum-effect discoveries at
absolute log2 fold change 0.5, but none at threshold 1.
Limma identified no pooled minimum-effect discoveries.

TMEM196 shows consistent negative estimated effects across
ordinary analytical frameworks, but significance and feature
retention remain method- and sample-sensitive.
""",

"interpretation": """
The principal result is sensitivity of statistical evidence
despite closely concordant expression-effect estimates.
TMEM196 remains an exploratory candidate.
""",

"limitations": """
Small biological-sample counts limit power and model
stability. The 597 invalid edgeR minimum-effect probabilities
were excluded rather than clipped or repaired.
No independent expression validation is established.
"""
},

"functional_enrichment": {

"title": "Functional enrichment and pathway evidence",

"question": """
Which functional themes are represented in the bulk and
lineage-specific expression results, and how redundant
are the enriched pathway records?
""",

"methods": """
Functional evidence was evaluated using complementary
rank-based and competitive gene-set methods, with distinct
testing families retained.

Reference pathway membership overlap was used to reduce
redundancy among native significant pathway records.
""",

"findings": """
The historical synovial analysis identified 1,274 native
significant pathway records. Redundancy reduction retained
657 representatives and classified 617 records as redundant.

The bulk functional analysis also identified 389 robust GSEA
pathways, including 200 with supporting ORA evidence.

These counts describe pathway records and support criteria,
rather than independent biological mechanisms.
""",

"interpretation": """
Pathway-level evidence can provide useful biological context
when single-gene evidence is limited. Representative pathways
improve readability without establishing independent pathway
discoveries.
""",

"limitations": """
Gene sets overlap substantially. Results depend on reference
annotations, ranking statistics and method-specific null
hypotheses. Pathway significance is not direct evidence of
pathway activation in individual patients.
"""
},

"cross_transcriptomic_integration": {

"title": "Cross-transcriptomic integration",

"question": """
How concordant are gene-expression effects and pathway
enrichment across the bulk and synovial transcriptomic studies?
""",

"methods": """
Gene and pathway records were matched across the completed
analyses using verified identifiers and comparable tested
feature definitions.

Spearman correlations summarise descriptive effect
concordance.
""",

"findings": """
The integrated checkpoint contains 100,614 annotation-gene
records.

Matched gene-level effects show weak cross-study correlations,
while selected functional pathway comparisons exhibit
higher concordance, particularly in the Reactome comparisons.

The accompanying numerical tables report the population-
and database-specific denominators and correlation estimates.
""",

"interpretation": """
Functional-level agreement can coexist with limited
gene-level concordance across distinct biological settings.
""",

"limitations": """
Bulk RA-versus-healthy and synovial RA-versus-PsA contrasts
are not interchangeable. This is cross-study contextual
integration, not independent replication or matched-patient
multiomics.
"""
},

"statistical_genetics": {

"title": "Statistical genetics and GWAS",

"question": """
Can the original RA GWAS association probabilities be
represented numerically without underflow, and how
concentrated is association evidence within the MHC?
""",

"methods": """
Original positive probability strings were transformed
on the logarithmic scale before floating-point conversion.
Two-sided Wald probabilities were reconstructed from
beta and standard error using stable log-tail calculations.

MHC sensitivity excluded variants on GRCh37 chromosome 6
between 25 and 35 Mb inclusive. A 25–34 Mb sensitivity
boundary was also examined.
""",

"findings": """
The source-wide analysis contains 13,297,690 autosomal
association records. All have valid positive reported
probabilities.

The maximum reported negative log10 probability is
976.484126. The complementary Wald reconstruction yields
a maximum of 977.464247.

There are 35,226 genome-wide significant reported association
records, of which 31,275 lie within the broad 25–35 Mb
MHC region.

Reported genomic inflation decreases from approximately
1.13655 to 1.12428 after MHC exclusion.

All four corrected Manhattan plots represent 22 autosomes
and retain every eligible significant record.
""",

"interpretation": """
The broad MHC region accounts for a disproportionate
concentration of association evidence.

Stable probability representation preserves extreme
association statistics that cannot be directly represented
as ordinary double-precision probabilities.
""",

"limitations": """
Association records are not independent genetic loci.
Reported and reconstructed probabilities are not identical.

Historical QC-filtered and source-wide GWAS populations
remain separately labelled because exact historical
eligibility reconciliation is unresolved.
"""
},

"regulatory_genomics": {

"title": "Regulatory genomics and multiomics context",

"question": """
Which regulatory signatures and candidate genomic-context
annotations remain informative across the completed
synovial analyses?
""",

"methods": """
Regulatory signature evidence was evaluated across
analytical frameworks and omission sensitivity analyses.

Candidate genomic context incorporates local association
proximity and reference regulatory annotations.
""",

"findings": """
Among 1,122 primary regulatory signature records,
495 satisfy the historical direction-robust definition.
No primary regulatory discoveries are supported at the
specified FDR threshold.

The multiomics checkpoint contains 540 candidate-lineage
records. Regulatory evidence is available for a subset,
whereas local genetic and regulatory-element evidence
is relatively sparse.

No candidate has all evaluated context layers present.
""",

"interpretation": """
Direction consistency supplies exploratory context,
but should not be confused with statistically established
regulatory activity or causal gene regulation.
""",

"limitations": """
The analysis does not establish experimentally validated
regulation, causal genetic effects, eQTL colocalisation
or matched-patient multiomics.
"""
},

"candidate_prioritisation": {

"title": "Exploratory candidate prioritisation",

"question": """
How sensitive are candidate rankings to the inclusion
or removal of individual evidence components?
""",

"methods": """
Six recorded evidence components define the historical
balanced heuristic score. All 540 candidate-lineage records
were retained before gene-level maximum-score aggregation.

Nine ranking scenarios, including the balanced baseline,
were evaluated. Removed contributions were subtracted
before reranking the 458 unique genes.

Top-ranked sets retain ties.
""",

"findings": """
All four historical score formulae and gene rankings
were reproduced.

The direct gene-expression component is inactive:
none of the selected candidate-lineage records satisfies
the historical single-cell discovery criterion.

Removing regulatory support gives a top-set Jaccard
similarity of 0.163, whereas removing local genetic
context gives 0.852.

UBB and UBC retain top-25 membership across all nine
evaluated scenarios.

The historical MHC gene-context perturbation changed
no genetic-context scores and therefore provides no
active perturbation evidence.
""",

"interpretation": """
Candidate rankings depend strongly on pathway and
regulatory evidence. Nominal component weights differ
from realised contributions.

The two consistently retained genes represent conditional
research-priority stability within this specific scoring
framework.
""",

"limitations": """
Ranking scores are review heuristics rather than
probabilities of target validity.

The candidate universe is fixed across ablations.
External disease evidence can overlap with genetic evidence.

No candidate is established as a validated therapeutic
target, causal disease gene or clinically effective treatment.
"""
},

"statistical_validation": {

"title": "Statistical and numerical validation",

"question": """
Are the released numerical results internally consistent,
traceable and appropriately restricted when computational
or statistical problems are detected?
""",

"methods": """
Validation includes probability-range checks, complete
testing-family reconstruction, saved-model comparison,
score reproduction, omission diagnostics and source
checksum verification.
""",

"findings": """
The historical bulk edgeR discovery set was reproduced
to numerical precision.

All 80,100 secondary feature-contrast testing records
were audited using complete testing families.

The genetic analysis preserves extreme positive
probabilities on the log scale and corrects cumulative
chromosome-coordinate integer overflow.

The historical candidate-scoring and ranking results
were reproduced before active evidence ablation.
""",

"interpretation": """
Internal validation improves numerical traceability and
helps distinguish computational defects from substantive
method-dependent findings.
""",

"limitations": """
Successful execution does not establish model calibration,
causal validity or independent biological replication.

Saved-checkpoint reproduction is distinct from independent
end-to-end reconstruction from raw source data.
"""
}

}

captions = {

"H01":
"Formal bulk minimum-effect discoveries by statistical method. "
"Threshold zero denotes ordinary differential-expression testing.",

"H02":
"Same-direction cross-method discoveries on jointly evaluable "
"features. Shared evidence is not independent replication.",

"H03":
"Comparison of observed effect filtering with formal "
"minimum-effect hypothesis testing.",

"H05":
"Historical bulk expression-effect estimates against average "
"expression abundance.",

"H06":
"Extreme DESeq2 effects and observed group-level count sparsity.",

"H07":
"Relationship between estimated effect magnitude and Wald "
"standard error.",

"H08":
"Original DESeq2 test availability and Cook's-filtered records.",

"H09":
"Descriptive age, sex and technical cohort imbalance.",

"H11":
"Discovery fractions stratified by average expression abundance.",

"H12":
"Early and established RA effect concordance using shared controls.",

"H13":
"Direct disease-stage evidence within discovery-set categories.",

"H14":
"Within-contrast and pooled BH discoveries across four "
"secondary disease contrasts.",

"H15":
"Formal minimum-effect differential expression. Vertical lines "
"indicate tested minimum-effect thresholds.",

"A01":
"Observed biological-sample abundance effects and omission ranges. "
"Ranges are not confidence intervals.",

"A02":
"Exact disease-label permutation distributions and observed "
"abundance effects.",

"A03":
"Exact permutation probabilities and within-family BH FDR.",

"G01":
"Effect concordance under controlled modern and legacy "
"quasi-likelihood implementations.",

"G02":
"Probability sensitivity to quasi-likelihood implementation.",

"G03":
"Historical and controlled-refit local differential-expression "
"discovery counts.",

"G04":
"Formal minimum-effect inference under complementary "
"biological-sample models.",

"G05":
"Invalid probability records from excluded edgeR minimum-effect "
"configurations.",

"E01":
"Native pathway discoveries classified as representative "
"or redundant using membership overlap.",

"E02":
"Selected representative pathways and directional normalised "
"enrichment scores.",

"E03":
"Functional discovery counts across complementary methods.",

"C01":
"Matched bulk and synovial expression effects under distinct "
"disease contrasts.",

"C02":
"Matched pathway enrichment-score correlations by cell population "
"and pathway database.",

"R01":
"Regulatory direction robustness, distinct from FDR-supported "
"regulatory discovery.",

"R02":
"Coverage of candidate genetic, regulatory and multiomics context.",

"I01":
"Full source-wide reported-probability Manhattan plot.",

"I02":
"Reported association probabilities following broad MHC exclusion.",

"I03":
"Manhattan plot using reconstructed Wald probabilities.",

"I04":
"Wald association statistics following broad MHC exclusion.",

"I05":
"Full-scale reported and reconstructed probability quantile plots.",

"I06":
"Central-range QQ display without changing underlying statistics.",

"I07":
"Reported and complementary Wald log-probability agreement.",

"I08":
"Genomic inflation across alternative MHC exclusion boundaries.",

"I09":
"Central-range Manhattan display. Extreme observations remain "
"in the full-scale figure.",

"I10":
"Candidate-lineage evidence-component coverage.",

"I11":
"Top-candidate Jaccard similarity after evidence removal.",

"I12":
"Global gene-ranking correlation under component ablation.",

"I13":
"Candidate rank displacement after genetic and external "
"disease-evidence removal.",

"I14":
"Rank sensitivity of the original balanced top-candidate set.",

"T01":
"Nominal weights compared with realised aggregate score "
"contributions.",

"T02":
"TMEM196 effect direction and statistical evidence across "
"historical and complementary models."
}

def clean(s):

    return textwrap.dedent(s).strip()

for section, d in documents.items():

    folder = results / section

    assert folder.is_dir(), folder

    figures = sorted(
        (folder / "figures").glob("*.png")
    )

    tables = sorted(
        (folder / "tables").glob("*.tsv")
    )

    scripts = sorted(
        (folder / "analysis").glob("*")
    )

    lines = [
        f"# {d['title']}",
        "",
        "[Back to research results](../README.md)",
        "",
        "## Research question",
        "",
        clean(d["question"]),
        "",
        "## Statistical methods",
        "",
        clean(d["methods"]),
        "",
        "## Results",
        "",
        clean(d["findings"]),
        "",
        "## Scientific interpretation",
        "",
        clean(d["interpretation"]),
        "",
        "## Figures",
        ""
    ]

    if not figures:

        lines.append(
            "Numerical validation is provided in the "
            "linked evidence tables below."
        )

    for p in figures:

        identifier = p.name.split("_")[0]

        title = p.stem.replace("_", " ")

        caption = captions.get(identifier)

        if caption is None:

            caption = (
                "Historical exploratory atlas visualisation. "
                "Annotation and embedding results are "
                "descriptive and retain uncertainty."
            )

        lines += [
            f"### {title}",
            "",
            f"![{title}](figures/{p.name})",
            "",
            f"**Figure interpretation.** {caption}",
            ""
        ]

        pdf = p.with_suffix(".pdf")

        if pdf.exists():

            lines += [
                f"[Vector PDF](figures/{pdf.name})",
                ""
            ]

    lines += [
        "## Numerical evidence",
        ""
    ]

    if tables:

        lines += [
            f"- [{p.name}](tables/{p.name})"
            for p in tables
        ]

    else:

        lines.append(
            "Numerical source inventory requires "
            "additional provenance review."
        )

    lines += [
        "",
        "## Reproducibility",
        "",
        "The associated source code and frozen analytical "
        "checkpoints provide the evidence provenance. "
        "Checkpoint-dependent scripts are not represented "
        "as independently portable workflows.",
        ""
    ]

    for p in scripts:

        if p.is_file():

            lines.append(
                f"- [{p.name}](analysis/{p.name})"
            )

    lines += [
        "",
        "## Limitations",
        "",
        clean(d["limitations"]),
        "",
        "## Release status",
        "",
        "Local scientific review candidate. Public "
        "redistribution and source-portability review "
        "remain required.",
        ""
    ]

    (folder / "README.md").write_text(
        "\n".join(lines),
        encoding="utf-8"
    )

    print("DOCUMENT:", section)

index = [

    "# ImmuneGenomics Atlas — Research results",

    "",

    "A reproducible, exploratory integration of "
    "transcriptomic, statistical-genetic and regulatory "
    "evidence in inflammatory arthritis.",

    "",

    "## Scientific highlights",

    "",

    "| Research finding | Verified result |",

    "|---|---:|",

    "| Bulk transcriptomic features tested | 20,177 |",

    "| Historical bulk edgeR discoveries | 14,885 |",

    "| Shared directional twofold minimum-effect features | 1,744 |",

    "| Primary pseudobulk lineage-gene tests | 31,456 |",

    "| Native synovial pathway discoveries | 1,274 |",

    "| Representative pathways | 657 |",

    "| Source-wide GWAS association records | 13,297,690 |",

    "| Direction-robust regulatory signatures | 495 |",

    "| Exploratory candidate genes | 458 |",

    "| Candidates retained across all nine ablation scenarios | 2 |",

    "| Validated therapeutic targets established | 0 |",

    "",

    "## Research sections",

    "",

    "| Section | Figures | Tables |",

    "|---|---:|---:|"
]

for section, d in documents.items():

    folder = results / section

    nfigures = len(
        list((folder / "figures").glob("*.png"))
    )

    ntables = len(
        list((folder / "tables").glob("*.tsv"))
    )

    index.append(
        f"| [{d['title']}]({section}/README.md) "
        f"| {nfigures} | {ntables} |"
    )

index += [

    "",

    "## Interpretation boundaries",

    "",

    "The repository reports exploratory research findings, "
    "complementary statistical analyses and reproducibility "
    "diagnostics. It does not establish causal effects, "
    "independent biological validation or therapeutic efficacy.",

    "",

    "## Release status",

    "",

    "Local scientific release candidate. "
    "Public redistribution review remains pending.",

    ""
]

(results / "README.md").write_text(
    "\n".join(index),
    encoding="utf-8"
)
