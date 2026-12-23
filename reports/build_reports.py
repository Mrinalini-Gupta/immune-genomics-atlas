"""Build integrated research reports from published evidence.

Scientific narratives are combined with executed numerical
notebook outputs and original, checksum-verified PNG figures.

No biological model is refitted by this report generator.
"""

import argparse
import hashlib
import json
import re
import textwrap

from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

REPORTS = ROOT / "reports"

INVENTORY = json.loads(
    (ROOT / "dashboard/assets/inventory.json").read_text()
)

MODULES = {
    m["id"]: m for m in INVENTORY["modules"]
}

NOTEBOOKS = {
    path.stem[3:]: path
    for path in (ROOT / "notebooks").glob("*.ipynb")
}

AUTHOR = "Mrinalini Gupta"


def clean(text):
    return textwrap.dedent(text).strip()


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def relative(path):
    return "../" + path


def table_link(module, name):
    path = f"results/{module}/tables/{name}"

    assert (ROOT / path).is_file(), path

    return f"[{name}]({relative(path)})"


def figure(module, name, caption):
    path = f"results/{module}/figures/{name}.png"

    records = [
        item for item in MODULES[module]["figures"]
        if item["path"] == path
    ]

    assert len(records) == 1, path

    assert sha256(ROOT / path) == records[0]["sha256"]

    return (
        f"![{name.replace('_', ' ')}]({relative(path)})"
        "\n\n"
        f"**Figure.** {clean(caption)}"
        "\n\n"
        f"[Open original PNG]({relative(path)})"
    )


def module_sources(module):
    item = MODULES[module]

    lines = [
        f"### {item['title']}",
        "",
        f"- [Scientific module documentation]"
        f"({relative(item['documentation'])})",
        f"- [Executed research notebook]"
        f"(../notebooks/{NOTEBOOKS[module].name})",
        "",
        "**Numerical evidence tables**",
        ""
    ]

    lines.extend(
        f"- [{record['name']}]({relative(record['path'])})"
        for record in item["tables"]
    )

    return "\n".join(lines)


def notebook_evidence(module, selected=None):
    """Include actual stored computational outputs."""

    path = NOTEBOOKS[module]

    notebook = json.loads(path.read_text())

    blocks = []
    heading = "Initialisation"

    for cell in notebook["cells"]:

        if cell["cell_type"] == "markdown":

            first = cell["source"].splitlines()[0]

            if first.startswith("## "):
                heading = first[3:].strip()

            continue

        if cell["cell_type"] != "code":
            continue

        assert cell["execution_count"] is not None

        if selected is not None and heading not in selected:
            continue

        if selected is None and cell["execution_count"] == 1:
            continue

        outputs = []

        for output in cell["outputs"]:

            assert output["output_type"] != "error"

            if output["output_type"] == "stream":

                text = output["text"]

                if isinstance(text, list):
                    text = "".join(text)

                outputs.append(text.rstrip())

        if not outputs:
            continue

        content = "\n".join(outputs)

        blocks.extend([
            f"### {heading}",
            "",
            "```text",
            content,
            "```",
            ""
        ])

    assert blocks, (module, selected)

    return "\n".join(blocks)


def header(title, subtitle):
    return clean(f"""
    # {title}

    **Immune Genomics Atlas**

    **Researcher:** {AUTHOR}

    {subtitle}

    [Research reports index](README.md) |
    [Main repository](../README.md) |
    [Scientific results](../results/README.md)

    > This report describes exploratory computational research.
    > The findings have not undergone independent biological
    > replication or peer review. They are not clinical
    > recommendations.
    """)


def references():
    return clean("""
    ## References and source provenance

    Original studies, statistical methods and external resources
    are attributed in the repository's consolidated reference
    documentation.

    - [Original data sources](../results/DATA_SOURCES.md)
    - [Statistical and computational method references](../results/METHOD_REFERENCES.md)
    - [Research bibliography](../docs/research/references.bib)
    - [Research protocol](../docs/research/protocol.md)
    - [Statistical analysis plan](../docs/research/statistical-analysis-plan.md)
    - [Third-party notices](../THIRD_PARTY_NOTICES.md)
    - [Reproducibility status](../reproducibility/REPRODUCTION_STATUS.md)
    """)


def sources(modules):
    return (
        "## Underlying scientific evidence\n\n" +
        "\n\n".join(module_sources(m) for m in modules)
    )


def finish(parts, modules=None):
    if modules:
        parts.append(sources(modules))

    parts.append(references())

    return "\n\n".join(
        clean(part) for part in parts
    ).rstrip() + "\n"


# =====================================================
# REPORT 01 — INTEGRATED SCIENTIFIC RESULTS
# =====================================================

def integrated_report():

    parts = [
        header(
            "Integrated scientific results",
            "An overview of the inflammatory arthritis multi-omics investigation."
        ),

        clean("""
        ## Research overview

        Inflammatory arthritis involves heterogeneous immune,
        stromal and vascular responses across diseased tissue.
        Studying these processes at only one biological scale
        can obscure population-specific responses and the
        relationship between expression and genetic evidence.

        The Immune Genomics Atlas integrates public bulk
        transcriptomic, single-cell transcriptomic, statistical
        genetic, functional enrichment and regulatory evidence
        to examine these relationships.

        The objective is exploratory evidence synthesis rather
        than clinical diagnosis or causal target validation.

        ## Analytical framework

        The project combines:

        1. Bulk transcriptomic differential expression.
        2. Single-cell annotation and population composition.
        3. Sample-level differential abundance.
        4. Population-specific pseudobulk inference.
        5. Gene-set and pathway enrichment.
        6. Cross-study transcriptomic concordance.
        7. GWAS probability and MHC sensitivity analysis.
        8. Regulatory and genomic context integration.
        9. Exploratory candidate scoring and evidence ablation.
        10. Computational reproducibility and numerical validation.
        """),

        clean("""
        ![Research architecture](../results/overview/research_architecture.png)

        **Figure.** Overview of the integrated research architecture,
        showing the relationships between the major analytical
        components.
        """),

        clean("""
        ## Scientific findings at a glance

        | Research dimension | Principal finding |
        |---|---|
        | Primary bulk transcriptomics | 20,177 tested features across 140 RA and 25 healthy samples |
        | Single-cell atlas | 190,846 retained exploratory profiles across 14 sample-associated captures |
        | Balanced embedding | 14,000 selected training profiles |
        | Differential abundance | No primary population comparison survives BH correction at 5% |
        | Pseudobulk expression | Discovery counts are sensitive to statistical implementation |
        | Functional enrichment | 1,274 native discoveries reduced to 657 representative pathway records |
        | Statistical genetics | 13,297,690 eligible autosomal variant records |
        | Candidate prioritisation | 540 lineage records representing 458 unique genes |
        | Computational evidence | Fresh numerical reconstruction and historical replay verification |

        Counts from different modules represent different
        analytical units and must not be combined into a
        common sample size.

        ## Bulk transcriptomic evidence

        Extensive differential-expression evidence is observed
        in the primary rheumatoid arthritis versus healthy
        comparison. However, the number of discoveries depends
        on the method, tested feature universe and minimum-effect
        criterion.

        This supports a broad transcriptional difference within
        the analysed cohort, not a universal disease signature
        or a directly transferable diagnostic classifier.
        """),

        figure(
            "bulk_transcriptomics",
            "H02_Bulk_directional_consensus",
            """
            Cross-method bulk differential-expression agreement.
            Agreement should be interpreted with respect to the
            jointly evaluable feature families and thresholds.
            """
        ),

        clean("""
        ## Single-cell evidence

        Broad and strict annotation schemes produce different
        levels of assignment certainty. The retained cell
        profiles are nested within sample-associated captures,
        and independent donor identity is not fully certified.

        Healthy controls were acquired from a different study.
        Consequently, disease and study effects cannot be
        separated reliably in the cross-study healthy comparison.

        The primary RA versus PsA analysis provides a more
        directly comparable within-study contrast.
        """),

        figure(
            "single_cell_atlas",
            "S02_Atlas_annotation_fractions",
            """
            Broad and strict marker-supported annotation fractions.
            Changes reflect the annotation policy and must not
            automatically be interpreted as biological depletion.
            """
        ),

        clean("""
        ## Genetic and regulatory context

        A substantial proportion of genome-wide significant
        GWAS records falls within the broad MHC interval.
        This concentration is consistent with strong regional
        association and linkage structure, but does not identify
        independent causal loci.

        Regulatory direction consistency and genomic proximity
        provide additional context. They do not establish
        a causal transcriptional regulatory mechanism.

        ## Candidate prioritisation

        The candidate ranking combines multiple evidence
        components. The contribution of each component depends
        on both nominal weighting and the observed distribution
        of the component scores.

        UBB and UBC remain in the top-ranked set across the
        evaluated ablation scenarios. Their ranking robustness
        is evidence about the scoring procedure, not validation
        of therapeutic efficacy.
        """),

        figure(
            "candidate_prioritisation",
            "I14_Candidate_ablation_rank_heatmap",
            """
            Candidate rank sensitivity across evaluated evidence
            perturbations. Persistent ranking is conditional
            on the available evidence and ranking policy.
            """
        ),

        clean("""
        ## Integrated interpretation

        The strongest contribution of this investigation is the
        explicit comparison of evidence across analytical scales,
        accompanied by sensitivity analysis and computational
        validation.

        Gene-level agreement across studies is relatively weak,
        while pathway-level summaries can exhibit stronger
        descriptive concordance. This may reflect aggregation of
        related biological signals, but differences in study
        contrast and feature definition prevent an interpretation
        as independent replication.

        ## Conclusions

        The project establishes a computational framework for
        examining inflammatory arthritis across transcriptomic
        and genetic evidence layers.

        Results identify exploratory patterns, demonstrate
        important model sensitivity and provide transparent
        evidence for future hypothesis-driven investigations.

        Independent cohorts, consistent donor metadata,
        orthogonal measurements and experimental validation
        are required before stronger biological or clinical
        conclusions can be justified.
        """),

        clean("""
        ## Detailed reports

        - [Bulk transcriptomic report](02_bulk_transcriptomic_report.md)
        - [Single-cell research report](03_single_cell_research_report.md)
        - [Statistical genetics report](04_statistical_genetics_report.md)
        - [Multi-omics integration report](05_multiomics_integration_report.md)
        - [Statistical robustness report](06_statistical_robustness_report.md)
        - [Reproducibility report](07_reproducibility_report.md)
        - [Research limitations](08_research_limitations.md)
        """)
    ]

    return finish(parts)


# =====================================================
# REPORT 02 — BULK TRANSCRIPTOMICS
# =====================================================

def bulk_report():

    module = "bulk_transcriptomics"

    return finish([

        header(
            "Bulk transcriptomic research report",
            "Differential expression, cohort structure and statistical robustness."
        ),

        clean("""
        ## Research question

        Which transcriptional differences distinguish rheumatoid
        arthritis from healthy controls, and how sensitive are
        the resulting discoveries to statistical methodology?

        ## Cohort and analytical design

        The primary analysis uses the GSE89408 transcriptomic
        resource. The reconstructed analytical cohort contains
        140 rheumatoid arthritis and 25 healthy samples.

        The primary design adjusts for age and sex and contains
        20,177 retained features.

        Cohort balance, library composition and expression
        availability remain important considerations.

        ## Statistical methods

        The analysis compares edgeR quasi-likelihood inference,
        limma-voom and DESeq2.

        Ordinary differential-expression tests address a
        zero-effect null hypothesis. Formal minimum-effect
        tests address whether the magnitude of the underlying
        effect exceeds a specified threshold.

        Filtering observed effect estimates after significance
        testing is not equivalent to formal minimum-effect
        hypothesis testing.

        ## Discovery evidence

        The historical primary edgeR analysis identifies
        14,885 FDR-significant features.

        The following executed numerical outputs describe the
        formal inference families and their discovery fractions.
        The denominators differ where features are unavailable
        for a particular method.
        """),

        notebook_evidence(
            module,
            ["Method-specific discovery fractions"]
        ),

        figure(
            module,
            "H01_Bulk_formal_minimum_effect",
            """
            Method-specific discovery evidence across formal
            minimum-effect criteria. Increasing the effect
            threshold changes the statistical question.
            """
        ),

        figure(
            module,
            "H03_Observed_vs_formal_effect",
            """
            Comparison between observed effect-size filtering
            and formal minimum-effect inference. These
            procedures must not be treated as interchangeable.
            """
        ),

        clean("""
        ## Cross-method agreement

        Agreement between statistical methods is assessed
        using the intersection and union of discovery sets
        and Spearman correlation of estimated effects.

        A high effect correlation does not require identical
        statistical significance decisions.
        """),

        notebook_evidence(
            module,
            ["Independent reconstruction of method agreement"]
        ),

        figure(
            module,
            "H02_Bulk_directional_consensus",
            """
            Cross-method discovery and direction agreement
            across the evaluated effect criteria.
            """
        ),

        clean("""
        ## Cohort imbalance and secondary comparisons

        Differences in age, sex and sequencing-related
        quantities can affect cross-sectional inference.
        Adjustment reduces specific measured confounding
        but does not establish causal identification.
        """),

        notebook_evidence(
            module,
            ["Cohort imbalance and secondary contrasts"]
        ),

        figure(
            module,
            "H09_Cohort_balance",
            """
            Covariate and library composition summaries for
            assessing the balance of the primary comparison.
            """
        ),

        figure(
            module,
            "H12_Early_established_RA_concordance",
            """
            Concordance of early and established RA expression
            contrasts. Shared controls and cross-sectional
            categories limit independence and temporal interpretation.
            """
        ),

        clean("""
        ## Interpretation

        The bulk data contain substantial differential-expression
        evidence. However, the proportion of significant features
        should be interpreted conditional on the analysed cohort,
        statistical model, normalization and available feature
        universe.

        Fractional expression counts require explicit attention
        to method-specific input handling.

        Large estimated effects can arise in sparse expression
        settings, where estimates may have substantial uncertainty.

        ## Conclusions

        The bulk investigation supports a broad difference in
        expression profiles within the analysed rheumatoid
        arthritis comparison. Stronger evidence requires
        independent cohorts, consistent covariate information
        and robust cross-study replication.
        """)

    ], [module])


# =====================================================
# REPORT 03 — SINGLE-CELL RESEARCH
# =====================================================

def single_cell_report():

    atlas = "single_cell_atlas"
    abundance = "differential_abundance"
    pb = "pseudobulk_expression"

    return finish([

        header(
            "Single-cell research report",
            "Cellular composition, annotation uncertainty and sample-level inference."
        ),

        clean("""
        ## Research question

        How do synovial cellular populations and population-specific
        expression patterns differ across inflammatory arthritis
        groups, and what level of evidence supports these differences?

        ## Data and analytical scope

        The single-cell investigation uses GSE200815 and GSE246416.

        The exploratory atlas retains 190,846 profiles across
        14 sample-associated captures. A balanced embedding
        training representation contains 14,000 selected profiles.

        The original profiles must not be treated as independent
        biological replicates. Statistical inference is performed
        at the available sample-associated level.

        ## Profile composition
        """),

        notebook_evidence(
            atlas,
            ["Retained profile and training composition"]
        ),

        figure(
            atlas,
            "UMAP_provisional_cell_types",
            """
            Exploratory low-dimensional representation of
            provisional cell annotations. Separation within
            the embedding is not a statistical test of disease
            association or proof of distinct biological lineages.
            """
        ),

        clean("""
        ## Annotation uncertainty

        Broad cluster-level assignments and strict marker-supported
        assignments answer different questions. Strict evidence
        criteria can leave a substantial number of profiles unresolved.
        """),

        notebook_evidence(
            atlas,
            ["Annotation uncertainty"]
        ),

        figure(
            atlas,
            "S02_Atlas_annotation_fractions",
            """
            Changes in annotation fractions under broad and
            strict assignment policies.
            """
        ),

        clean("""
        ## Differential abundance

        The primary RA versus PsA abundance analysis compares
        sample-associated population fractions.

        With four RA and five PsA samples, there are 126
        possible allocations of group labels under the
        specified permutation design.

        Exact permutation inference and BH adjustment account
        for the finite allocation space and multiplicity.
        """),

        notebook_evidence(
            abundance,
            [
                "Exact permutation probability reconstruction",
                "Independent BH adjustment and effect summary"
            ]
        ),

        figure(
            abundance,
            "A01_Differential_abundance_effects",
            """
            RA minus PsA population abundance differences.
            Descriptive direction and magnitude must be
            distinguished from statistically established effects.
            """
        ),

        clean("""
        No primary differential abundance finding survives
        BH adjustment at the 5% threshold.

        The absence of significant discoveries does not establish
        biological equivalence between disease groups.

        ## Population-specific expression

        Pseudobulk expression aggregates profiles within
        sample-associated populations before model fitting.

        This avoids treating individual profiles as independent
        replicates, while leaving limitations related to the
        number and identity of biological samples.

        Modern and legacy edgeR quasi-likelihood implementations
        are compared to identify implementation-sensitive results.
        """),

        notebook_evidence(
            pb,
            ["Controlled QL implementation comparison"]
        ),

        figure(
            pb,
            "G03_QL_discovery_sensitivity",
            """
            Variation in discovery counts across the compared
            quasi-likelihood statistical implementations.
            """
        ),

        clean("""
        ## Exploratory TMEM196 evidence

        TMEM196 exhibits a negative reported expression effect
        in the investigated contrast across several valid models.

        Statistical significance, however, is sensitive to
        implementation and multiple-testing scope.
        """),

        notebook_evidence(
            pb,
            [
                "TMEM196 effect direction and statistical evidence",
                "Biological sample support"
            ]
        ),

        figure(
            pb,
            "T02_TMEM196_exact_model_evidence",
            """
            Model-specific TMEM196 expression evidence,
            preserving distinctions between local and pooled
            multiple-testing families.
            """
        ),

        clean("""
        ## Interpretation and conclusions

        The single-cell atlas provides a structured exploratory
        description of synovial cellular heterogeneity.

        Annotation uncertainty, limited sample support and
        model sensitivity remain substantial. Healthy controls
        originate from another study, preventing a straightforward
        interpretation of cross-study differences as disease effects.

        The reported population-level findings are appropriate
        for hypothesis generation and independent investigation,
        rather than clinical biomarker classification.
        """)

    ], [atlas, abundance, pb])


# =====================================================
# REPORT 04 — STATISTICAL GENETICS
# =====================================================

def genetics_report():

    module = "statistical_genetics"

    return finish([

        header(
            "Statistical genetics research report",
            "GWAS probability reconstruction, genomic inflation and MHC sensitivity."
        ),

        clean("""
        ## Research question

        How do numerical representation and the major
        histocompatibility complex influence the interpretation
        of rheumatoid arthritis genome-wide association results?

        ## Data source and scope

        The source-wide analysis uses GWAS summary statistics
        associated with accession GCST90132223.

        The numerical audit includes 13,297,690 eligible
        autosomal variant records. This source-wide scope differs
        from earlier historical filtered analyses.

        ## Numerical methods

        Very small association probabilities can underflow
        ordinary floating-point representations.

        Stable logarithmic transformations and Wald probability
        reconstruction are used to compare source-reported
        association evidence with reconstructed evidence.

        For a standard two-sided Wald test:

        - The test statistic is beta divided by its standard error.
        - The absolute statistic is compared with a standard normal distribution.
        - Logarithmic tail probabilities avoid direct numerical underflow.

        Reconstructed Wald probabilities need not reproduce
        probabilities derived from a different source-level
        statistical test exactly.

        ## Autosomal record inventory
        """),

        notebook_evidence(
            module,
            ["Autosomal record accounting"]
        ),

        figure(
            module,
            "I01_Manhattan_reported_full",
            """
            Genome-wide source-reported association evidence
            across the eligible autosomal record universe.
            Significant records must not be counted as independent loci.
            """
        ),

        clean("""
        ## MHC exclusion sensitivity

        The MHC interval contains a substantial proportion of
        genome-wide significant association records.

        Alternative exclusion boundaries are evaluated to
        demonstrate sensitivity to regional definition.
        """),

        notebook_evidence(
            module,
            ["MHC-excluded sensitivity"]
        ),

        figure(
            module,
            "I02_Manhattan_reported_MHC_excluded",
            """
            Source-reported genome-wide association evidence
            after exclusion of the specified MHC region.
            """
        ),

        clean("""
        ## Numerical probability agreement
        """),

        notebook_evidence(
            module,
            ["Reported versus reconstructed probabilities"]
        ),

        figure(
            module,
            "I07_GWAS_probability_agreement",
            """
            Agreement between reported and reconstructed
            logarithmic association probabilities. Discrepancies
            are not automatically evidence of erroneous source data.
            """
        ),

        figure(
            module,
            "I08_GWAS_genomic_inflation",
            """
            Genomic inflation summaries across the evaluated
            record sets and probability reconstruction methods.
            """
        ),

        clean("""
        ## Interpretation

        The strong MHC signal is a major component of the
        analysed association landscape.

        Genomic inflation cannot be attributed uniquely to
        population stratification: polygenicity, linkage
        structure and cohort characteristics may contribute.

        MHC exclusion is a sensitivity analysis, not a
        substitute for fine-mapping, conditional association
        analysis or ancestry-specific linkage modelling.

        ## Conclusions

        The statistical genetics investigation demonstrates
        the importance of stable numerical probabilities,
        explicit coordinate definitions and record-level
        accounting in genome-wide analysis.

        Genetic proximity and association evidence provide
        context for candidate prioritisation but do not establish
        causal genes or clinically actionable targets.
        """)

    ], [module])


# =====================================================
# REPORT 05 — MULTI-OMICS INTEGRATION
# =====================================================

def integration_report():

    enrichment = "functional_enrichment"
    cross = "cross_transcriptomic_integration"
    regulatory = "regulatory_genomics"
    candidate = "candidate_prioritisation"

    return finish([

        header(
            "Multi-omics integration report",
            "Functional enrichment, cross-study concordance and candidate prioritisation."
        ),

        clean("""
        ## Research question

        Can transcriptomic, functional and genetic evidence
        be integrated to produce interpretable and robust
        exploratory candidate priorities?

        ## Functional enrichment

        GSEA, ORA and CAMERA provide complementary views of
        pathway-level evidence. Their statistical assumptions
        and tested hypotheses differ.

        Native and pooled multiple-testing scopes are preserved.

        Redundancy reduction is used to organise overlapping
        gene sets without claiming that representative terms
        correspond to independent biological mechanisms.
        """),

        notebook_evidence(
            enrichment,
            [
                "Pathway redundancy reconstruction",
                "Method-specific pathway discovery fractions"
            ]
        ),

        figure(
            enrichment,
            "E01_Pathway_redundancy_reduction",
            """
            Native pathway discovery records compared with
            selected nonredundant representative records.
            """
        ),

        figure(
            enrichment,
            "E02_Myeloid_representative_pathways",
            """
            Representative pathway evidence for the myeloid
            population. The displayed terms are selected
            summaries rather than an independent testing family.
            """
        ),

        clean("""
        ## Cross-transcriptomic concordance

        Gene-level and pathway-level concordance are examined
        across the available bulk and single-cell comparisons.

        The underlying disease contrasts differ, so the
        correlation summaries are descriptive measures of
        agreement rather than independent replication tests.
        """),

        notebook_evidence(
            cross,
            ["Gene and pathway concordance"]
        ),

        figure(
            cross,
            "C02_Cross_study_pathway_concordance",
            """
            Pathway-level Spearman concordance across annotated
            populations and reference pathway databases.
            """
        ),

        clean("""
        ## Regulatory and genomic context

        Regulatory direction consistency, genetic association
        proximity and regulatory-element context are combined
        as supporting evidence layers.

        These layers are not necessarily statistically
        independent, and the absence of a resource-derived
        annotation does not establish absence of biological relevance.
        """),

        notebook_evidence(regulatory),

        figure(
            regulatory,
            "R02_Multiomics_evidence_coverage",
            """
            Coverage of individual regulatory and genetic
            context layers across candidate records.
            """
        ),

        clean("""
        ## Candidate scoring and robustness

        The integrated candidate framework contains 540
        lineage-associated records and 458 unique genes.

        Candidate priority depends on the evidence components,
        nominal weights, available context and ranking policy.

        Realised score composition is evaluated separately from
        the specified nominal component weights.
        """),

        notebook_evidence(
            candidate,
            ["Nominal versus realised score composition"]
        ),

        figure(
            candidate,
            "T01_Nominal_realised_score_contributions",
            """
            Nominal weights versus realised composite score
            contributions. These contributions describe the
            scoring system and are not biological feature importance.
            """
        ),

        clean("""
        ## Evidence ablation

        Individual evidence components are removed and
        remaining weights are renormalised under the
        evaluated perturbation policies.

        Candidate rank concordance and top-set overlap
        quantify the sensitivity of the resulting priorities.
        """),

        notebook_evidence(
            candidate,
            [
                "Independent ablation overlap reconstruction",
                "Candidates retained across ablations"
            ]
        ),

        figure(
            candidate,
            "I11_Active_ablation_top25_Jaccard",
            """
            Overlap between baseline and perturbed top-ranked
            candidate sets. Ties can affect the effective set size.
            """
        ),

        clean("""
        ## Conclusions

        Multi-omics integration provides a transparent approach
        to exploratory evidence synthesis and candidate ranking.

        The contribution of particular evidence components
        is uneven, and some components contribute little or
        no realised score information.

        Robust ranking across the evaluated scenarios improves
        understanding of the ranking procedure but does not
        validate a candidate as causal, disease-specific or
        therapeutically effective.
        """)

    ], [enrichment, cross, regulatory, candidate])


# =====================================================
# REPORT 06 — STATISTICAL ROBUSTNESS
# =====================================================

def robustness_report():

    module = "statistical_validation"

    return finish([

        header(
            "Statistical robustness report",
            "Numerical diagnostics, inference boundaries and sensitivity analysis."
        ),

        clean("""
        ## Purpose

        A scientific result is only interpretable when the
        statistical procedure, tested family, numerical behaviour
        and assumptions are explicit.

        This report consolidates the numerical safeguards
        applied to the published research.

        ## Multiple-testing control

        BH adjustment is interpreted within the corresponding
        family of hypotheses.

        Local population-specific adjustments are distinguished
        from pooled adjustments across prespecified populations
        or contrasts.

        Different families can yield different adjusted
        probabilities for the same underlying test statistic.

        ## Method-specific test availability

        Unavailable tests are not automatically nonsignificant
        tests. Denominator accounting must preserve unavailable,
        rejected and valid observations separately.
        """),

        notebook_evidence(
            module,
            [
                "Statistical execution status",
                "Unavailable DESeq2 tests"
            ]
        ),

        figure(
            "bulk_transcriptomics",
            "H08_DESeq2_test_availability",
            """
            Availability of DESeq2 inference across retained
            features. Missing test results require explicit
            accounting rather than silent replacement.
            """
        ),

        clean("""
        ## Minimum-effect statistical inference

        Observed fold-change thresholds describe estimates.
        Formal minimum-effect tests incorporate uncertainty
        into the decision about the underlying effect magnitude.

        The distinction is essential when interpreting
        biologically meaningful expression differences.
        """),

        figure(
            "bulk_transcriptomics",
            "H03_Observed_vs_formal_effect",
            """
            Differences between post hoc observed-effect
            filtering and formal minimum-effect inference.
            """
        ),

        clean("""
        ## Numerical failure handling

        Probability values outside the valid interval from
        zero to one are numerical failures.

        The affected pseudobulk test families were excluded
        from valid inference rather than clipping the invalid
        values or selectively retaining favourable results.
        """),

        figure(
            "pseudobulk_expression",
            "G05_Numerical_failure_diagnostics",
            """
            Diagnostics documenting numerical failures in
            evaluated statistical test families.
            """
        ),

        clean("""
        ## Candidate score sensitivity

        Candidate rankings can be sensitive to the definition
        and availability of underlying evidence components.

        Nominal weighting, realised contribution and rank
        robustness are distinct quantities.

        Candidate ranking stability should not be interpreted
        as a calibrated probability of biological validity.

        ## Computational validation evidence
        """),

        notebook_evidence(
            module,
            ["Validation record inventory"]
        ),

        clean("""
        ## Interpretation

        Statistical sensitivity is an important result in its own
        right. A model-dependent conclusion should remain
        explicitly model-dependent in the scientific narrative.

        Recorded numerical agreement demonstrates consistency
        of specified computations, not the correctness of every
        biological assumption.

        ## Conclusions

        The published analysis provides transparent statistical
        safeguards and distinguishes verified computations,
        unavailable inference and rejected numerical results.

        These boundaries improve interpretability and prevent
        stronger biological conclusions than the data support.
        """)

    ], [module])


# =====================================================
# REPORT 07 — REPRODUCIBILITY
# =====================================================

def reproducibility_report():

    status = json.loads(
        (ROOT / "containers/validation_status.json").read_text()
    )

    assert status["isolated_execution_bundle"] == "PASS"

    assert status["bundle_file_identity"] == "PASS"

    assert status["notebook_deterministic_reexecution"] == "PASS"

    lines = [
        "| Validation dimension | Recorded status |",
        "|---|---|"
    ]

    for key, value in status.items():

        label = key.replace("_", " ").capitalize()

        lines.append(f"| {label} | `{value}` |")

    return finish([

        header(
            "Computational reproducibility report",
            "Source provenance, numerical reconstruction and portable execution."
        ),

        clean("""
        ## Reproducibility framework

        The repository separates original-source acquisition,
        analytical input reconstruction, statistical model
        reproduction, published derived evidence and
        presentation infrastructure.

        Different reproducibility checks support different
        levels of confidence.

        A reproduced summary calculation is not equivalent to
        a reproduced model fit, and a reproduced model fit
        is not equivalent to reconstructing the complete
        raw-data-to-results pipeline.

        ## Recorded scientific validation

        | Validation area | Recorded result |
        |---|---|
        | Canonical numerical reconstruction | 70/70 checks passed |
        | Statistical model reconstruction | 87/87 checks passed |
        | Primary bulk model benchmarks | 7/7 passed |
        | Bulk upstream input reconstruction | 17/17 comparisons passed |
        | Original single-cell archives | 2/2 verified |
        | Archive member comparisons | 47/47 passed |
        | Sparse matrix dimensions | 14/14 verified |
        | Historical single-cell report consistency | 26/26 passed |
        | Historical bulk replay stages | 11/11 verified |

        These results were obtained at earlier validation
        milestones and are documented in the corresponding
        reproducibility records.

        Historical checks are not represented as fresh full
        model executions by this report.

        ## Scientific source and environment documentation

        - [Acquisition instructions](../reproducibility/ACQUISITION.md)
        - [Source acquisition manifest](../reproducibility/acquisition_manifest.tsv)
        - [Canonical numerical reconstruction](../reproducibility/canonical/README.md)
        - [Primary model reproduction](../reproducibility/models/README.md)
        - [Upstream source verification](../reproducibility/upstream/README.md)
        - [Reference resource status](../reproducibility/reference_resource_status.tsv)
        - [Validation scope](../reproducibility/validation_scope.tsv)

        ## Dashboard implementation

        The research dashboard provides direct access to
        ten scientific modules, 53 PNG images and 71 numerical
        evidence tables.

        The original files are accessed through an explicit
        scientific inventory containing checksums, dimensions
        and table schemas.

        The restricted local server passed five automated
        validation tests covering published asset delivery,
        source identity and private file access restrictions.

        Browser-level interaction testing remains a separate task.

        ## Research notebooks

        Ten notebooks contain 36 executed Python code cells.

        Stored outputs were produced by the repository's
        standard-library execution builder, and deterministic
        re-execution was verified.

        These notebooks reconstruct derived numerical evidence
        without fitting new biological models.

        ## Portable execution infrastructure

        The isolated host-tested bundle includes published
        evidence, notebooks and the dashboard application.

        It excludes raw datasets, Git history, credentials
        and historical scratch directories.

        Its file inventory is explicitly recorded and
        verified using SHA256 checksums.
        """),

        "\n".join(lines),

        clean("""
        ## Reproduce the available infrastructure checks

        From the repository root:

        ```bash
        python3 notebooks/build_notebooks.py --check
        python3 -m unittest discover -s notebooks/tests -v
        python3 -m unittest discover -s dashboard/tests -v
        python3 reproducibility/reproduce.py --module verify
        ```

        Additional instructions are available in the
        [dashboard](../dashboard/README.md),
        [notebooks](../notebooks/README.md) and
        [container infrastructure](../containers/README.md)
        directories.

        ## Remaining limitations

        Independent installation of the complete original
        analytical environment has not been verified.

        Complete upstream single-cell reconstruction remains
        incomplete. The Docker specification has not been
        executed using an actual container engine.

        Some historical reference-resource releases remain
        partially resolved.

        ## Conclusions

        The repository provides extensive computational
        evidence and explicit validation boundaries.

        It is designed to support further reproducible
        investigation without overstating the completeness
        of the original analytical reconstruction.
        """)

    ])


# =====================================================
# REPORT 08 — RESEARCH LIMITATIONS
# =====================================================

def limitations_report():

    return finish([

        header(
            "Research limitations and future directions",
            "Scientific interpretation boundaries and priorities for further investigation."
        ),

        clean("""
        ## Overview

        The project provides exploratory computational
        evidence across transcriptomic, genetic and regulatory
        datasets.

        Its findings must be interpreted in relation to the
        original study designs, available metadata, statistical
        models and reference resources.

        ## Study design and cohort differences

        The bulk investigation is observational and
        cross-sectional.

        Age and sex adjustment addresses specific measured
        covariates but does not remove all potential confounding.

        Early and established rheumatoid arthritis are
        cross-sectional categories and do not establish a
        longitudinal progression trajectory.

        ## Single-cell biological replication

        Individual retained profiles are not independent
        biological replicates.

        Sample-associated captures are used for aggregation,
        while complete donor independence is not certified.

        Healthy controls originate from a separate study.
        Disease and study differences are therefore confounded
        in the corresponding cross-study comparisons.

        ## Annotation uncertainty

        Cell labels depend on cluster structure, marker
        selection, reference information and assignment policy.

        Broad annotations can overstate certainty, while
        strict criteria can leave a substantial number of
        profiles unresolved.

        Neither policy establishes definitive lineage identity
        without additional supporting evidence.

        ## Statistical power

        The sample-associated RA versus PsA comparisons
        contain relatively small groups.

        Limited biological sample size affects estimation
        uncertainty, multiple-testing power and the
        attainable resolution of permutation inference.

        Failure to reject a null hypothesis does not
        demonstrate equivalence.

        ## Differential-expression model sensitivity

        Statistical inference depends on expression filtering,
        normalization, dispersion estimation, test implementation
        and multiple-testing family.

        Different methods can provide consistent effect direction
        while producing different significance decisions.

        Invalid numerical test families are excluded and
        should not be reinterpreted as valid findings.

        ## Genetic interpretation

        GWAS records are not independent causal variants.

        Linkage disequilibrium, ancestry composition,
        association model assumptions and MHC-region structure
        influence the observed association landscape.

        Variant proximity does not identify a causal gene
        or prove a specific regulatory mechanism.

        ## Pathway interpretation

        Gene sets overlap and can share leading-edge genes.

        Pathway redundancy reduction improves presentation
        but does not guarantee statistical independence.

        Enrichment may reflect multiple correlated
        biological processes rather than a unique mechanism.

        ## Multi-omics integration

        Integrated evidence layers can overlap in source
        information and may not be independent.

        Cross-study contrasts are not identical.

        Correlation and direction agreement should therefore
        remain descriptive unless a suitable independent
        replication design is available.

        ## Candidate prioritisation

        Composite rankings are conditional on the selected
        evidence components, normalization and weighting.

        Robust ranking is not a calibrated probability
        of disease involvement or therapeutic efficacy.

        Neither TMEM196 nor highly ranked integrated
        candidates are clinically validated biomarkers or targets.

        ## Computational reproducibility

        Historical replay evidence and fresh numerical
        reconstruction support selected analytical components.

        The project does not establish a completely
        independently installed raw-data-to-results workflow.

        Container execution, complete upstream single-cell
        reconstruction and some reference releases remain
        incompletely verified.

        ## Data governance and source attribution

        External resources retain their original attribution
        and applicable redistribution conditions.

        Computational checks and structural privacy screening
        do not constitute legal clearance or independent
        ethical review.

        ## Priorities for future research

        | Priority | Proposed investigation |
        |---|---|
        | Independent replication | Analyse additional independently collected arthritis cohorts |
        | Biological sample identity | Reconcile donor and capture metadata |
        | Cross-study integration | Use designs capable of separating study and disease effects |
        | Annotation validation | Compare marker-supported assignments with orthogonal reference evidence |
        | Expression validation | Investigate low-count candidates using independent measurements |
        | Genetic fine-mapping | Resolve association signals with ancestry-appropriate LD |
        | Regulatory mechanisms | Evaluate experimentally supported variant-to-gene relationships |
        | Portability | Validate independently installed environments and actual containers |

        ## Final interpretation

        The investigation is best positioned as a transparent
        exploratory computational research platform.

        Its value lies in structured multi-omics analysis,
        explicit statistical sensitivity and reproducibility
        evidence.

        Independent biological and experimental investigations
        are necessary before stronger scientific or clinical
        conclusions can be established.
        """)

    ])


# =====================================================
# BUILD AND VALIDATE REPORT COLLECTION
# =====================================================

REPORT_SPECS = [
    (
        "01_integrated_scientific_results.md",
        "Integrated scientific results",
        integrated_report
    ),
    (
        "02_bulk_transcriptomic_report.md",
        "Bulk transcriptomic research",
        bulk_report
    ),
    (
        "03_single_cell_research_report.md",
        "Single-cell research",
        single_cell_report
    ),
    (
        "04_statistical_genetics_report.md",
        "Statistical genetics",
        genetics_report
    ),
    (
        "05_multiomics_integration_report.md",
        "Multi-omics integration",
        integration_report
    ),
    (
        "06_statistical_robustness_report.md",
        "Statistical robustness",
        robustness_report
    ),
    (
        "07_reproducibility_report.md",
        "Computational reproducibility",
        reproducibility_report
    ),
    (
        "08_research_limitations.md",
        "Research limitations",
        limitations_report
    )
]


def verify_sources():

    records = [INVENTORY["overview"]]

    for module in INVENTORY["modules"]:
        records.extend(module["figures"])
        records.extend(module["tables"])

    for item in records:

        assert sha256(
            ROOT / item["path"]
        ) == item["sha256"], item["path"]

    print("PASS: Original scientific source integrity")


def write_or_check(path, content, check):

    if check:

        assert path.read_text(
            encoding="utf-8"
        ) == content, path

    else:

        path.write_text(
            content,
            encoding="utf-8"
        )


def build(check=False):

    verify_sources()

    manifest = []

    for filename, title, builder in REPORT_SPECS:

        content = builder()

        path = REPORTS / filename

        write_or_check(path, content, check)

        images = re.findall(
            r"!\[[^\]]*\]\(([^)]+)\)",
            content
        )

        manifest.append({
            "report": filename,
            "title": title,
            "words": len(content.split()),
            "embedded_png_figures": len(images),
            "sha256": hashlib.sha256(
                content.encode("utf-8")
            ).hexdigest()
        })

        print(
            "PASS:", filename,
            "| figures:", len(images),
            "| words:", len(content.split())
        )

    index = [
        "# Integrated scientific research reports",
        "",
        "**Immune Genomics Atlas — Mrinalini Gupta**",
        "",
        "This collection consolidates the published exploratory",
        "research into scientific reports, with original figures,",
        "executed numerical evidence and methodological interpretation.",
        "",
        "The reports are readable directly on GitHub. They are",
        "not submitted manuscripts or peer-reviewed publications.",
        "",
        "## Research reports",
        "",
        "| Report | Embedded scientific figures |",
        "|---|---:|"
    ]

    for item in manifest:

        index.append(
            f"| [{item['title']}]({item['report']}) | "
            f"{item['embedded_png_figures']} |"
        )

    index.extend([
        "",
        "## Rebuild and verify",
        "",
        "From the repository root:",
        "",
        "```bash",
        "python3 reports/build_reports.py",
        "python3 reports/build_reports.py --check",
        "python3 -m unittest discover -s reports/tests -v",
        "```",
        "",
        "Reports reference existing PNG images rather than",
        "creating duplicate figure files.",
        "",
        "Numerical output blocks are obtained from executed",
        "scientific notebooks. Narrative interpretations are",
        "maintained explicitly in the report generator.",
        "",
        "## Supporting research infrastructure",
        "",
        "- [Original results](../results/README.md)",
        "- [Interactive dashboard](../dashboard/README.md)",
        "- [Executed notebooks](../notebooks/README.md)",
        "- [Container infrastructure](../containers/README.md)",
        "- [Reproducibility documentation](../reproducibility/README.md)",
        "- [Report manifest](report_manifest.json)",
        "",
        "No new statistical models are fitted during report generation."
    ])

    write_or_check(
        REPORTS / "README.md",
        "\n".join(index) + "\n",
        check
    )

    manifest_content = json.dumps(
        manifest,
        indent=2,
        ensure_ascii=False
    ) + "\n"

    write_or_check(
        REPORTS / "report_manifest.json",
        manifest_content,
        check
    )

    print("\nReports:", len(manifest))

    print(
        "Total report words:",
        sum(item["words"] for item in manifest)
    )

    print(
        "Embedded figure references:",
        sum(item["embedded_png_figures"] for item in manifest)
    )


if __name__ == "__main__":

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--check",
        action="store_true"
    )

    args = parser.parse_args()

    build(check=args.check)
