
options(warn = 1, digits = 15)

.libPaths(
    c(Sys.getenv("IGA_R_LIBRARY"), .Library),
    include.site = FALSE
)

library(ggplot2)

root <- Sys.getenv("ROOT")
out <- Sys.getenv("OUT")

scratch <- file.path(root, "scratch")
results <- file.path(out, "results")

alpha <- .05

blue <- "#2166AC"
orange <- "#D55E00"
green <- "#007F73"
grey <- "#B6C1CB"

theme_set(
    theme_classic(base_size = 12) +
    theme(
        plot.title = element_text(face = "bold"),
        plot.subtitle = element_text(
            size = 10,
            colour = "#555555"
        ),
        plot.caption = element_text(
            size = 9,
            hjust = 0
        ),
        legend.position = "bottom",
        strip.background = element_blank(),
        strip.text = element_text(face = "bold"),
        plot.margin = margin(12, 20, 12, 12)
    )
)

read_table <- function(p) {

    stopifnot(file.exists(p))

    read.delim(
        p,
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
}

save_table <- function(x, section, name) {

    write.table(
        x,
        file.path(
            results,
            section,
            "tables",
            paste0(name, ".tsv")
        ),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE,
        na = "NA"
    )
}

save_plot <- function(p, section, name,
                      w = 11, h = 6) {

    for (ext in c("png", "pdf")) {

        ggsave(
            file.path(
                results,
                section,
                "figures",
                paste0(name, ".", ext)
            ),
            plot = p,
            width = w,
            height = h,
            dpi = 400,
            bg = "white"
        )
    }

    cat("FIGURE:", section, name, "\n")
}

status <- list()

safe_module <- function(name, expr) {

    z <- tryCatch({

        force(expr)

        data.frame(
            module = name,
            status = "PASS",
            detail = ""
        )

    }, error = function(e) {

        data.frame(
            module = name,
            status = "WITHHELD",
            detail = conditionMessage(e)
        )
    })

    status[[length(status) + 1]] <<- z

    write.table(
        do.call(rbind, status),
        file.path(
            out,
            "provenance",
            "additional_analysis_status.tsv"
        ),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )

    print(z)
}

# ==================================================
# 1. DIFFERENTIAL ABUNDANCE
# ==================================================

safe_module("Differential_abundance_figures", {

    section <- "differential_abundance"

    folder <- file.path(
        scratch,
        "real-synovial-differential-abundance-QnYVudMo"
    )

    a <- read_table(
        file.path(
            folder,
            "primary_B2_abundance_results.tsv"
        )
    )

    stopifnot(
        nrow(a) == 6,
        !anyDuplicated(a$annotation),
        all(a$RA_samples == 4),
        all(a$PsA_samples == 5),
        all(is.finite(
            a$RA_minus_PsA_difference_pp
        )),
        all(a$BH_FDR >= 0 & a$BH_FDR <= 1)
    )

    stopifnot(
        sum(a$BH_FDR < alpha) == 0,
        max(abs(
            p.adjust(
                a$exact_permutation_pvalue,
                "BH"
            ) - a$BH_FDR
        )) < 1e-8
    )

    a$population <- factor(
        a$annotation,
        levels = a$annotation[
            order(
                a$RA_minus_PsA_difference_pp
            )
        ]
    )

    p <- ggplot(
        a,
        aes(
            RA_minus_PsA_difference_pp,
            population
        )
    ) +
        geom_vline(
            xintercept = 0,
            linetype = 2,
            colour = "grey50"
        ) +
        geom_segment(
            aes(
                x = leave_one_out_min_pp,
                xend = leave_one_out_max_pp,
                yend = population
            ),
            linewidth = 1.2,
            colour = grey
        ) +
        geom_point(
            size = 4,
            colour = blue
        ) +
        geom_text(
            aes(
                label = sprintf(
                    "%+.2f pp",
                    RA_minus_PsA_difference_pp
                )
            ),
            nudge_y = .22,
            size = 3.5
        ) +
        scale_y_discrete(
            expand = expansion(add = .6)
        ) +
        labs(
            title =
                "Synovial cell-population abundance differences",
            subtitle =
                "RA versus PsA; four and five biological samples",
            x =
                "RA minus PsA mean abundance (percentage points)",
            y = NULL,
            caption = paste(
                "Points: observed effects.",
                "Lines: leave-one-sample-out ranges,",
                "not confidence intervals.",
                "No population has BH FDR below 0.05."
            )
        )

    save_plot(
        p,
        section,
        "A01_Differential_abundance_effects"
    )

    permutation <- read_table(
        file.path(
            folder,
            "complete_permutation_distributions.tsv"
        )
    )

    primary_arm <- unique(a$arm)

    stopifnot(length(primary_arm) == 1)

    permutation <- permutation[
        permutation$arm == primary_arm,
    ]

    stopifnot(
        nrow(permutation) == 756,
        all(
            table(permutation$annotation) == 126
        ),
        !anyDuplicated(
            permutation[
                ,
                c("annotation", "allocation_id")
            ]
        )
    )

    observed <- a[
        ,
        c(
            "annotation",
            "RA_minus_PsA_difference_pp",
            "exact_permutation_pvalue"
        )
    ]

    observed$panel <- paste0(
        observed$annotation,
        "\np = ",
        sprintf(
            "%.3f",
            observed$exact_permutation_pvalue
        )
    )

    permutation$panel <- observed$panel[
        match(
            permutation$annotation,
            observed$annotation
        )
    ]

    stopifnot(!anyNA(permutation$panel))

    permutation$absolute_effect <-
        abs(permutation$permuted_effect_pp)

    permutation$observed_absolute_effect <-
        abs(
            observed$RA_minus_PsA_difference_pp[
                match(
                    permutation$annotation,
                    observed$annotation
                )
            ]
        )

    permutation$extreme <-
        permutation$absolute_effect >=
        permutation$observed_absolute_effect - 1e-10

    check <- aggregate(
        extreme ~ annotation,
        permutation,
        mean
    )

    idx <- match(
        check$annotation,
        a$annotation
    )

    stopifnot(
        max(abs(
            check$extreme -
            a$exact_permutation_pvalue[idx]
        )) < 1e-8
    )

    save_table(
        check,
        section,
        "permutation_probability_verification"
    )

    p <- ggplot(
        permutation,
        aes(permuted_effect_pp)
    ) +
        geom_histogram(
            bins = 18,
            fill = "#91AEC7",
            colour = "white"
        ) +
        geom_vline(
            data = observed,
            aes(
                xintercept =
                    RA_minus_PsA_difference_pp
            ),
            colour = orange,
            linewidth = 1
        ) +
        geom_vline(
            data = observed,
            aes(
                xintercept =
                    -RA_minus_PsA_difference_pp
            ),
            colour = orange,
            linewidth = .7,
            linetype = 3
        ) +
        facet_wrap(
            ~panel,
            scales = "free_x",
            ncol = 3
        ) +
        labs(
            title =
                "Exact differential-abundance permutation distributions",
            subtitle =
                "126 biological-sample allocations per population",
            x =
                "Permuted RA minus PsA effect (percentage points)",
            y = "Allocation count",
            caption = paste(
                "Solid orange: observed effect.",
                "Dotted orange: reflected effect.",
                "Two-sided absolute-effect permutation tests."
            )
        )

    save_plot(
        p,
        section,
        "A02_Exact_permutation_distributions",
        13, 8
    )

    pvalues <- rbind(
        data.frame(
            annotation = a$annotation,
            method = "Exact permutation p",
            probability =
                a$exact_permutation_pvalue
        ),
        data.frame(
            annotation = a$annotation,
            method = "BH FDR",
            probability = a$BH_FDR
        )
    )

    p <- ggplot(
        pvalues,
        aes(
            probability,
            annotation,
            colour = method
        )
    ) +
        geom_vline(
            xintercept = .05,
            linetype = 2
        ) +
        geom_point(
            size = 3.5,
            position = position_dodge(.45)
        ) +
        geom_text(
            aes(
                label = sprintf(
                    "%.3f",
                    probability
                )
            ),
            position = position_dodge(.45),
            hjust = -.2,
            size = 3.2
        ) +
        scale_colour_manual(
            values = c(
                "Exact permutation p" = blue,
                "BH FDR" = orange
            )
        ) +
        scale_x_continuous(
            limits = c(0, 1),
            labels = function(x) {
                sprintf("%.2f", x)
            }
        ) +
        labs(
            title =
                "Differential-abundance statistical evidence",
            subtitle =
                "Six prespecified population comparisons",
            x = "Probability or adjusted probability",
            y = NULL,
            colour = NULL,
            caption =
                "No population meets the 5% BH FDR threshold."
        )

    save_plot(
        p,
        section,
        "A03_Differential_abundance_probabilities"
    )
})

# ==================================================
# 2. FUNCTIONAL ENRICHMENT
# ==================================================

safe_module("Functional_pathway_figures", {

    section <- "functional_enrichment"

    source <- file.path(
        scratch,
        "stage19d-model-resolution-azpWF3",
        "local",
        "pathway_redundancy_audit.tsv"
    )

    pathways <- read_table(source)

    stopifnot(
        nrow(pathways) == 1274,
        all(
            c(
                "annotation",
                "database",
                "direction",
                "term_name",
                "NES",
                "status",
                "native_FDR",
                "pooled_FDR"
            ) %in% names(pathways)
        )
    )

    print(table(pathways$status))

    pathways$is_representative <-
        tolower(
            trimws(pathways$status)
        ) == "representative"

    stopifnot(
        sum(pathways$is_representative) == 657
    )

    pathways$record <- 1L

    all_summary <- aggregate(
        record ~ annotation + database,
        pathways,
        sum
    )

    representative_summary <- aggregate(
        is_representative ~ annotation + database,
        pathways,
        sum
    )

    names(all_summary)[3] <- "native_discoveries"

    names(representative_summary)[3] <-
        "representatives"

    summary <- merge(
        all_summary,
        representative_summary,
        by = c("annotation", "database")
    )

    summary$redundant <-
        summary$native_discoveries -
        summary$representatives

    stopifnot(
        sum(summary$native_discoveries) == 1274,
        sum(summary$representatives) == 657,
        sum(summary$redundant) == 617
    )

    save_table(
        summary,
        section,
        "pathway_redundancy_summary"
    )

    d <- rbind(
        data.frame(
            annotation = summary$annotation,
            database = summary$database,
            category = "Representative",
            pathways = summary$representatives
        ),
        data.frame(
            annotation = summary$annotation,
            database = summary$database,
            category = "Redundant",
            pathways = summary$redundant
        )
    )

    p <- ggplot(
        d,
        aes(
            annotation,
            pathways,
            fill = category
        )
    ) +
        geom_col(width = .65) +
        geom_text(
            aes(label = pathways),
            position = position_stack(vjust = .5),
            colour = "white",
            fontface = "bold",
            size = 3.5
        ) +
        facet_wrap(~database) +
        scale_fill_manual(
            values = c(
                Representative = blue,
                Redundant = "#8796A5"
            )
        ) +
        labs(
            title = "Functional pathway redundancy reduction",
            subtitle =
                "1,274 native discoveries; 657 representative pathways",
            x = NULL,
            y = "Pathway records",
            fill = NULL,
            caption = paste(
                "Representatives selected using reference-membership overlap.",
                "They are not statistically independent discoveries."
            )
        )

    save_plot(
        p,
        section,
        "E01_Pathway_redundancy_reduction",
        12, 6
    )

    rep <- pathways[
        pathways$is_representative,
    ]

    # Prefer pooled-supported representatives,
    # then native FDR and absolute NES.

    rep$pooled_supported <-
        !is.na(rep$pooled_FDR) &
        rep$pooled_FDR < alpha

    groups <- split(
        rep,
        interaction(
            rep$annotation,
            rep$database,
            rep$direction,
            drop = TRUE
        )
    )

    selected <- do.call(
        rbind,
        lapply(
            groups,
            function(z) {

                z <- z[
                    order(
                        !z$pooled_supported,
                        z$native_FDR,
                        -abs(z$NES),
                        z$term_id
                    ),
                ]

                head(z, 3)
            }
        )
    )

    selected <- selected[
        is.finite(selected$NES),
    ]

    selected$display <- paste0(
        selected$term_name,
        " [",
        selected$term_id,
        "]"
    )

    selected$display <- vapply(
        selected$display,
        function(s) {
            paste(
                strwrap(s, width = 48),
                collapse = "\n"
            )
        },
        character(1)
    )

    save_table(
        selected[
            ,
            c(
                "annotation",
                "database",
                "direction",
                "term_id",
                "term_name",
                "NES",
                "native_FDR",
                "pooled_FDR",
                "pooled_supported"
            )
        ],
        section,
        "selected_representative_pathways"
    )

    p <- ggplot(
        selected,
        aes(
            NES,
            reorder(display, NES),
            colour = NES > 0,
            shape = pooled_supported
        )
    ) +
        geom_vline(
            xintercept = 0,
            linetype = 2,
            colour = "grey60"
        ) +
        geom_point(size = 3) +
        facet_grid(
            annotation ~ database,
            scales = "free_y",
            space = "free_y"
        ) +
        scale_colour_manual(
            values = c(
                "TRUE" = orange,
                "FALSE" = blue
            ),
            labels = c(
                "TRUE" = "Positive NES",
                "FALSE" = "Negative NES"
            )
        ) +
        scale_shape_manual(
            values = c(
                "TRUE" = 16,
                "FALSE" = 1
            )
        ) +
        labs(
            title =
                "Representative synovial pathway enrichment",
            subtitle =
                "Up to three representatives per direction and analysis group",
            x = "Normalised enrichment score",
            y = NULL,
            colour = NULL,
            shape = "Pooled FDR < 0.05",
            caption = paste(
                "Descriptive display of selected representative pathways.",
                "Selection prioritises pooled support and native FDR."
            )
        ) +
        theme(
            axis.text.y = element_text(
                size = 7
            )
        )

    save_plot(
        p,
        section,
        "E02_Representative_pathway_enrichment",
        18, 14
    )

    source <- file.path(
        scratch,
        "real-synovial-cross-transcriptomic-integration-pfkX8ibE",
        "integrated_bulk_single_cell_pathway_evidence.tsv.gz"
    )

    z <- read_table(source)

    z <- z[
        z$arm == "B2" &
        z$ranking_type == "native_edgeR",
    ]

    stopifnot(nrow(z) == 17462)

    is_sig <- function(v) {
        !is.na(v) & v < alpha
    }

    metrics <- c(
        FDR = "Native GSEA",
        pooled_primary_GSEA_FDR =
            "Pooled GSEA",
        CAMERA_FDR = "CAMERA",
        limma_GSEA_FDR = "limma GSEA",
        directional_ORA_FDR = "Directional ORA"
    )

    summary <- do.call(
        rbind,
        lapply(
            split(
                z,
                interaction(
                    z$annotation,
                    z$database,
                    drop = TRUE
                )
            ),
            function(x) {

                do.call(
                    rbind,
                    lapply(
                        names(metrics),
                        function(field) {

                            data.frame(
                                annotation =
                                    x$annotation[1],
                                database =
                                    x$database[1],
                                method =
                                    unname(
                                        metrics[field]
                                    ),
                                records = nrow(x),
                                evaluable = sum(
                                    is.finite(x[[field]])
                                ),
                                discoveries = sum(
                                    is_sig(x[[field]])
                                )
                            )
                        }
                    )
                )
            }
        )
    )

    stopifnot(
        sum(
            summary$discoveries[
                summary$method == "Native GSEA"
            ]
        ) == 1274
    )

    save_table(
        summary,
        section,
        "pathway_method_evidence_summary"
    )

    p <- ggplot(
        summary,
        aes(
            method,
            discoveries,
            fill = annotation
        )
    ) +
        geom_col(
            position = position_dodge(.85),
            width = .75
        ) +
        facet_wrap(~database) +
        scale_fill_manual(
            values = c(
                Endothelial = blue,
                Fibroblast = orange,
                Myeloid = green
            )
        ) +
        labs(
            title =
                "Functional enrichment across analytical frameworks",
            subtitle =
                "Biological-sample synovial expression analyses",
            x = NULL,
            y = "FDR-supported pathway records",
            fill = NULL,
            caption = paste(
                "Methods differ in hypotheses and available records.",
                "Discovery counts are not direct measures of biological validity."
            )
        ) +
        theme(
            axis.text.x = element_text(
                angle = 35,
                hjust = 1
            )
        )

    save_plot(
        p,
        section,
        "E03_Pathway_method_comparison",
        13, 6
    )
})

# ==================================================
# 3. CROSS-TRANSCRIPTOMIC INTEGRATION
# ==================================================

safe_module("Cross_transcriptomic_figures", {

    section <- "cross_transcriptomic_integration"

    folder <- file.path(
        scratch,
        "real-synovial-cross-transcriptomic-integration-pfkX8ibE"
    )

    z <- read_table(
        file.path(
            folder,
            "integrated_bulk_single_cell_gene_evidence.tsv.gz"
        )
    )

    stopifnot(nrow(z) == 100614)

    valid <- tolower(
        as.character(z$comparable_tested_gene)
    ) %in% c("true", "1", "t")

    z <- z[
        valid &
        is.finite(z$bulk_log2FC) &
        is.finite(z$edgeR_log2FC),
    ]

    summary <- do.call(
        rbind,
        lapply(
            split(z, z$annotation),
            function(x) {

                data.frame(
                    annotation = x$annotation[1],
                    comparable_genes = nrow(x),
                    spearman_rho = cor(
                        x$bulk_log2FC,
                        x$edgeR_log2FC,
                        method = "spearman"
                    ),
                    directional_agreement = mean(
                        sign(x$bulk_log2FC) ==
                        sign(x$edgeR_log2FC)
                    )
                )
            }
        )
    )

    save_table(
        summary,
        section,
        "cross_study_gene_concordance"
    )

    summary$panel <- sprintf(
        "%s\nn = %s; rho = %.3f",
        summary$annotation,
        scales::comma(
            summary$comparable_genes
        ),
        summary$spearman_rho
    )

    z$panel <- summary$panel[
        match(
            z$annotation,
            summary$annotation
        )
    ]

    p <- ggplot(
        z,
        aes(
            bulk_log2FC,
            edgeR_log2FC
        )
    ) +
        geom_point(
            colour = blue,
            size = .55,
            alpha = .3
        ) +
        geom_hline(
            yintercept = 0,
            colour = "grey65"
        ) +
        geom_vline(
            xintercept = 0,
            colour = "grey65"
        ) +
        facet_wrap(~panel) +
        labs(
            title =
                "Cross-study gene-expression effect concordance",
            subtitle =
                "Bulk RA versus healthy; synovial RA versus PsA",
            x = "Bulk log2 fold change",
            y = "Synovial pseudobulk log2 fold change",
            caption = paste(
                "Different biological contrasts and cohorts.",
                "Descriptive concordance, not replication."
            )
        )

    save_plot(
        p,
        section,
        "C01_Cross_study_gene_concordance",
        14, 5.5
    )

    pth <- read_table(
        file.path(
            folder,
            "integrated_bulk_single_cell_pathway_evidence.tsv.gz"
        )
    )

    valid <- tolower(
        as.character(pth$comparable_pathway)
    ) %in% c("true", "1", "t")

    pth <- pth[
        valid &
        pth$arm == "B2" &
        pth$ranking_type == "native_edgeR" &
        is.finite(pth$bulk_NES) &
        is.finite(pth$NES),
    ]

    concordance <- do.call(
        rbind,
        lapply(
            split(
                pth,
                interaction(
                    pth$annotation,
                    pth$database,
                    drop = TRUE
                )
            ),
            function(x) {

                data.frame(
                    annotation = x$annotation[1],
                    database = x$database[1],
                    comparable_pathways =
                        nrow(x),
                    spearman_rho = cor(
                        x$bulk_NES,
                        x$NES,
                        method = "spearman"
                    )
                )
            }
        )
    )

    save_table(
        concordance,
        section,
        "cross_study_pathway_concordance"
    )

    p <- ggplot(
        concordance,
        aes(
            annotation,
            spearman_rho,
            fill = database
        )
    ) +
        geom_hline(
            yintercept = 0,
            colour = "grey50"
        ) +
        geom_col(
            position = position_dodge(.8),
            width = .68
        ) +
        geom_text(
            aes(
                label = sprintf(
                    "%.3f\nn=%s",
                    spearman_rho,
                    comparable_pathways
                )
            ),
            position = position_dodge(.8),
            vjust = -.3,
            size = 3.3
        ) +
        scale_y_continuous(
            expand = expansion(
                mult = c(.05, .3)
            )
        ) +
        labs(
            title =
                "Cross-study functional pathway concordance",
            subtitle =
                "Matched pathways across distinct disease contrasts",
            x = NULL,
            y = "Spearman correlation of enrichment scores",
            fill = NULL,
            caption = paste(
                "Denominators represent matched pathway records.",
                "Pathways may overlap and are not independent."
            )
        )

    save_plot(
        p,
        section,
        "C02_Cross_study_pathway_concordance",
        11, 6
    )
})

# ==================================================
# 4. REGULATORY GENOMICS AND MULTIOMICS
# ==================================================

safe_module("Regulatory_genomics_figures", {

    section <- "regulatory_genomics"

    folder <- file.path(
        scratch,
        "real-synovial-functional-genomics-Smts3YJW"
    )

    z <- read_table(
        file.path(
            folder,
            "primary_regulatory_evidence.tsv"
        )
    )

    flag <- function(v) {
        tolower(
            as.character(v)
        ) %in% c("true", "1", "t")
    }

    stopifnot(
        nrow(z) == 1122,
        "direction_robust_signature" %in%
            names(z)
    )

    z$robust <- flag(
        z$direction_robust_signature
    )

    stopifnot(
        sum(z$robust) == 495
    )

    summary <- do.call(
        rbind,
        lapply(
            split(z, z$annotation),
            function(x) {

                data.frame(
                    annotation = x$annotation[1],
                    evaluated = nrow(x),
                    robust = sum(x$robust),
                    not_robust =
                        sum(!x$robust)
                )
            }
        )
    )

    save_table(
        summary,
        section,
        "verified_regulatory_robustness"
    )

    d <- rbind(
        data.frame(
            annotation = summary$annotation,
            outcome = "Direction robust",
            records = summary$robust
        ),
        data.frame(
            annotation = summary$annotation,
            outcome = "Not direction robust",
            records = summary$not_robust
        )
    )

    p <- ggplot(
        d,
        aes(
            annotation,
            records,
            fill = outcome
        )
    ) +
        geom_col(width = .65) +
        geom_text(
            aes(label = records),
            position = position_stack(vjust = .5),
            colour = "white",
            fontface = "bold"
        ) +
        scale_fill_manual(
            values = c(
                "Direction robust" = green,
                "Not direction robust" = "#8B9BAA"
            )
        ) +
        labs(
            title =
                "Regulatory signature direction robustness",
            subtitle =
                "495 of 1,122 evaluated primary signatures",
            x = NULL,
            y = "Regulatory signature records",
            fill = NULL,
            caption = paste(
                "Direction robustness is distinct from statistical significance.",
                "No FDR-supported primary regulatory discoveries."
            )
        )

    save_plot(
        p,
        section,
        "R01_Regulatory_direction_robustness"
    )

    m <- read_table(
        file.path(
            results,
            section,
            "tables",
            "primary_multiomics_summary.tsv"
        )
    )

    stopifnot(
        sum(m$candidate_records) == 540,
        sum(m$all_context_layers_present) == 0
    )

    fields <- c(
        regulatory_direction_support =
            "Regulatory support",
        RA_genetic_context =
            "RA genetic context",
        PsA_genetic_context =
            "PsA genetic context",
        cCRE_variant_context =
            "cCRE variant context",
        promoter_context =
            "Promoter context",
        all_context_layers_present =
            "All context layers"
    )

    d <- do.call(
        rbind,
        lapply(
            names(fields),
            function(field) {

                data.frame(
                    annotation = m$annotation,
                    evidence = unname(fields[field]),
                    supported = m[[field]],
                    candidates = m$candidate_records
                )
            }
        )
    )

    d$fraction <-
        d$supported / d$candidates

    d$label <- paste0(
        d$supported,
        "/",
        d$candidates
    )

    save_table(
        d,
        section,
        "multiomics_evidence_coverage"
    )

    p <- ggplot(
        d,
        aes(
            annotation,
            evidence,
            fill = fraction
        )
    ) +
        geom_tile(
            colour = "white",
            linewidth = 1
        ) +
        geom_text(
            aes(label = label),
            size = 4
        ) +
        scale_fill_gradient(
            low = "#EDF3F8",
            high = "#72A3C5",
            labels = scales::label_percent()
        ) +
        labs(
            title =
                "Multiomics evidence coverage across populations",
            subtitle =
                "540 exploratory candidate-lineage records",
            x = NULL,
            y = NULL,
            fill = "Evidence fraction",
            caption = paste(
                "Recorded proximity and regulatory context",
                "do not establish causal gene assignment."
            )
        )

    save_plot(
        p,
        section,
        "R02_Multiomics_evidence_coverage",
        11, 6
    )
})

# ==================================================
# 5. REALISED PRIORITISATION CONTRIBUTIONS
# ==================================================

safe_module("Realised_score_contribution_figure", {

    section <- "candidate_prioritisation"

    z <- read_table(
        file.path(
            results,
            section,
            "tables",
            "realised_score_contribution.tsv"
        )
    )

    stopifnot(
        nrow(z) == 6,
        abs(sum(z$nominal_weight) - 1) < 1e-10,
        abs(sum(
            z$realised_contribution_fraction
        ) - 1) < 1e-10
    )

    labels <- c(
        pathway_support_score =
            "Pathway support",
        gene_expression_support_score =
            "Direct expression",
        expression_direction_stability_score =
            "Expression stability",
        regulatory_support_score =
            "Regulatory support",
        genetic_context_score =
            "Local genetics",
        external_disease_score =
            "External disease evidence"
    )

    z$label <- unname(
        labels[z$component]
    )

    d <- rbind(
        data.frame(
            label = z$label,
            category = "Nominal weight",
            fraction = z$nominal_weight
        ),
        data.frame(
            label = z$label,
            category = "Realised score contribution",
            fraction =
                z$realised_contribution_fraction
        )
    )

    p <- ggplot(
        d,
        aes(
            fraction,
            label,
            fill = category
        )
    ) +
        geom_col(
            position = position_dodge(.8),
            width = .65
        ) +
        geom_text(
            aes(
                label = sprintf(
                    "%.1f%%",
                    100 * fraction
                )
            ),
            position = position_dodge(.8),
            hjust = -.1,
            size = 3.5
        ) +
        scale_fill_manual(
            values = c(
                "Nominal weight" = "#A6B4C0",
                "Realised score contribution" = blue
            )
        ) +
        scale_x_continuous(
            labels = scales::label_percent(),
            expand = expansion(
                mult = c(0, .25)
            )
        ) +
        labs(
            title =
                "Nominal versus realised prioritisation evidence",
            subtitle =
                "Aggregate weighted contributions across 540 records",
            x = "Share of weight or realised score",
            y = NULL,
            fill = NULL,
            caption = paste(
                "Direct single-cell expression contributes zero.",
                "Realised contributions are not causal feature importance."
            )
        )

    save_plot(
        p,
        section,
        "T01_Nominal_realised_score_contributions"
    )
})

# ==================================================
# 6. TMEM196 STATISTICAL EVIDENCE
# ==================================================

safe_module("TMEM196_model_evidence_figure", {

    section <- "pseudobulk_expression"

    # Values verified against the completed
    # historical and controlled-model outputs.

    d <- data.frame(
        model = c(
            "Historical edgeR",
            "Modern edgeR",
            "Legacy edgeR",
            "DESeq2",
            "limma-voom"
        ),
        log2FC = c(
            -5.328612,
            -5.3287,
            -5.328902778,
            -5.64253627,
            -5.00753943
        ),
        local_FDR = c(
            .013592,
            .01299,
            .038211,
            .00150798,
            .078195
        ),
        pooled_FDR = c(
            .044440,
            .042477651,
            .12493269,
            .001917359,
            .21526362
        )
    )

    # This table contains rounded values for
    # display. Exact source tables remain authoritative.

    d$precision <- "rounded_display_values"

    save_table(
        d,
        section,
        "TMEM196_display_evidence"
    )

    d$model <- factor(
        d$model,
        levels = rev(d$model)
    )

    p <- ggplot(
        d,
        aes(
            pooled_FDR,
            model,
            colour = pooled_FDR < .05
        )
    ) +
        geom_vline(
            xintercept = .05,
            linetype = 2
        ) +
        geom_point(size = 4) +
        geom_text(
            aes(
                label = sprintf(
                    "q=%.4f; log2FC=%.2f",
                    pooled_FDR,
                    log2FC
                )
            ),
            nudge_y = .22,
            size = 3.4,
            colour = "#243447"
        ) +
        scale_colour_manual(
            values = c(
                "TRUE" = blue,
                "FALSE" = "#8796A5"
            ),
            guide = "none"
        ) +
        scale_x_continuous(
            limits = c(0, .27),
            labels = function(x) {
                sprintf("%.2f", x)
            }
        ) +
        scale_y_discrete(
            expand = expansion(add = .7)
        ) +
        labs(
            title =
                "TMEM196 differential-expression model sensitivity",
            subtitle =
                "Myeloid pseudobulk; three RA and five PsA samples",
            x = "Pooled BH FDR",
            y = NULL,
            caption = paste(
                "Consistent estimated direction but method-dependent significance.",
                "Sparse-expression and omission sensitivity remain."
            )
        )

    save_plot(
        p,
        section,
        "T02_TMEM196_model_evidence"
    )
})

writeLines(
    capture.output(sessionInfo()),
    file.path(
        out,
        "provenance",
        "additional_R_session_info.txt"
    )
)

cat("\n===== FINAL MODULE STATUS =====\n")

print(do.call(rbind, status))
