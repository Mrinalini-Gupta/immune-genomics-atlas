
options(warn = 1, digits = 17)

.libPaths(
    c(Sys.getenv("IGA_R_LIBRARY"), .Library),
    include.site = FALSE
)

suppressPackageStartupMessages({
    library(edgeR)
    library(limma)
    library(ggplot2)
})

root <- Sys.getenv("ROOT")
out <- Sys.getenv("OUT")
previous <- Sys.getenv("PREVIOUS")

stopifnot(
    as.character(packageVersion("edgeR")) == "5.0.0"
)

annotations <- c(
    "Endothelial",
    "Fibroblast",
    "Myeloid"
)

expected <- c(
    Endothelial = 8414,
    Fibroblast = 13421,
    Myeloid = 9621
)

target <- "ENSG00000173452"

pb <- file.path(
    root,
    "scratch",
    "real-synovial-pseudobulk-UmtgnP7x",
    "expression_designs"
)

de <- file.path(
    root,
    "scratch",
    "real-synovial-differential-expression-juL9l5cR"
)

read_table <- function(path) {
    stopifnot(file.exists(path))
    read.delim(
        path,
        check.names = FALSE,
        stringsAsFactors = FALSE
    )
}

save_table <- function(x, name, local = FALSE) {

    write.table(
        x,
        file.path(
            out,
            if (local) "local" else "tables",
            paste0(name, ".tsv")
        ),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE,
        na = "NA"
    )
}

save_plot <- function(p, name, w = 10, h = 6) {

    for (ext in c("png", "pdf")) {

        ggsave(
            file.path(
                out,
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
}

theme_set(
    theme_classic(base_size = 12) +
    theme(
        plot.title = element_text(face = "bold"),
        legend.position = "bottom",
        strip.background = element_blank(),
        strip.text = element_text(face = "bold"),
        plot.caption = element_text(
            hjust = 0,
            size = 9
        )
    )
)

summary_rows <- list()
gene_rows <- list()
dispersion_rows <- list()
failures <- list()

# ==================================================
# 1. CONTROLLED MODEL FITTING
# ==================================================

for (annotation in annotations) {

    cat("\n===== ", annotation, " =====\n", sep = "")

    job <- paste0("B2__", annotation)

    folder <- file.path(pb, job)

    raw <- read_table(
        file.path(folder, "raw_counts.tsv.gz")
    )

    meta <- read_table(
        file.path(folder, "sample_metadata.tsv")
    )

    stopifnot(
        !anyDuplicated(raw$gene_id),
        !anyDuplicated(meta$sample_accession),
        all(meta$sample_accession %in% names(raw))
    )

    counts <- as.matrix(
        raw[, meta$sample_accession, drop = FALSE]
    )

    storage.mode(counts) <- "double"

    rownames(counts) <- raw$gene_id

    stopifnot(
        all(is.finite(counts)),
        all(counts >= 0),
        all(counts == floor(counts)),
        all(colSums(counts) > 0)
    )

    group <- factor(
        meta$disease_group,
        levels = c("PsA", "RA")
    )

    stopifnot(!anyNA(group))

    design <- model.matrix(~group)

    stopifnot(
        qr(design)$rank == ncol(design)
    )

    y <- edgeR::DGEList(
        counts,
        group = group
    )

    keep <- edgeR::filterByExpr(
        y,
        design = design
    )

    y <- y[
        keep,
        ,
        keep.lib.sizes = FALSE
    ]

    stopifnot(
        nrow(y) == expected[[annotation]]
    )

    y <- edgeR::normLibSizes(
        y,
        method = "TMM"
    )

    y <- edgeR::estimateDisp(
        y,
        design,
        robust = TRUE
    )

    # Both fits receive the same input DGEList.
    # Only the QL implementation changes.

    fits <- list()

    for (legacy in c(FALSE, TRUE)) {

        label <- if (legacy) {
            "Legacy"
        } else {
            "Modern"
        }

        result <- tryCatch({

            fit <- edgeR::glmQLFit(
                y,
                design,
                robust = TRUE,
                legacy = legacy
            )

            test <- edgeR::glmQLFTest(
                fit,
                coef = "groupRA"
            )

            tab <- test$table

            stopifnot(
                identical(
                    rownames(tab),
                    rownames(y)
                )
            )

            p <- tab$PValue

            if (!all(
                is.finite(p) & p >= 0 & p <= 1
            )) {

                save_table(
                    data.frame(
                        gene_id = rownames(tab),
                        tab
                    ),
                    paste0(
                        "REJECTED_", annotation, "_", label
                    ),
                    local = TRUE
                )

                stop("Invalid ordinary QL probabilities")
            }

            tab$FDR <- p.adjust(p, "BH")
            tab$gene_id <- rownames(tab)

            save_table(
                tab,
                paste0(annotation, "_", label),
                local = TRUE
            )

            df <- test$df.total

            if (is.null(df)) {
                df <- NA_real_
            }

            dispersion_rows[[
                length(dispersion_rows) + 1
            ]] <- data.frame(
                annotation = annotation,
                implementation = label,
                input_common_dispersion =
                    y$common.dispersion,
                median_df_total =
                    median(df, na.rm = TRUE),
                median_F_statistic =
                    median(tab$F),
                minimum_pvalue = min(p),
                FDR_discoveries =
                    sum(tab$FDR < .05)
            )

            list(table = tab, fit = fit)

        }, error = function(e) {

            failures[[
                length(failures) + 1
            ]] <<- data.frame(
                annotation = annotation,
                implementation = label,
                error = conditionMessage(e)
            )

            message(
                annotation, " ", label,
                ": ", conditionMessage(e)
            )

            NULL
        })

        fits[[label]] <- result
    }

    if (
        is.null(fits$Modern) ||
        is.null(fits$Legacy)
    ) {
        next
    }

    old <- read_table(
        file.path(
            de,
            "fits",
            job,
            "integrated_gene_results.tsv.gz"
        )
    )

    old <- old[
        is.finite(old$edgeR_pvalue),
    ]

    stopifnot(
        !anyDuplicated(old$gene_id)
    )

    modern <- fits$Modern$table
    legacy <- fits$Legacy$table

    stopifnot(
        setequal(old$gene_id, modern$gene_id),
        setequal(modern$gene_id, legacy$gene_id)
    )

    comparison <- data.frame(
        gene_id = modern$gene_id,
        annotation = annotation,
        modern_logFC = modern$logFC,
        modern_F = modern$F,
        modern_pvalue = modern$PValue,
        modern_FDR = modern$FDR
    )

    idx <- match(
        comparison$gene_id,
        legacy$gene_id
    )

    comparison$legacy_logFC <-
        legacy$logFC[idx]

    comparison$legacy_F <-
        legacy$F[idx]

    comparison$legacy_pvalue <-
        legacy$PValue[idx]

    comparison$legacy_FDR <-
        legacy$FDR[idx]

    idx <- match(
        comparison$gene_id,
        old$gene_id
    )

    comparison$historical_logFC <-
        old$edgeR_log2FC[idx]

    comparison$historical_pvalue <-
        old$edgeR_pvalue[idx]

    comparison$historical_FDR <-
        old$edgeR_FDR[idx]

    modern_sig <- comparison$modern_FDR < .05
    legacy_sig <- comparison$legacy_FDR < .05
    historical_sig <- comparison$historical_FDR < .05

    s <- data.frame(
        annotation = annotation,

        RA_samples = sum(group == "RA"),

        PsA_samples = sum(group == "PsA"),

        tested_genes = nrow(comparison),

        historical_discoveries =
            sum(historical_sig),

        modern_discoveries =
            sum(modern_sig),

        legacy_discoveries =
            sum(legacy_sig),

        shared_modern_legacy =
            sum(modern_sig & legacy_sig),

        modern_historical_set_identical =
            identical(
                modern_sig,
                historical_sig
            ),

        modern_historical_max_p_difference =
            max(abs(
                comparison$modern_pvalue -
                comparison$historical_pvalue
            )),

        modern_legacy_effect_spearman =
            cor(
                comparison$modern_logFC,
                comparison$legacy_logFC,
                method = "spearman"
            ),

        median_absolute_effect_difference =
            median(abs(
                comparison$modern_logFC -
                comparison$legacy_logFC
            )),

        modern_legacy_p_spearman =
            cor(
                comparison$modern_pvalue,
                comparison$legacy_pvalue,
                method = "spearman"
            ),

        median_modern_F =
            median(comparison$modern_F),

        median_legacy_F =
            median(comparison$legacy_F)
    )

    print(s)

    summary_rows[[
        length(summary_rows) + 1
    ]] <- s

    gene_rows[[
        length(gene_rows) + 1
    ]] <- comparison

    save_table(
        comparison,
        paste0(annotation, "_controlled_comparison"),
        local = TRUE
    )

    rm(
        raw,
        counts,
        y,
        fits,
        modern,
        legacy
    )

    invisible(gc())
}

if (length(failures)) {

    save_table(
        do.call(rbind, failures),
        "controlled_model_failures"
    )
}

stopifnot(length(summary_rows) > 0)

summary <- do.call(rbind, summary_rows)
genes <- do.call(rbind, gene_rows)

save_table(
    summary,
    "controlled_QL_summary"
)

save_table(
    do.call(rbind, dispersion_rows),
    "QL_statistic_diagnostics"
)

save_table(
    genes[
        genes$gene_id == target &
        genes$annotation == "Myeloid",
    ],
    "TMEM196_controlled_QL_evidence"
)

# ==================================================
# 2. POOLED FDR FOR COMPLETE QL FAMILIES
# ==================================================

if (setequal(unique(genes$annotation), annotations)) {

    genes$modern_pooled_FDR <-
        p.adjust(genes$modern_pvalue, "BH")

    genes$legacy_pooled_FDR <-
        p.adjust(genes$legacy_pvalue, "BH")

    pooled <- aggregate(
        cbind(
            modern = as.integer(
                genes$modern_pooled_FDR < .05
            ),
            legacy = as.integer(
                genes$legacy_pooled_FDR < .05
            )
        ) ~ annotation,
        genes,
        sum
    )

    save_table(
        pooled,
        "controlled_QL_pooled_discoveries"
    )

    save_table(
        genes[
            genes$gene_id == target &
            genes$annotation == "Myeloid",
        ],
        "TMEM196_controlled_pooled_evidence"
    )
}

save_table(
    genes,
    "complete_controlled_QL_comparison",
    local = TRUE
)

# ==================================================
# 3. CONTROLLED STATISTICAL COMPARISON FIGURES
# ==================================================

p <- ggplot(
    genes,
    aes(
        modern_logFC,
        legacy_logFC
    )
) +
    geom_point(
        colour = "#2166AC",
        size = .65,
        alpha = .25
    ) +
    geom_abline(
        slope = 1,
        intercept = 0,
        linetype = 2
    ) +
    facet_wrap(~annotation) +
    labs(
        title =
            "Effect estimates across QL implementations",
        subtitle =
            "Identical counts, filter, TMM and design",
        x = "Modern edgeR log2 fold change",
        y = "Legacy edgeR log2 fold change"
    )

save_plot(
    p,
    "G01_QL_effect_concordance",
    12, 5
)

# Zero probabilities are not replaced.
# Exclude them from log-scale plotting and report counts.

positive <- subset(
    genes,
    modern_pvalue > 0 &
    legacy_pvalue > 0
)

p <- ggplot(
    positive,
    aes(
        -log10(modern_pvalue),
        -log10(legacy_pvalue)
    )
) +
    geom_point(
        colour = "#2166AC",
        size = .65,
        alpha = .3
    ) +
    geom_abline(
        slope = 1,
        intercept = 0,
        linetype = 2
    ) +
    facet_wrap(~annotation) +
    labs(
        title =
            "Probability sensitivity to QL implementation",
        subtitle =
            "Controlled modern versus legacy comparison",
        x = "Modern -log10(p)",
        y = "Legacy -log10(p)",
        caption = paste(
            "Zero-probability records omitted:",
            nrow(genes) - nrow(positive)
        )
    )

save_plot(
    p,
    "G02_QL_probability_concordance",
    12, 5
)

d <- rbind(
    data.frame(
        annotation = summary$annotation,
        implementation = "Historical",
        discoveries = summary$historical_discoveries
    ),
    data.frame(
        annotation = summary$annotation,
        implementation = "Modern",
        discoveries = summary$modern_discoveries
    ),
    data.frame(
        annotation = summary$annotation,
        implementation = "Legacy",
        discoveries = summary$legacy_discoveries
    )
)

p <- ggplot(
    d,
    aes(
        annotation,
        discoveries,
        fill = implementation
    )
) +
    geom_col(
        position = position_dodge(.8),
        width = .7
    ) +
    geom_text(
        aes(label = discoveries),
        position = position_dodge(.8),
        vjust = -.4
    ) +
    scale_fill_manual(
        values = c(
            Historical = "#777777",
            Modern = "#2166AC",
            Legacy = "#D55E00"
        )
    ) +
    scale_y_continuous(
        expand = expansion(mult = c(0, .2))
    ) +
    labs(
        title = "Differential-expression model sensitivity",
        x = NULL,
        y = "Local BH FDR discoveries",
        fill = NULL
    )

save_plot(
    p,
    "G03_QL_discovery_sensitivity",
    9, 5.5
)

# ==================================================
# 4. RECONSTRUCT MINIMUM-EFFECT FIGURES
# ==================================================

inference <- read_table(
    file.path(
        previous,
        "tables",
        "formal_inference_summary.tsv"
    )
)

audit <- read_table(
    file.path(
        previous,
        "tables",
        "execution_status.tsv"
    )
)

stopifnot(
    nrow(audit) == 27,
    sum(audit$status == "PASS") == 23
)

# Use DESeq2 and limma for the main comparison.
# Ordinary edgeR and failed TREAT configurations
# remain in the separate computational audit.

z <- inference[
    grepl("^(DESeq2|limma)", inference$method),
]

stopifnot(nrow(z) == 18)

z$framework <- ifelse(
    grepl("^DESeq2", z$method),
    "DESeq2",
    "limma"
)

z$threshold_label <- factor(
    z$threshold,
    levels = c(0, .5, 1),
    labels = c("Ordinary", "0.5", "1.0")
)

z$population <- paste0(
    z$annotation,
    "\n",
    z$RA_samples, " RA / ",
    z$PsA_samples, " PsA"
)

display <- rbind(
    transform(
        z,
        correction = "A. Local FDR",
        discoveries = local_discoveries
    ),
    transform(
        z,
        correction = "B. Pooled FDR",
        discoveries = pooled_discoveries
    )
)

p <- ggplot(
    display,
    aes(
        threshold_label,
        discoveries,
        fill = framework
    )
) +
    geom_col(
        position = position_dodge(.8),
        width = .65
    ) +
    geom_text(
        aes(label = discoveries),
        position = position_dodge(.8),
        vjust = -.5,
        size = 3.5
    ) +
    facet_grid(
        correction ~ population
    ) +
    scale_fill_manual(
        values = c(
            DESeq2 = "#2166AC",
            limma = "#D55E00"
        )
    ) +
    scale_y_continuous(
        limits = c(
            0,
            max(display$discoveries) * 1.18
        )
    ) +
    labs(
        title = "Formal minimum-effect inference",
        subtitle =
            "Complementary biological-sample expression models",
        x = "Minimum absolute log2 fold change",
        y = "BH FDR discoveries",
        fill = NULL,
        caption = paste(
            "Separate testing families per method and threshold.",
            "edgeR TREAT excluded from the main comparison",
            "because of numerical failures."
        )
    )

save_plot(
    p,
    "G04_Final_minimum_effect_inference",
    13, 9
)

# ==================================================
# 5. EXPLICIT NUMERICAL FAILURE FIGURE
# ==================================================

failed <- audit[
    audit$status == "REJECTED_NUMERICAL",
]

stopifnot(
    nrow(failed) == 4,
    sum(failed$invalid_probabilities) == 597
)

failed$invalid_fraction <-
    failed$invalid_probabilities / failed$tested

p <- ggplot(
    failed,
    aes(
        factor(threshold),
        invalid_fraction,
        fill = annotation
    )
) +
    geom_col(
        position = position_dodge(.8),
        width = .65
    ) +
    geom_text(
        aes(label = invalid_probabilities),
        position = position_dodge(.8),
        vjust = -.5
    ) +
    scale_fill_manual(
        values = c(
            Endothelial = "#2166AC",
            Myeloid = "#D55E00"
        )
    ) +
    scale_y_continuous(
        labels = function(x) {
            paste0(round(100*x, 1), "%")
        },
        expand = expansion(mult = c(0, .2))
    ) +
    labs(
        title = "Numerical failures in edgeR minimum-effect tests",
        subtitle = "597 invalid probability records across four configurations",
        x = "Minimum absolute log2 fold change",
        y = "Fraction of invalid probabilities",
        fill = "Population",
        caption =
            "Affected configurations were excluded without probability clipping."
    )

save_plot(
    p,
    "G05_Numerical_failure_diagnostics",
    9, 5.5
)

# ==================================================
# 6. FINAL PROVENANCE
# ==================================================

writeLines(
    capture.output(sessionInfo()),
    file.path(
        out,
        "provenance",
        "R_session_info.txt"
    )
)

cat("\n===== CONTROLLED QL RESULTS =====\n")
print(summary)

cat("\nControlled QL comparison finished.\n")
