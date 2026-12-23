
options(warn = 1, digits = 17)

.libPaths(
    c(Sys.getenv("IGA_R_LIBRARY"), .Library),
    include.site = FALSE
)

suppressPackageStartupMessages({
    library(edgeR)
    library(limma)
    library(DESeq2)
    library(ggplot2)
})

bulk <- Sys.getenv("BULK")
out <- Sys.getenv("OUT")

stopifnot(
    as.character(packageVersion("edgeR")) == "5.0.0",
    as.character(packageVersion("limma")) == "4.0.0",
    as.character(packageVersion("DESeq2")) == "1.54.0"
)

for (p in c("edgeR", "limma", "DESeq2", "ggplot2")) {

    stopifnot(
        identical(
            normalizePath(find.package(p)),
            normalizePath(
                file.path(
                    Sys.getenv("IGA_R_LIBRARY"), p
                )
            )
        )
    )
}

alpha <- .05
thresholds <- c(0, .5, 1)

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

save_plot <- function(p, name, w = 9, h = 6) {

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

status <- list()
all_results <- list()
verification <- list()

record_status <- function(module, state, detail = "") {

    status[[length(status) + 1]] <<- data.frame(
        module = module,
        status = state,
        detail = detail
    )

    save_table(
        do.call(rbind, status),
        "execution_status"
    )

    cat(
        "\n", module, ": ", state,
        " | ", detail, "\n",
        sep = ""
    )
}

safe_module <- function(module, expr) {

    tryCatch({

        force(expr)

        record_status(module, "PASS")

    }, error = function(e) {

        record_status(
            module,
            "WITHHELD",
            conditionMessage(e)
        )
    })
}

# ==================================================
# 1. HISTORICAL PRIMARY EVIDENCE
# ==================================================

historical <- read_table(
    file.path(
        bulk,
        "stages/primary/results/M01_primary_results.tsv"
    )
)

evidence <- read_table(
    file.path(
        bulk,
        "stages/annotation/annotated_three_method_evidence.tsv"
    )
)

stopifnot(
    nrow(historical) == 20177,
    !anyDuplicated(historical$feature_id),
    !anyDuplicated(evidence$feature_id),
    all(is.finite(historical$PValue)),
    all(historical$PValue >= 0),
    all(historical$PValue <= 1)
)

stopifnot(
    setequal(
        evidence$feature_id,
        historical$feature_id
    )
)

historical$recomputed_FDR <- p.adjust(
    historical$PValue,
    "BH"
)

stopifnot(
    max(abs(
        historical$recomputed_FDR -
        historical$FDR
    )) < 1e-10
)

stopifnot(
    sum(historical$FDR < alpha) == 14885
)

cat("\n===== ORIGINAL PRIMARY MODEL SUMMARY =====\n")

print(
    read_table(
        file.path(
            bulk,
            "stages/primary/results/model_summary.tsv"
        )
    )
)

design <- read_table(
    file.path(
        bulk,
        "stages/primary/results/M01_primary_design.tsv"
    )
)

cat("\nHistorical design dimensions:\n")
print(dim(design))

cat("\nHistorical design columns:\n")
print(names(design))

writeLines(
    c(
        paste("Design rows:", nrow(design)),
        paste(
            "Columns:",
            paste(names(design), collapse = ", ")
        )
    ),
    file.path(
        out,
        "provenance",
        "historical_design_structure.txt"
    )
)

# ==================================================
# 2. FIND FITTED OBJECTS IN SAVED RDS CONTAINERS
# ==================================================

find_object <- function(x, wanted, depth = 0L) {

    if (inherits(x, wanted)) {
        return(list(x))
    }

    if (
        depth >= 3L ||
        !is.list(x) ||
        is.data.frame(x)
    ) {
        return(list())
    }

    found <- list()

    for (i in seq_along(x)) {

        candidates <- find_object(
            x[[i]],
            wanted,
            depth + 1L
        )

        found <- c(found, candidates)
    }

    found
}

load_fit <- function(path, wanted) {

    object <- readRDS(path)

    cat(
        "\nRDS:", basename(path),
        "\nTop-level class:",
        paste(class(object), collapse = ", "),
        "\n"
    )

    if (is.list(object)) {

        cat(
            "Top-level fields:",
            paste(names(object), collapse = ", "),
            "\n"
        )
    }

    candidates <- find_object(
        object,
        wanted
    )

    if (length(candidates) != 1L) {

        stop(
            "Expected one ", wanted,
            " object; found ",
            length(candidates)
        )
    }

    candidates[[1]]
}

# ==================================================
# 3. VERIFY COEFFICIENT AGAINST HISTORICAL EFFECTS
# ==================================================

verify_effect <- function(
    ids,
    estimates,
    reference,
    reference_column
) {

    stopifnot(
        !anyDuplicated(ids),
        reference_column %in% names(reference)
    )

    idx <- match(
        ids,
        reference$feature_id
    )

    stopifnot(
        !anyNA(idx),
        setequal(ids, reference$feature_id)
    )

    old <- reference[[reference_column]][idx]

    ok <- is.finite(estimates) &
        is.finite(old)

    stopifnot(
        sum(ok) >= .95 * length(ids)
    )

    data.frame(
        comparable = sum(ok),
        correlation = cor(
            estimates[ok],
            old[ok],
            method = "spearman"
        ),
        median_absolute_difference =
            median(abs(
                estimates[ok] - old[ok]
            )),
        maximum_absolute_difference =
            max(abs(
                estimates[ok] - old[ok]
            ))
    )
}

# Match the historical coefficient,
# not the coefficient with most discoveries.
#
# Strict effect agreement is required.
# If no unique match exists, withhold inference.

select_coefficient <- function(
    coefficient_names,
    getter,
    reference,
    reference_column,
    module
) {

    candidate_rows <- list()

    for (coefficient in coefficient_names) {

        for (direction in c(1, -1)) {

            z <- tryCatch({

                values <- getter(coefficient)

                a <- verify_effect(
                    values$ids,
                    direction * values$effects,
                    reference,
                    reference_column
                )

                data.frame(
                    module = module,
                    coefficient = coefficient,
                    orientation = direction,
                    a
                )

            }, error = function(e) NULL)

            if (!is.null(z)) {

                candidate_rows[[
                    length(candidate_rows) + 1
                ]] <- z
            }
        }
    }

    stopifnot(length(candidate_rows) > 0)

    candidates <- do.call(
        rbind,
        candidate_rows
    )

    save_table(
        candidates,
        paste0(module, "_coefficient_verification")
    )

    print(candidates)

    matched <- candidates[
        candidates$correlation > .999999 &
        candidates$median_absolute_difference < 1e-6 &
        candidates$maximum_absolute_difference < 1e-4,
    ]

    if (nrow(matched) != 1) {

        stop(
            "Historical coefficient could not be ",
            "uniquely verified."
        )
    }

    matched
}

# ==================================================
# 4. REGISTER VALID STATISTICAL RESULTS
# ==================================================

register <- function(
    ids,
    effects,
    pvalues,
    method,
    threshold
) {

    stopifnot(
        !anyDuplicated(ids),
        setequal(ids, historical$feature_id),
        length(ids) == length(pvalues),
        length(ids) == length(effects)
    )

    finite <- is.finite(pvalues)

    invalid <-
        is.nan(pvalues) |
        is.infinite(pvalues) |
        (
            finite &
            (pvalues < 0 | pvalues > 1)
        )

    stopifnot(
        !any(invalid),
        any(finite),
        all(is.finite(effects[finite]))
    )

    q <- rep(NA_real_, length(pvalues))

    q[finite] <- p.adjust(
        pvalues[finite],
        method = "BH",
        n = length(pvalues)
    )

    z <- data.frame(
        feature_id = ids,
        method = method,
        threshold = threshold,
        log2FC = effects,
        pvalue = pvalues,
        FDR = q
    )

    all_results[[
        length(all_results) + 1
    ]] <<- z

    save_table(
        z,
        paste0(
            method, "_", threshold
        ),
        local = TRUE
    )

    cat(
        method,
        "| threshold:", threshold,
        "| tested:", length(ids),
        "| available:", sum(finite),
        "| discoveries:", sum(q < alpha, na.rm = TRUE),
        "\n"
    )
}

register(
    historical$feature_id,
    historical$logFC,
    historical$PValue,
    "Historical_edgeR_QL",
    0
)

# ==================================================
# 5. SAVED EDGER OBJECT AUDIT
# ==================================================

safe_module("Historical_edgeR_object", {

    fit <- load_fit(
        file.path(
            bulk,
            "stages/primary/results/primary_edger_fit.rds"
        ),
        "DGEGLM"
    )

    stopifnot(
        !is.null(fit$design),
        !is.null(fit$coefficients)
    )

    cat("\nSaved edgeR design coefficients:\n")
    print(colnames(fit$design))

    cat(
        "Biological samples:",
        nrow(fit$design), "\n"
    )

    stopifnot(
        qr(fit$design)$rank == ncol(fit$design)
    )

    # Verify using ordinary QL effects from the
    # saved object, without attempting glmTreat.

    chosen <- select_coefficient(
        colnames(fit$design),

        function(coefficient) {

            test <- edgeR::glmQLFTest(
                fit,
                coef = coefficient
            )

            list(
                ids = rownames(test$table),
                effects = test$table$logFC
            )
        },

        historical,
        "logFC",
        "edgeR"
    )

    test <- edgeR::glmQLFTest(
        fit,
        coef = chosen$coefficient
    )

    idx <- match(
        rownames(test$table),
        historical$feature_id
    )

    stopifnot(
        all(is.finite(test$table$PValue)),
        all(test$table$PValue >= 0),
        all(test$table$PValue <= 1)
    )

    q <- p.adjust(test$table$PValue, "BH")

    diagnostics <- data.frame(
        biological_samples = nrow(fit$design),
        design_columns = ncol(fit$design),
        coefficient = chosen$coefficient,
        orientation = chosen$orientation,
        genes = nrow(test$table),
        historical_discoveries = 14885,
        saved_fit_discoveries = sum(q < alpha),
        maximum_pvalue_difference =
            max(abs(
                test$table$PValue -
                historical$PValue[idx]
            )),
        discovery_set_identical =
            identical(
                q < alpha,
                historical$FDR[idx] < alpha
            )
    )

    print(diagnostics)

    save_table(
        diagnostics,
        "historical_edgeR_object_audit"
    )

    rm(fit, test)
    invisible(gc())
})

# ==================================================
# 6. FORMAL LIMMA MINIMUM-EFFECT TESTING
# ==================================================

safe_module("Limma_model_verification_and_inference", {

    fit <- load_fit(
        file.path(
            bulk,
            "stages/voom/results/limma_voom_fit.rds"
        ),
        "MArrayLM"
    )

    stopifnot(
        !is.null(fit$coefficients),
        "voom_logFC" %in% names(evidence)
    )

    chosen <- select_coefficient(
        colnames(fit$coefficients),

        function(coefficient) {

            list(
                ids = rownames(fit$coefficients),
                effects =
                    fit$coefficients[, coefficient]
            )
        },

        evidence,
        "voom_logFC",
        "limma"
    )

    for (threshold in thresholds) {

        if (threshold == 0) {

            model <- limma::eBayes(
                fit,
                robust = TRUE
            )

        } else {

            model <- limma::treat(
                fit,
                lfc = threshold,
                robust = TRUE
            )
        }

        register(
            rownames(model$coefficients),

            chosen$orientation *
                model$coefficients[
                    , chosen$coefficient
                ],

            model$p.value[
                , chosen$coefficient
            ],

            "Limma_voom",

            threshold
        )
    }

    rm(fit, model)
    invisible(gc())
})

# ==================================================
# 7. FORMAL DESEQ2 MINIMUM-EFFECT TESTING
# ==================================================

safe_module("DESeq2_model_verification_and_inference", {

    dds <- load_fit(
        file.path(
            bulk,
            "stages/deseq2/results/deseq2_fit.rds"
        ),
        "DESeqDataSet"
    )

    stopifnot(
        "DESeq2_logFC" %in% names(evidence)
    )

    cat("\nDESeq2 design:\n")
    print(DESeq2::design(dds))

    cat("\nDESeq2 fitted coefficients:\n")
    print(DESeq2::resultsNames(dds))

    chosen <- select_coefficient(
        DESeq2::resultsNames(dds),

        function(coefficient) {

            z <- DESeq2::results(
                dds,
                name = coefficient,
                independentFiltering = FALSE
            )

            list(
                ids = rownames(z),
                effects = z$log2FoldChange
            )
        },

        evidence,
        "DESeq2_logFC",
        "DESeq2"
    )

    for (threshold in thresholds) {

        z <- DESeq2::results(
            dds,
            name = chosen$coefficient,
            lfcThreshold = threshold,
            altHypothesis = "greaterAbs",
            independentFiltering = FALSE
        )

        register(
            rownames(z),

            chosen$orientation *
                z$log2FoldChange,

            z$pvalue,

            "DESeq2",

            threshold
        )
    }

    rm(dds, z)
    invisible(gc())
})

# ==================================================
# 8. FORMAL INFERENCE SUMMARY
# ==================================================

results <- do.call(
    rbind,
    all_results
)

stopifnot(
    !anyDuplicated(
        results[
            ,
            c(
                "feature_id",
                "method",
                "threshold"
            )
        ]
    )
)

save_table(
    results,
    "complete_bulk_statistical_results",
    local = TRUE
)

summary <- do.call(
    rbind,

    lapply(
        split(
            results,
            interaction(
                results$method,
                results$threshold,
                drop = TRUE
            )
        ),

        function(z) {

            significant <-
                !is.na(z$FDR) &
                z$FDR < alpha

            data.frame(
                method = z$method[1],
                minimum_log2FC = z$threshold[1],
                family_size = nrow(z),
                available = sum(is.finite(z$pvalue)),
                unavailable = sum(is.na(z$pvalue)),
                discoveries = sum(significant),
                positive_discoveries =
                    sum(significant & z$log2FC > 0,
                        na.rm = TRUE),
                negative_discoveries =
                    sum(significant & z$log2FC < 0,
                        na.rm = TRUE),
                discovery_fraction =
                    sum(significant) / nrow(z)
            )
        }
    )
)

save_table(
    summary,
    "bulk_formal_inference_summary"
)

print(summary)

# ==================================================
# 9. CROSS-METHOD EFFECT AND DISCOVERY AGREEMENT
# ==================================================

agreement <- list()
consensus <- list()

for (threshold in thresholds) {

    z <- results[
        results$threshold == threshold &
        results$method %in% c(
            "Limma_voom",
            "DESeq2"
        ),
    ]

    a <- z[z$method == "Limma_voom", ]
    b <- z[z$method == "DESeq2", ]

    if (!nrow(a) || !nrow(b)) next

    m <- merge(
        a,
        b,
        by = "feature_id"
    )

    m <- m[
        is.finite(m$FDR.x) &
        is.finite(m$FDR.y) &
        is.finite(m$log2FC.x) &
        is.finite(m$log2FC.y),
    ]

    stopifnot(nrow(m) > 0)

    first <- m$FDR.x < alpha
    second <- m$FDR.y < alpha

    same_direction <-
        sign(m$log2FC.x) ==
        sign(m$log2FC.y)

    both <- first & second

    u <- sum(first | second)

    agreement[[length(agreement) + 1]] <-
        data.frame(
            threshold = threshold,
            jointly_evaluable = nrow(m),
            limma_discoveries = sum(first),
            DESeq2_discoveries = sum(second),
            shared_discoveries = sum(both),
            shared_directional_discoveries =
                sum(both & same_direction),
            opposite_direction_discoveries =
                sum(both & !same_direction),
            discovery_Jaccard =
                if (u > 0) sum(both) / u
                else NA_real_,
            effect_spearman = cor(
                m$log2FC.x,
                m$log2FC.y,
                method = "spearman"
            )
        )

    consensus[[length(consensus) + 1]] <-
        m[both & same_direction, ]
}

if (length(agreement)) {

    agreement <- do.call(rbind, agreement)

    save_table(
        agreement,
        "bulk_minimum_effect_agreement"
    )

    print(agreement)

    save_table(
        do.call(rbind, consensus),
        "bulk_directional_consensus_features",
        local = TRUE
    )
}

# ==================================================
# 10. FIGURE H01 — FORMAL MINIMUM-EFFECT RESULTS
# ==================================================

display <- summary[
    summary$method != "Historical_edgeR_QL",
]

if (nrow(display)) {

    p <- ggplot(
        display,
        aes(
            factor(minimum_log2FC),
            discoveries,
            fill = method
        )
    ) +

        geom_col(
            position = position_dodge(.8),
            width = .68
        ) +

        geom_text(
            aes(label = discoveries),
            position = position_dodge(.8),
            vjust = -.5,
            size = 3.7
        ) +

        scale_fill_manual(
            values = c(
                Limma_voom = "#D55E00",
                DESeq2 = "#2166AC"
            ),
            labels = c(
                Limma_voom = "limma",
                DESeq2 = "DESeq2"
            )
        ) +

        scale_y_continuous(
            labels = scales::comma,
            expand = expansion(
                mult = c(0, .2)
            )
        ) +

        labs(
            title =
                "Bulk transcriptomic minimum-effect inference",
            subtitle =
                "Verified historical model contrasts",
            x =
                "Minimum absolute log2 fold change",
            y =
                "BH FDR discoveries",
            fill = NULL,
            caption = paste(
                "Threshold zero denotes ordinary testing.",
                "Separate BH families per method and threshold."
            )
        )

    save_plot(
        p,
        "H01_Bulk_formal_minimum_effect",
        10, 6
    )
}

# ==================================================
# 11. FIGURE H02 — CROSS-METHOD AGREEMENT
# ==================================================

if (is.data.frame(agreement)) {

    d <- rbind(
        data.frame(
            threshold = agreement$threshold,
            category = "Limma",
            discoveries =
                agreement$limma_discoveries
        ),
        data.frame(
            threshold = agreement$threshold,
            category = "DESeq2",
            discoveries =
                agreement$DESeq2_discoveries
        ),
        data.frame(
            threshold = agreement$threshold,
            category = "Shared directional",
            discoveries =
                agreement$shared_directional_discoveries
        )
    )

    p <- ggplot(
        d,
        aes(
            factor(threshold),
            discoveries,
            fill = category
        )
    ) +

        geom_col(
            position = position_dodge(.8),
            width = .7
        ) +

        geom_text(
            aes(label = discoveries),
            position = position_dodge(.8),
            vjust = -.5,
            size = 3.4
        ) +

        scale_fill_manual(
            values = c(
                Limma = "#D55E00",
                DESeq2 = "#2166AC",
                "Shared directional" = "#007F73"
            )
        ) +

        scale_y_continuous(
            labels = scales::comma,
            expand = expansion(
                mult = c(0, .2)
            )
        ) +

        labs(
            title =
                "Cross-method minimum-effect agreement",
            subtitle =
                "Jointly evaluable transcriptomic features",
            x =
                "Minimum absolute log2 fold change",
            y =
                "FDR-supported features",
            fill = NULL,
            caption = paste(
                "Shared evidence requires significance",
                "and consistent effect direction.",
                "Not independent validation."
            )
        )

    save_plot(
        p,
        "H02_Bulk_directional_consensus",
        10, 6
    )
}

# ==================================================
# 12. FIGURE H03 — FORMAL TESTING VERSUS
# OBSERVED EFFECT FILTERING
# ==================================================

comparison_rows <- list()

for (method in c("Limma_voom", "DESeq2")) {

    ordinary <- results[
        results$method == method &
        results$threshold == 0,
    ]

    if (!nrow(ordinary)) next

    for (threshold in c(.5, 1)) {

        formal <- results[
            results$method == method &
            results$threshold == threshold,
        ]

        if (!nrow(formal)) next

        m <- merge(
            ordinary,
            formal,
            by = "feature_id"
        )

        m <- m[
            is.finite(m$FDR.x) &
            is.finite(m$FDR.y),
        ]

        comparison_rows[[
            length(comparison_rows) + 1
        ]] <- data.frame(
            method = method,
            threshold = threshold,
            jointly_evaluable = nrow(m),
            observed_effect_filter =
                sum(
                    m$FDR.x < alpha &
                    abs(m$log2FC.x) > threshold,
                    na.rm = TRUE
                ),
            formal_minimum_effect =
                sum(m$FDR.y < alpha)
        )
    }
}

if (length(comparison_rows)) {

    x <- do.call(rbind, comparison_rows)

    save_table(
        x,
        "observed_filter_vs_formal_inference"
    )

    d <- rbind(
        transform(
            x,
            procedure = "Observed effect filter",
            discoveries = observed_effect_filter
        ),
        transform(
            x,
            procedure = "Formal minimum effect",
            discoveries = formal_minimum_effect
        )
    )

    p <- ggplot(
        d,
        aes(
            factor(threshold),
            discoveries,
            fill = procedure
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

        facet_wrap(~method) +

        scale_fill_manual(
            values = c(
                "Observed effect filter" = "#A8B4BF",
                "Formal minimum effect" = "#2166AC"
            )
        ) +

        scale_y_continuous(
            labels = scales::comma,
            expand = expansion(
                mult = c(0, .2)
            )
        ) +

        labs(
            title =
                "Observed effect filtering versus formal inference",
            x =
                "Minimum absolute log2 fold change",
            y = "Discoveries",
            fill = NULL,
            caption = paste(
                "Observed filtering does not formally",
                "test the minimum-effect null hypothesis."
            )
        )

    save_plot(
        p,
        "H03_Observed_vs_formal_effect",
        11, 6
    )
}

# ==================================================
# 13. FIGURE H04 — FORMAL EFFECT VOLCANO PLOTS
# ==================================================

z <- results[
    results$method %in% c("Limma_voom", "DESeq2") &
    results$threshold > 0 &
    is.finite(results$FDR) &
    results$FDR > 0 &
    is.finite(results$log2FC),
]

if (nrow(z)) {

    z$significance <- ifelse(
        z$FDR < alpha,

        ifelse(
            z$log2FC > 0,
            "Positive effect",
            "Negative effect"
        ),

        "Not significant"
    )

    z$neglogFDR <- -log10(z$FDR)

    p <- ggplot(
        z,
        aes(
            log2FC,
            neglogFDR,
            colour = significance
        )
    ) +

        geom_point(
            size = .6,
            alpha = .45
        ) +

        geom_hline(
            yintercept = -log10(alpha),
            linetype = 2
        ) +

        facet_grid(
            threshold ~ method
        ) +

        scale_colour_manual(
            values = c(
                "Positive effect" = "#D55E00",
                "Negative effect" = "#2166AC",
                "Not significant" = "#BBC2C8"
            )
        ) +

        labs(
            title =
                "Formal minimum-effect differential expression",
            subtitle =
                "Verified historical contrast; separate testing families",
            x = "Estimated log2 fold change",
            y = "-log10 BH FDR",
            colour = NULL,
            caption =
                "Only available positive FDR values plotted."
        )

    save_plot(
        p,
        "H04_Formal_effect_volcano",
        12, 9
    )
}

# ==================================================
# 14. HISTORICAL EXPRESSION AND EFFECT DISTRIBUTION
# ==================================================

p <- ggplot(
    historical,
    aes(
        logCPM,
        logFC,
        colour = FDR < alpha
    )
) +

    geom_point(
        alpha = .45,
        size = .7
    ) +

    geom_hline(
        yintercept = 0,
        linetype = 2
    ) +

    scale_colour_manual(
        values = c(
            "TRUE" = "#2166AC",
            "FALSE" = "#BBC2C8"
        ),
        labels = c(
            "TRUE" = "FDR < 0.05",
            "FALSE" = "Not significant"
        )
    ) +

    labs(
        title = "Historical bulk expression effects",
        subtitle = "20,177 tested transcriptomic features",
        x = "Average log2 CPM",
        y = "Historical log2 fold change",
        colour = NULL
    )

save_plot(
    p,
    "H05_Historical_bulk_MA",
    10, 6
)

# ==================================================
# 15. HISTORICAL SECONDARY CONTRAST INVENTORY
# ==================================================

secondary_dir <- file.path(
    bulk,
    "stages/secondary/results"
)

secondary_summary <- read_table(
    file.path(
        secondary_dir,
        "secondary_model_summary.tsv"
    )
)

save_table(
    secondary_summary,
    "historical_secondary_model_summary"
)

cat("\n===== HISTORICAL SECONDARY MODELS =====\n")

print(secondary_summary)

# Discover actual historical result files.
# Do not infer missing result schemas.

secondary_files <- list.files(
    secondary_dir,
    pattern = "\\.tsv(\\.gz)?$",
    full.names = TRUE
)

secondary_results <- list()

for (path in secondary_files) {

    if (grepl(
        "design|summary|metadata",
        basename(path),
        ignore.case = TRUE
    )) next

    header <- tryCatch({

        read.delim(
            path,
            nrows = 0,
            check.names = FALSE
        )

    }, error = function(e) NULL)

    if (is.null(header)) next

    required <- c(
        "feature_id",
        "logFC",
        "PValue",
        "FDR"
    )

    if (!all(required %in% names(header))) {
        next
    }

    d <- read_table(path)

    stopifnot(
        !anyDuplicated(d$feature_id)
    )

    if (!all(
        is.finite(d$PValue) &
        d$PValue >= 0 &
        d$PValue <= 1
    )) {

        record_status(
            basename(path),
            "WITHHELD",
            "Invalid historical probability vector"
        )

        next
    }

    q <- p.adjust(
        d$PValue,
        method = "BH"
    )

    # Only treat FDR as verified if the historical
    # family can be reconstructed from this table.

    fdr_verified <- all(is.finite(d$FDR)) &&
        max(abs(q - d$FDR)) < 1e-8

    secondary_results[[
        length(secondary_results) + 1
    ]] <- data.frame(
        contrast_file = basename(path),
        tested = nrow(d),
        historical_FDR_verified = fdr_verified,
        historical_discoveries =
            sum(d$FDR < alpha, na.rm = TRUE),
        recomputed_discoveries =
            sum(q < alpha),
        positive_discoveries =
            sum(
                q < alpha & d$logFC > 0,
                na.rm = TRUE
            ),
        negative_discoveries =
            sum(
                q < alpha & d$logFC < 0,
                na.rm = TRUE
            )
    )
}

if (length(secondary_results)) {

    secondary_results <- do.call(
        rbind,
        secondary_results
    )

    save_table(
        secondary_results,
        "secondary_contrast_audit"
    )

    print(secondary_results)

} else {

    record_status(
        "Secondary_contrast_audit",
        "WITHHELD",
        "No matching complete historical result schema"
    )
}

# ==================================================
# 16. FINAL PROVENANCE
# ==================================================

writeLines(
    capture.output(sessionInfo()),
    file.path(
        out,
        "provenance",
        "R_session_info.txt"
    )
)

cat("\n===== FINAL BULK INFERENCE SUMMARY =====\n")
print(summary)

cat("\n===== MODULE EXECUTION STATUS =====\n")
print(do.call(rbind, status))

cat("\nBULK SCIENTIFIC ANALYSIS FINISHED\n")
