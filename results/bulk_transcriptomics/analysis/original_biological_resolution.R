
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
previous <- Sys.getenv("PREVIOUS")
out <- Sys.getenv("OUT")

alpha <- .05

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
                    Sys.getenv("IGA_R_LIBRARY"),
                    p
                )
            )
        )
    )
}

read_table <- function(path) {

    stopifnot(file.exists(path))

    read.delim(

        path,

        stringsAsFactors = FALSE,

        check.names = FALSE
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

theme_set(

    theme_classic(base_size = 12) +

    theme(

        plot.title = element_text(face = "bold"),

        plot.subtitle = element_text(
            colour = "#555555",
            size = 10
        ),

        strip.background = element_blank(),

        strip.text = element_text(face = "bold"),

        legend.position = "bottom",

        plot.caption = element_text(
            hjust = 0,
            size = 9
        ),

        plot.margin = margin(
            12, 15, 12, 12
        )
    )
)

save_plot <- function(p, name, w = 10, h = 6) {

    for (extension in c("png", "pdf")) {

        ggsave(

            file.path(
                out,
                "figures",
                paste0(name, ".", extension)
            ),

            plot = p,

            width = w,

            height = h,

            dpi = 400,

            bg = "white"
        )
    }
}

status <- list()

safe_module <- function(name, expr) {

    result <- tryCatch({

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

    status[[length(status) + 1]] <<- result

    save_table(

        do.call(rbind, status),

        "execution_status"
    )

    print(result)
}

# ==================================================
# 1. LOAD VERIFIED PRIMARY STATISTICAL RESULTS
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

results <- read_table(

    file.path(
        previous,
        "local/complete_bulk_statistical_results.tsv"
    )
)

stopifnot(

    nrow(historical) == 20177,

    !anyDuplicated(historical$feature_id),

    all(is.finite(historical$PValue)),

    all(historical$PValue >= 0),

    all(historical$PValue <= 1),

    sum(historical$FDR < .05) == 14885,

    !anyDuplicated(

        results[
            ,
            c("feature_id", "method", "threshold")
        ]
    )
)

for (p in list(results$pvalue, results$FDR)) {

    stopifnot(

        !any(is.nan(p)),

        !any(is.infinite(p)),

        all(is.na(p) | (p >= 0 & p <= 1))
    )
}

# ==================================================
# 2. LOAD SAVED DESEQ2 MODEL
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

        found <- c(

            found,

            find_object(

                x[[i]],

                wanted,

                depth + 1L
            )
        )
    }

    found
}

object <- readRDS(

    file.path(
        bulk,
        "stages/deseq2/results/deseq2_fit.rds"
    )
)

matches <- find_object(
    object,
    "DESeqDataSet"
)

stopifnot(length(matches) == 1)

dds <- matches[[1]]

rm(object, matches)
invisible(gc())

coefficient <- "condition_RA_vs_healthy"

stopifnot(

    coefficient %in% DESeq2::resultsNames(dds),

    nrow(dds) == 20177,

    ncol(dds) == 165,

    setequal(

        rownames(dds),

        historical$feature_id
    )
)

meta <- as.data.frame(
    SummarizedExperiment::colData(dds)
)

stopifnot(

    "condition" %in% names(meta),

    setequal(

        as.character(meta$condition),

        c("RA", "healthy")
    )
)

group <- factor(

    meta$condition,

    levels = c("healthy", "RA")
)

stopifnot(

    sum(group == "RA") == 140,

    sum(group == "healthy") == 25,

    identical(

        rownames(meta),

        colnames(dds)
    )
)

wald <- as.data.frame(

    DESeq2::results(

        dds,

        name = coefficient,

        independentFiltering = FALSE
    )
)

ordinary <- results[

    results$method == "DESeq2" &

    results$threshold == 0,

]

idx <- match(

    rownames(wald),

    ordinary$feature_id
)

stopifnot(!anyNA(idx))

stopifnot(

    identical(

        is.na(wald$pvalue),

        is.na(ordinary$pvalue[idx])
    ),

    max(abs(

        wald$log2FoldChange -

        ordinary$log2FC[idx]

    ), na.rm = TRUE) < 1e-6,

    max(abs(

        wald$pvalue -

        ordinary$pvalue[idx]

    ), na.rm = TRUE) < 1e-8
)

cat("PASS: Saved DESeq2 contrast and probabilities verified\n")

raw <- DESeq2::counts(
    dds,
    normalized = FALSE
)

normalised <- DESeq2::counts(
    dds,
    normalized = TRUE
)

stopifnot(

    all(is.finite(raw)),

    all(raw >= 0),

    all(raw == floor(raw)),

    identical(rownames(raw), rownames(wald)),

    identical(colnames(raw), rownames(meta))
)

gene <- data.frame(

    feature_id = rownames(wald),

    DESeq2_log2FC = wald$log2FoldChange,

    DESeq2_SE = wald$lfcSE,

    DESeq2_pvalue = wald$pvalue,

    DESeq2_baseMean = wald$baseMean,

    RA_mean_normalised = rowMeans(

        normalised[
            , group == "RA", drop = FALSE
        ]
    ),

    healthy_mean_normalised = rowMeans(

        normalised[
            , group == "healthy", drop = FALSE
        ]
    ),

    RA_zero_fraction = rowMeans(

        raw[
            , group == "RA", drop = FALSE
        ] == 0
    ),

    healthy_zero_fraction = rowMeans(

        raw[
            , group == "healthy", drop = FALSE
        ] == 0
    )
)

hidx <- match(

    gene$feature_id,

    historical$feature_id
)

eidx <- match(

    gene$feature_id,

    evidence$feature_id
)

stopifnot(

    !anyNA(hidx),

    !anyNA(eidx)
)

gene$edgeR_log2FC <- historical$logFC[hidx]
gene$edgeR_logCPM <- historical$logCPM[hidx]
gene$edgeR_FDR <- historical$FDR[hidx]

gene$limma_log2FC <- evidence$voom_logFC[eidx]

gene$DESeq2_FDR <-

    ordinary$FDR[
        match(gene$feature_id, ordinary$feature_id)
    ]

gene$maximum_group_zero_fraction <- pmax(

    gene$RA_zero_fraction,

    gene$healthy_zero_fraction
)

gene$DESeq2_limma_effect_difference <- abs(

    gene$DESeq2_log2FC -

    gene$limma_log2FC
)

gene$DESeq2_edgeR_effect_difference <- abs(

    gene$DESeq2_log2FC -

    gene$edgeR_log2FC
)

# ==================================================
# 3. EXTREME EFFECT INVESTIGATION
# ==================================================

safe_module("Extreme_effect_diagnostics", {

    extreme_summary <- do.call(

        rbind,

        lapply(

            c(5, 10, 20),

            function(threshold) {

                z <- gene[

                    is.finite(gene$DESeq2_log2FC) &

                    abs(gene$DESeq2_log2FC) > threshold,

                ]

                data.frame(

                    threshold = threshold,

                    features = nrow(z),

                    available_pvalues = sum(
                        is.finite(z$DESeq2_pvalue)
                    ),

                    FDR_discoveries = sum(
                        z$DESeq2_FDR < .05,
                        na.rm = TRUE
                    ),

                    median_baseMean = median(
                        z$DESeq2_baseMean,
                        na.rm = TRUE
                    ),

                    median_SE = median(
                        z$DESeq2_SE,
                        na.rm = TRUE
                    ),

                    median_maximum_zero_fraction = median(
                        z$maximum_group_zero_fraction,
                        na.rm = TRUE
                    ),

                    at_least_one_group_all_zero = sum(
                        z$maximum_group_zero_fraction == 1
                    ),

                    at_least_one_group_90pct_zero = sum(
                        z$maximum_group_zero_fraction >= .9
                    ),

                    median_limma_effect_difference = median(
                        z$DESeq2_limma_effect_difference,
                        na.rm = TRUE
                    ),

                    median_edgeR_effect_difference = median(
                        z$DESeq2_edgeR_effect_difference,
                        na.rm = TRUE
                    )
                )
            }
        )
    )

    save_table(

        extreme_summary,

        "extreme_effect_summary"
    )

    extreme <- gene[

        abs(gene$DESeq2_log2FC) > 5 &

        is.finite(gene$DESeq2_log2FC),

    ]

    extreme <- extreme[

        order(
            -abs(extreme$DESeq2_log2FC)
        ),

    ]

    save_table(

        extreme,

        "extreme_feature_details",

        local = TRUE
    )

    print(extreme_summary)

    gene$effect_category <- cut(

        abs(gene$DESeq2_log2FC),

        breaks = c(-Inf, 5, 10, 20, Inf),

        labels = c(

            "Up to 5",

            "5 to 10",

            "10 to 20",

            "Above 20"
        )
    )

    p <- ggplot(

        gene,

        aes(

            log10(DESeq2_baseMean + 1),

            DESeq2_log2FC,

            colour = maximum_group_zero_fraction
        )
    ) +

        geom_point(
            size = .75,
            alpha = .6
        ) +

        geom_hline(

            yintercept = c(-5, 0, 5),

            linetype = c(3, 2, 3),

            colour = "grey45"
        ) +

        scale_colour_gradient(

            low = "#2166AC",

            high = "#D55E00",

            limits = c(0, 1),

            labels = scales::label_percent()
        ) +

        labs(

            title = "Extreme bulk expression effects",

            subtitle =
                "Age- and sex-adjusted RA versus healthy",

            x = "log10(mean normalised count + 1)",

            y = "DESeq2 log2 fold change",

            colour = "Maximum group\nzero-count fraction",

            caption = paste(

                "Large effects are not removed.",

                "Zero-count fractions describe observed sparsity."
            )
        )

    save_plot(

        p,

        "H06_Extreme_effect_sparsity"
    )

    p <- ggplot(

        gene[

            is.finite(gene$DESeq2_SE) &

            is.finite(gene$DESeq2_log2FC),

        ],

        aes(

            abs(DESeq2_log2FC),

            DESeq2_SE,

            colour = maximum_group_zero_fraction
        )
    ) +

        geom_point(
            size = .75,
            alpha = .55
        ) +

        scale_colour_gradient(

            low = "#2166AC",

            high = "#D55E00",

            limits = c(0, 1),

            labels = scales::label_percent()
        ) +

        labs(

            title = "Uncertainty of estimated expression effects",

            subtitle = "20,177 retained transcriptomic features",

            x = "Absolute DESeq2 log2 fold change",

            y = "Wald standard error",

            colour = "Maximum group\nzero-count fraction"
        )

    save_plot(

        p,

        "H07_Extreme_effect_uncertainty"
    )
})

# ==================================================
# 4. UNAVAILABLE DESEQ2 TEST INVESTIGATION
# ==================================================

safe_module("DESeq2_unavailable_tests", {

    missing <- is.na(wald$pvalue)

    stopifnot(sum(missing) == 289)

    # Diagnostic only: disable Cook's-distance filtering.
    # These probabilities are NOT used for discovery claims.

    no_cooks <- as.data.frame(

        DESeq2::results(

            dds,

            name = coefficient,

            independentFiltering = FALSE,

            cooksCutoff = FALSE
        )
    )

    stopifnot(

        identical(

            rownames(no_cooks),

            rownames(wald)
        )
    )

    restored <- missing &

        is.finite(no_cooks$pvalue) &

        no_cooks$pvalue >= 0 &

        no_cooks$pvalue <= 1

    summary <- data.frame(

        retained_features = nrow(wald),

        unavailable_original = sum(missing),

        restored_without_Cooks_filter = sum(restored),

        still_unavailable = sum(missing & !restored),

        all_zero_features = sum(

            missing &

            rowSums(raw) == 0
        )
    )

    stopifnot(

        summary$restored_without_Cooks_filter +

        summary$still_unavailable ==

        summary$unavailable_original
    )

    save_table(

        summary,

        "DESeq2_unavailable_test_summary"
    )

    missing_details <- gene[missing, ]

    missing_details$restored_without_Cooks <-

        restored[missing]

    if (

        "cooks" %in%

        SummarizedExperiment::assayNames(dds)
    ) {

        cooks <- SummarizedExperiment::assay(

            dds,

            "cooks"
        )

        missing_details$maximum_Cooks_distance <-

            apply(

                cooks[missing, , drop = FALSE],

                1,

                function(x) {

                    if (!any(is.finite(x))) {

                        return(NA_real_)
                    }

                    max(x[is.finite(x)])
                }
            )
    }

    save_table(

        missing_details,

        "DESeq2_unavailable_feature_details",

        local = TRUE
    )

    print(summary)

    p <- ggplot(

        data.frame(

            outcome = c(

                "Available originally",

                "Restored without Cook's filter",

                "Still unavailable"
            ),

            count = c(

                sum(!missing),

                sum(restored),

                sum(missing & !restored)
            )
        ),

        aes(

            count,

            reorder(outcome, count)
        )
    ) +

        geom_col(

            fill = "#2166AC",

            width = .65
        ) +

        geom_text(

            aes(label = scales::comma(count)),

            hjust = -.1
        ) +

        scale_x_continuous(

            expand = expansion(mult = c(0, .2))
        ) +

        labs(

            title = "DESeq2 unavailable-test investigation",

            x = "Transcriptomic features",

            y = NULL,

            caption = paste(

                "Disabling Cook's filtering is diagnostic only.",

                "Original inference remains unchanged."
            )
        )

    save_plot(

        p,

        "H08_DESeq2_test_availability"
    )
})

# ==================================================
# 5. COHORT BALANCE AND LIBRARY-SIZE DIAGNOSTICS
# ==================================================

safe_module("Cohort_covariate_balance", {

    design <- read_table(

        file.path(

            bulk,

            "stages/primary/results/M01_primary_design.tsv"
        )
    )

    stopifnot(

        nrow(design) == 165,

        all(

            c("sample", "age10", "sexM", "case") %in%

            names(design)
        ),

        !anyDuplicated(design$sample),

        all(design$case %in% c(0, 1)),

        all(design$sexM %in% c(0, 1)),

        all(is.finite(design$age10)),

        sum(design$case == 1) == 140
    )

    idx <- match(

        colnames(dds),

        design$sample
    )

    stopifnot(

        !anyNA(idx),

        identical(

            as.integer(design$case[idx]),

            as.integer(group == "RA")
        )
    )

    design <- design[idx, ]

    design$disease <- group

    design$library_size <- colSums(raw)

    design$size_factor <- DESeq2::sizeFactors(dds)

    stopifnot(

        all(is.finite(design$size_factor)),

        all(design$size_factor > 0)
    )

    cohort <- do.call(

        rbind,

        lapply(

            split(design, design$disease),

            function(z) {

                data.frame(

                    group = as.character(z$disease[1]),

                    samples = nrow(z),

                    age10_mean = mean(z$age10),

                    age10_SD = sd(z$age10),

                    age10_median = median(z$age10),

                    age10_min = min(z$age10),

                    age10_max = max(z$age10),

                    male_samples = sum(z$sexM),

                    male_fraction = mean(z$sexM),

                    median_retained_library_size = median(

                        z$library_size
                    ),

                    median_DESeq2_size_factor = median(

                        z$size_factor
                    )
                )
            }
        )
    )

    save_table(

        cohort,

        "cohort_covariate_summary"
    )

    a <- design[design$case == 1, ]
    b <- design[design$case == 0, ]

    standardised_difference <- function(x, y) {

        denominator <- sqrt(

            (var(x) + var(y)) / 2
        )

        if (

            !is.finite(denominator) ||

            denominator == 0

        ) {

            return(NA_real_)
        }

        (mean(x) - mean(y)) / denominator
    }

    balance <- data.frame(

        covariate = c(

            "Age model covariate",

            "Male indicator",

            "Log10 retained count total",

            "Log10 DESeq2 size factor"
        ),

        standardised_difference = c(

            standardised_difference(

                a$age10, b$age10
            ),

            standardised_difference(

                a$sexM, b$sexM
            ),

            standardised_difference(

                log10(a$library_size),

                log10(b$library_size)
            ),

            standardised_difference(

                log10(a$size_factor),

                log10(b$size_factor)
            )
        )
    )

    save_table(

        balance,

        "cohort_standardised_differences"
    )

    # Sample-level output is local-only.

    save_table(

        design,

        "cohort_sample_diagnostics",

        local = TRUE
    )

    p <- ggplot(

        balance,

        aes(

            standardised_difference,

            reorder(

                covariate,

                standardised_difference
            )
        )
    ) +

        geom_vline(

            xintercept = 0,

            colour = "grey50"
        ) +

        geom_vline(

            xintercept = c(-.1, .1),

            linetype = 3,

            colour = "grey65"
        ) +

        geom_point(

            size = 4,

            colour = "#2166AC"
        ) +

        labs(

            title = "Cohort covariate and technical imbalance",

            subtitle = "140 RA and 25 healthy samples",

            x = "Standardised mean difference: RA minus healthy",

            y = NULL,

            caption = paste(

                "Dotted lines denote descriptive 0.1 reference values.",

                "Not tests of confounding."
            )
        )

    save_plot(

        p,

        "H09_Cohort_balance"
    )

    p <- ggplot(

        design,

        aes(

            disease,

            log10(library_size),

            colour = disease
        )
    ) +

        geom_boxplot(

            width = .4,

            outlier.shape = NA
        ) +

        geom_point(

            position = position_jitter(

                width = .08,

                height = 0,

                seed = 20261223
            ),

            alpha = .5,

            size = 2
        ) +

        scale_colour_manual(

            values = c(

                healthy = "#2166AC",

                RA = "#D55E00"
            )
        ) +

        labs(

            title = "Retained-feature count totals",

            subtitle = "140 RA and 25 healthy samples",

            x = NULL,

            y = "log10 total raw counts",

            caption = paste(

                "Counts are from retained features only.",

                "Local sample-level review."
            )
        ) +

        theme(legend.position = "none")

    save_plot(

        p,

        "LOCAL_H10_Cohort_library_sizes"
    )

    print(cohort)
    print(balance)
})

# ==================================================
# 6. ABUNDANCE-STRATIFIED DISCOVERY ANALYSIS
# ==================================================

safe_module("Abundance_stratified_discoveries", {

    idx <- match(

        results$feature_id,

        historical$feature_id
    )

    stopifnot(!anyNA(idx))

    results$logCPM <- historical$logCPM[idx]

    boundaries <- c(

        -Inf, 0, 2, 4, 6, 8, Inf
    )

    labels <- c(

        "Below 0",

        "0 to 2",

        "2 to 4",

        "4 to 6",

        "6 to 8",

        "Above 8"
    )

    results$abundance <- cut(

        results$logCPM,

        breaks = boundaries,

        labels = labels,

        right = FALSE
    )

    stopifnot(!anyNA(results$abundance))

    stratified <- do.call(

        rbind,

        lapply(

            split(

                results,

                interaction(

                    results$method,

                    results$threshold,

                    results$abundance,

                    drop = TRUE
                )
            ),

            function(z) {

                n <- nrow(z)

                available <- sum(

                    is.finite(z$pvalue)
                )

                discoveries <- sum(

                    z$FDR < alpha,

                    na.rm = TRUE
                )

                data.frame(

                    method = z$method[1],

                    threshold = z$threshold[1],

                    abundance = as.character(z$abundance[1]),

                    family_records = n,

                    available = available,

                    discoveries = discoveries,

                    discovery_fraction_all = discoveries / n,

                    discovery_fraction_available =

                        if (available > 0) {

                            discoveries / available

                        } else NA_real_
                )
            }
        )
    )

    stratified$abundance <- factor(

        stratified$abundance,

        levels = labels
    )

    save_table(

        stratified,

        "abundance_stratified_discovery_summary"
    )

    z <- stratified[

        stratified$method != "Historical_edgeR_QL",

    ]

    z$method <- ifelse(

        z$method == "Limma_voom",

        "limma",

        z$method
    )

    p <- ggplot(

        z,

        aes(

            abundance,

            discovery_fraction_all,

            colour = method,

            group = method
        )
    ) +

        geom_line(linewidth = .9) +

        geom_point(size = 2.5) +

        facet_wrap(

            ~threshold,

            labeller = label_both
        ) +

        scale_colour_manual(

            values = c(

                DESeq2 = "#2166AC",

                limma = "#D55E00"
            )
        ) +

        scale_y_continuous(

            limits = c(0, 1),

            labels = scales::label_percent()
        ) +

        labs(

            title = "Expression abundance and discovery burden",

            subtitle = "Age- and sex-adjusted RA versus healthy",

            x = "Historical average log2 CPM interval",

            y = "Fraction of feature records discovered",

            colour = NULL,

            caption = paste(

                "Original whole-family BH correction retained.",

                "Unavailable tests remain in the denominator."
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

        "H11_Abundance_stratified_discoveries",

        13, 5.5
    )
})

# ==================================================
# 7. DISCORDANT CROSS-METHOD RESULTS
# ==================================================

safe_module("Cross_method_discordant_features", {

    a <- results[

        results$method == "DESeq2" &

        results$threshold == 0,

    ]

    b <- results[

        results$method == "Limma_voom" &

        results$threshold == 0,

    ]

    m <- merge(

        a,

        b,

        by = "feature_id",

        suffixes = c("_DESeq2", "_limma")
    )

    z <- m[

        !is.na(m$FDR_DESeq2) &

        !is.na(m$FDR_limma) &

        m$FDR_DESeq2 < alpha &

        m$FDR_limma < alpha &

        sign(m$log2FC_DESeq2) !=

        sign(m$log2FC_limma),

    ]

    stopifnot(nrow(z) == 6)

    z <- merge(

        z,

        gene,

        by = "feature_id"
    )

    save_table(

        z,

        "discordant_feature_details",

        local = TRUE
    )

    summary <- data.frame(

        discordant_features = nrow(z),

        median_DESeq2_absolute_effect = median(

            abs(z$log2FC_DESeq2)
        ),

        median_limma_absolute_effect = median(

            abs(z$log2FC_limma)
        ),

        maximum_group_zero_fraction = max(

            z$maximum_group_zero_fraction
        ),

        edgeR_agrees_with_DESeq2 = sum(

            sign(z$edgeR_log2FC) ==

            sign(z$log2FC_DESeq2)
        ),

        edgeR_agrees_with_limma = sum(

            sign(z$edgeR_log2FC) ==

            sign(z$log2FC_limma)
        )
    )

    save_table(

        summary,

        "discordant_feature_summary"
    )

    print(summary)
})

# ==================================================
# 8. DISEASE-STAGE CONTRASTS
# FULL TESTING FAMILIES ONLY
# ==================================================

safe_module("Disease_stage_comparison", {

    secondary <- file.path(

        bulk,

        "stages/secondary/results"
    )

    contrast_names <- c(

        "C01_early_RA_vs_healthy",

        "C02_established_RA_vs_healthy",

        "C03_established_vs_early_RA",

        "C04_all_RA_vs_OA"
    )

    expected <- c(

        19668,

        20134,

        19835,

        20463
    )

    contrasts <- list()

    for (i in seq_along(contrast_names)) {

        name <- contrast_names[i]

        x <- read_table(

            file.path(

                secondary,

                paste0(name, "_results.tsv")
            )
        )

        stopifnot(

            nrow(x) == expected[i],

            !anyDuplicated(x$feature_id),

            all(is.finite(x$PValue)),

            all(x$PValue >= 0),

            all(x$PValue <= 1),

            all(is.finite(x$FDR)),

            all(is.finite(x$logFC)),

            max(abs(

                p.adjust(x$PValue, "BH") -

                x$FDR

            )) < 1e-8
        )

        contrasts[[name]] <- x

        cat(

            "PASS:", name,

            "| features:", nrow(x),

            "| discoveries:", sum(x$FDR < .05),

            "\n"
        )
    }

    # Reconstruct the pooled secondary testing family.

    combined <- do.call(

        rbind,

        lapply(

            names(contrasts),

            function(name) {

                transform(

                    contrasts[[name]],

                    contrast = name
                )[
                    ,
                    c(

                        "feature_id",

                        "contrast",

                        "logFC",

                        "PValue",

                        "FDR"
                    )
                ]
            }
        )
    )

    combined$pooled_FDR <-

        p.adjust(combined$PValue, "BH")

    stopifnot(nrow(combined) == sum(expected))

    summary <- do.call(

        rbind,

        lapply(

            split(combined, combined$contrast),

            function(z) {

                data.frame(

                    contrast = z$contrast[1],

                    tested_features = nrow(z),

                    local_discoveries = sum(

                        z$FDR < alpha
                    ),

                    pooled_discoveries = sum(

                        z$pooled_FDR < alpha
                    ),

                    local_fraction = mean(

                        z$FDR < alpha
                    ),

                    pooled_fraction = mean(

                        z$pooled_FDR < alpha
                    )
                )
            }
        )
    )

    save_table(

        summary,

        "secondary_full_family_audit"
    )

    old_summary <- read_table(

        file.path(

            secondary,

            "secondary_model_summary.tsv"
        )
    )

    check <- merge(

        summary,

        old_summary[
            ,
            c(

                "contrast",

                "secondary_family_significant"
            )
        ],

        by = "contrast"
    )

    check$pooled_count_matches_historical <-

        check$pooled_discoveries ==

        check$secondary_family_significant

    save_table(

        check,

        "secondary_pooled_count_verification"
    )

    # Compare early and established RA effects on the
    # common universe. These analyses share controls.

    early <- contrasts[[contrast_names[1]]]

    established <- contrasts[[contrast_names[2]]]

    stage <- contrasts[[contrast_names[3]]]

    matched <- merge(

        early[
            ,
            c("feature_id", "logFC", "FDR")
        ],

        established[
            ,
            c("feature_id", "logFC", "FDR")
        ],

        by = "feature_id",

        suffixes = c("_early", "_established")
    )

    stopifnot(nrow(matched) > 0)

    early_sig <- matched$FDR_early < alpha

    established_sig <- matched$FDR_established < alpha

    same_direction <-

        sign(matched$logFC_early) ==

        sign(matched$logFC_established)

    matched$evidence <- ifelse(

        early_sig & established_sig & same_direction,

        "Both: same direction",

        ifelse(

            early_sig & established_sig & !same_direction,

            "Both: opposite direction",

            ifelse(

                early_sig,

                "Early only",

                ifelse(

                    established_sig,

                    "Established only",

                    "Neither"
                )
            )
        )
    )

    matched$evidence <- factor(

        matched$evidence,

        levels = c(

            "Both: same direction",

            "Both: opposite direction",

            "Early only",

            "Established only",

            "Neither"
        )
    )

    summary2 <- data.frame(

        comparable_features = nrow(matched),

        effect_spearman = cor(

            matched$logFC_early,

            matched$logFC_established,

            method = "spearman"
        ),

        early_only = sum(

            early_sig & !established_sig
        ),

        established_only = sum(

            !early_sig & established_sig
        ),

        shared_directional = sum(

            early_sig & established_sig & same_direction
        ),

        shared_opposite = sum(

            early_sig & established_sig & !same_direction
        ),

        neither = sum(

            !early_sig & !established_sig
        )
    )

    save_table(

        summary2,

        "early_established_RA_concordance"
    )

    # Distinguish discovery-set asymmetry from actual
    # evidence of a difference between disease stages.

    stage_joined <- merge(

        matched,

        stage[
            ,
            c("feature_id", "logFC", "FDR")
        ],

        by = "feature_id"
    )

    names(stage_joined)[

        names(stage_joined) == "logFC"

    ] <- "direct_stage_logFC"

    names(stage_joined)[

        names(stage_joined) == "FDR"

    ] <- "direct_stage_FDR"

    stage_joined$direct_stage_significant <-

        stage_joined$direct_stage_FDR < alpha

    stage_summary <- do.call(

        rbind,

        lapply(

            split(

                stage_joined,

                stage_joined$evidence,

                drop = TRUE
            ),

            function(z) {

                data.frame(

                    discovery_category =

                        as.character(z$evidence[1]),

                    comparable_features = nrow(z),

                    significant_direct_stage_contrast =

                        sum(z$direct_stage_significant),

                    fraction_with_stage_evidence =

                        mean(z$direct_stage_significant)
                )
            }
        )
    )

    save_table(

        stage_summary,

        "direct_stage_evidence_summary"
    )

    save_table(

        stage_joined,

        "matched_stage_feature_evidence",

        local = TRUE
    )

    save_table(

        combined,

        "secondary_pooled_feature_results",

        local = TRUE
    )

    p <- ggplot(

        matched,

        aes(

            logFC_early,

            logFC_established,

            colour = evidence
        )
    ) +

        geom_point(

            size = .7,

            alpha = .5
        ) +

        geom_abline(

            slope = 1,

            intercept = 0,

            linetype = 2
        ) +

        geom_hline(

            yintercept = 0,

            colour = "grey70"
        ) +

        geom_vline(

            xintercept = 0,

            colour = "grey70"
        ) +

        coord_equal() +

        scale_colour_manual(

            values = c(

                "Both: same direction" = "#2166AC",

                "Both: opposite direction" = "#A51C30",

                "Early only" = "#D55E00",

                "Established only" = "#007F73",

                "Neither" = "#C4C9CE"
            )
        ) +

        labs(

            title = "Early and established RA expression concordance",

            subtitle = sprintf(

                "%s common features; Spearman rho = %.3f",

                scales::comma(summary2$comparable_features),

                summary2$effect_spearman
            ),

            x = "Early RA versus healthy log2 fold change",

            y = "Established RA versus healthy log2 fold change",

            colour = NULL,

            caption = paste(

                "Comparisons share healthy controls.",

                "Concordance is not independent replication."
            )
        ) +

        guides(

            colour = guide_legend(nrow = 2)
        )

    save_plot(

        p,

        "H12_Early_established_RA_concordance",

        10, 8
    )

    p <- ggplot(

        stage_summary,

        aes(

            fraction_with_stage_evidence,

            reorder(

                discovery_category,

                fraction_with_stage_evidence
            )
        )
    ) +

        geom_col(

            width = .65,

            fill = "#007F73"
        ) +

        geom_text(

            aes(

                label = paste0(

                    significant_direct_stage_contrast,

                    "/",

                    comparable_features
                )
            ),

            hjust = -.1,

            size = 3.5
        ) +

        scale_x_continuous(

            labels = scales::label_percent(),

            expand = expansion(mult = c(0, .3))
        ) +

        labs(

            title = "Evidence from the direct disease-stage contrast",

            subtitle = "Established versus early RA",

            x = "Fraction significant in the direct stage comparison",

            y = NULL,

            caption = paste(

                "Significant in one disease-versus-healthy contrast",

                "alone does not establish a stage difference."
            )
        )

    save_plot(

        p,

        "H13_Direct_stage_evidence"
    )

    summary$contrast_label <- c(

        "Early RA vs healthy",

        "Established RA vs healthy",

        "Established vs early RA",

        "RA vs OA"

    )[match(summary$contrast, contrast_names)]

    p <- ggplot(

        summary,

        aes(

            local_fraction,

            reorder(contrast_label, local_fraction)
        )
    ) +

        geom_col(

            width = .65,

            fill = "#2166AC"
        ) +

        geom_text(

            aes(

                label = paste0(

                    scales::comma(local_discoveries),

                    "/",

                    scales::comma(tested_features)
                )
            ),

            hjust = -.1
        ) +

        scale_x_continuous(

            labels = scales::label_percent(),

            limits = c(0, 1.05)
        ) +

        labs(

            title = "Differential expression across disease contrasts",

            x = "Fraction of features with local FDR below 0.05",

            y = NULL,

            caption = paste(

                "Different sample sizes and feature universes.",

                "Discovery burden is not a direct measure of biological distance."
            )
        )

    save_plot(

        p,

        "H14_Secondary_contrast_summary"
    )

    print(summary)
    print(summary2)
    print(stage_summary)
    print(check)
})

# ==================================================
# 9. CORRECTED FORMAL MINIMUM-EFFECT VOLCANO
# ==================================================

safe_module("Final_formal_effect_volcano", {

    z <- results[

        results$threshold > 0 &

        results$method %in%

            c("DESeq2", "Limma_voom"),

    ]

    z$method <- ifelse(

        z$method == "Limma_voom",

        "limma",

        z$method
    )

    plot_audit <- do.call(

        rbind,

        lapply(

            split(

                z,

                interaction(

                    z$method,

                    z$threshold,

                    drop = TRUE
                )
            ),

            function(x) {

                data.frame(

                    method = x$method[1],

                    threshold = x$threshold[1],

                    family_size = nrow(x),

                    unavailable_FDR = sum(

                        is.na(x$FDR)
                    ),

                    zero_FDR = sum(

                        x$FDR == 0,

                        na.rm = TRUE
                    ),

                    nonfinite_effect = sum(

                        !is.finite(x$log2FC)
                    )
                )
            }
        )
    )

    save_table(

        plot_audit,

        "formal_volcano_plotting_audit"
    )

    z <- z[

        is.finite(z$FDR) &

        z$FDR > 0 &

        is.finite(z$log2FC),

    ]

    z$neglogFDR <- -log10(z$FDR)

    z$classification <- ifelse(

        z$FDR < alpha & z$log2FC > 0,

        "Higher in RA",

        ifelse(

            z$FDR < alpha & z$log2FC < 0,

            "Lower in RA",

            "Not significant"
        )
    )

    guides <- unique(

        z[
            ,
            c("method", "threshold")
        ]
    )

    guides_negative <- transform(

        guides,

        boundary = -threshold
    )

    guides_positive <- transform(

        guides,

        boundary = threshold
    )

    guides <- rbind(

        guides_negative,

        guides_positive
    )

    p <- ggplot(

        z,

        aes(

            log2FC,

            neglogFDR,

            colour = classification
        )
    ) +

        geom_point(

            size = .6,

            alpha = .5
        ) +

        geom_hline(

            yintercept = -log10(alpha),

            linetype = 2
        ) +

        geom_vline(

            data = guides,

            aes(xintercept = boundary),

            inherit.aes = FALSE,

            linetype = 3,

            colour = "grey40"
        ) +

        facet_grid(

            threshold ~ method,

            labeller = labeller(

                threshold = function(x) {

                    paste0("Minimum |log2FC| = ", x)
                }
            )
        ) +

        scale_colour_manual(

            values = c(

                "Higher in RA" = "#D55E00",

                "Lower in RA" = "#2166AC",

                "Not significant" = "#BEC4CA"
            )
        ) +

        labs(

            title = "Formal minimum-effect differential expression",

            subtitle =

                "RA versus healthy; 140 cases and 25 controls; age and sex adjusted",

            x = "Estimated log2 fold change",

            y = "-log10 BH FDR",

            colour = NULL,

            caption = paste(

                "Vertical lines denote tested effect thresholds.",

                "Zero or unavailable FDR values omitted and counted separately."
            )
        )

    save_plot(

        p,

        "H15_Final_bulk_formal_volcano",

        12, 9
    )
})

# ==================================================
# 10. FINAL SCIENTIFIC AND COMPUTATIONAL RECORD
# ==================================================

save_table(

    gene,

    "complete_bulk_feature_diagnostics",

    local = TRUE
)

writeLines(

    capture.output(sessionInfo()),

    file.path(

        out,

        "provenance",

        "R_session_info.txt"
    )
)

cat("\n===== FINAL MODULE STATUS =====\n")

print(do.call(rbind, status))

cat("\nBULK BIOLOGICAL INVESTIGATION FINISHED\n")
