
options(warn = 1, digits = 15)

.libPaths(
    c(Sys.getenv("IGA_R_LIBRARY"), .Library),
    include.site = FALSE
)

library(ggplot2)

root <- Sys.getenv("ROOT")
bulk <- Sys.getenv("BULK")
previous <- Sys.getenv("PREVIOUS")
out <- Sys.getenv("OUT")

stopifnot(
    as.character(packageVersion("ggplot2")) == "4.0.4",
    identical(
        normalizePath(find.package("ggplot2")),
        normalizePath(
            file.path(
                Sys.getenv("IGA_R_LIBRARY"),
                "ggplot2"
            )
        )
    )
)

alpha <- .05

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
        plot.subtitle = element_text(
            size = 10,
            colour = "#555555"
        ),
        plot.caption = element_text(
            size = 9,
            hjust = 0
        ),
        strip.background = element_blank(),
        strip.text = element_text(face = "bold"),
        legend.position = "bottom",
        plot.margin = margin(12, 18, 12, 12)
    )
)

# ==================================================
# 1. RECONSTRUCT FOUR SECONDARY TESTING FAMILIES
# ==================================================

secondary <- file.path(
    bulk,
    "stages/secondary/results"
)

specification <- data.frame(

    contrast = c(
        "C01_early_RA_vs_healthy",
        "C02_established_RA_vs_healthy",
        "C03_established_vs_early_RA",
        "C04_all_RA_vs_OA"
    ),

    label = c(
        "Early RA vs healthy",
        "Established RA vs healthy",
        "Established vs early RA",
        "RA vs osteoarthritis"
    ),

    cases = c(57, 83, 83, 140),

    controls = c(25, 25, 57, 14),

    expected_features = c(
        19668, 20134, 19835, 20463
    ),

    expected_local = c(
        13534, 14603, 1896, 13442
    )
)

families <- vector(
    "list",
    nrow(specification)
)

for (i in seq_len(nrow(specification))) {

    name <- specification$contrast[i]

    x <- read_table(
        file.path(
            secondary,
            paste0(name, "_results.tsv")
        )
    )

    stopifnot(
        nrow(x) ==
            specification$expected_features[i],

        !anyDuplicated(x$feature_id),

        all(is.finite(x$PValue)),

        all(x$PValue >= 0 & x$PValue <= 1),

        all(is.finite(x$FDR)),

        all(is.finite(x$logFC))
    )

    recomputed <- p.adjust(
        x$PValue,
        method = "BH"
    )

    stopifnot(
        max(abs(recomputed - x$FDR)) < 1e-8,

        sum(recomputed < alpha) ==
            specification$expected_local[i]
    )

    # Explicitly assign the contrast as a vector.
    # Avoid transform() column-name ambiguity.

    families[[i]] <- data.frame(
        contrast = rep(name, nrow(x)),
        feature_id = x$feature_id,
        logFC = x$logFC,
        pvalue = x$PValue,
        local_FDR = recomputed
    )

    cat(
        "PASS:", name,
        "| tested:", nrow(x),
        "| local:", sum(recomputed < alpha),
        "\n"
    )
}

combined <- do.call(rbind, families)

stopifnot(
    nrow(combined) == 80100,

    length(unique(combined$contrast)) == 4,

    !anyDuplicated(
        combined[, c("contrast", "feature_id")]
    )
)

combined$pooled_FDR <- p.adjust(
    combined$pvalue,
    method = "BH"
)

summary <- do.call(
    rbind,
    lapply(
        seq_len(nrow(specification)),
        function(i) {

            name <- specification$contrast[i]

            z <- combined[
                combined$contrast == name,
            ]

            stopifnot(
                nrow(z) ==
                    specification$expected_features[i]
            )

            data.frame(
                contrast = name,

                label = specification$label[i],

                cases = specification$cases[i],

                controls = specification$controls[i],

                tested_features = nrow(z),

                local_discoveries =
                    sum(z$local_FDR < alpha),

                pooled_discoveries =
                    sum(z$pooled_FDR < alpha),

                local_fraction =
                    mean(z$local_FDR < alpha),

                pooled_fraction =
                    mean(z$pooled_FDR < alpha),

                higher_in_case =
                    sum(
                        z$local_FDR < alpha &
                        z$logFC > 0
                    ),

                lower_in_case =
                    sum(
                        z$local_FDR < alpha &
                        z$logFC < 0
                    )
            )
        }
    )
)

stopifnot(
    nrow(summary) == 4,

    sum(summary$tested_features) == 80100,

    sum(summary$local_discoveries) == 43475,

    all(
        summary$higher_in_case +
        summary$lower_in_case ==
        summary$local_discoveries
    )
)

save_table(
    summary,
    "secondary_full_family_audit"
)

save_table(
    combined,
    "secondary_pooled_feature_results",
    local = TRUE
)

# ==================================================
# 2. VERIFY HISTORICAL POOLED COUNTS
# ==================================================

historical <- read_table(
    file.path(
        secondary,
        "secondary_model_summary.tsv"
    )
)

stopifnot(
    nrow(historical) == 4,
    !anyDuplicated(historical$contrast)
)

idx <- match(
    summary$contrast,
    historical$contrast
)

stopifnot(!anyNA(idx))

verification <- data.frame(
    contrast = summary$contrast,

    tested = summary$tested_features,

    historical_local =
        historical$significant[idx],

    recomputed_local =
        summary$local_discoveries,

    historical_pooled =
        historical$secondary_family_significant[idx],

    recomputed_pooled =
        summary$pooled_discoveries
)

verification$local_match <-
    verification$historical_local ==
    verification$recomputed_local

verification$pooled_match <-
    verification$historical_pooled ==
    verification$recomputed_pooled

save_table(
    verification,
    "secondary_pooled_count_verification"
)

stopifnot(all(verification$local_match))

print(verification)

if (!all(verification$pooled_match)) {

    warning(
        "Historical pooled counts differ. ",
        "Inspect original secondary-family definition. ",
        "The new results are explicitly labelled ",
        "as reconstructed BH across 80,100 records."
    )
}

# ==================================================
# 3. H14 — CORRECT SECONDARY CONTRAST FIGURE
# ==================================================

d <- rbind(
    data.frame(
        label = summary$label,
        tested = summary$tested_features,
        discoveries = summary$local_discoveries,
        fraction = summary$local_fraction,
        correction = "Within contrast"
    ),

    data.frame(
        label = summary$label,
        tested = summary$tested_features,
        discoveries = summary$pooled_discoveries,
        fraction = summary$pooled_fraction,
        correction = "Pooled across four contrasts"
    )
)

d$label <- factor(
    d$label,
    levels = rev(specification$label)
)

d$correction <- factor(
    d$correction,
    levels = c(
        "Within contrast",
        "Pooled across four contrasts"
    )
)

d$count_label <- paste0(
    scales::comma(d$discoveries),
    "/",
    scales::comma(d$tested)
)

p <- ggplot(
    d,
    aes(
        fraction,
        label,
        fill = correction
    )
) +
    geom_col(
        position = position_dodge(.8),
        width = .68
    ) +
    geom_text(
        aes(label = count_label),
        position = position_dodge(.8),
        hjust = -.08,
        size = 3.4
    ) +
    scale_fill_manual(
        values = c(
            "Within contrast" = "#2166AC",
            "Pooled across four contrasts" = "#D55E00"
        )
    ) +
    scale_x_continuous(
        breaks = seq(0, 1, .2),
        labels = scales::label_percent(
            accuracy = 1
        ),
        limits = c(0, 1)
    ) +
    labs(
        title =
            "Differential expression across disease contrasts",

        subtitle =
            "Four complete testing families; 80,100 feature-contrast records",

        x =
            "Fraction of features with BH FDR below 0.05",

        y = NULL,

        fill = NULL,

        caption = paste(
            "Pooled correction reconstructed across all four contrasts.",
            "Discovery burden is not a measure of biological distance."
        )
    )

save_plot(
    p,
    "H14_Secondary_contrast_summary",
    12, 6.5
)

# ==================================================
# 4. H09 — FIX COHORT BALANCE AXIS
# ==================================================

balance <- read_table(
    file.path(
        previous,
        "tables/cohort_standardised_differences.tsv"
    )
)

stopifnot(
    nrow(balance) == 4,
    all(is.finite(
        balance$standardised_difference
    ))
)

balance$display <- sprintf(
    "%.2f",
    balance$standardised_difference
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
        colour = "grey60"
    ) +
    geom_point(
        size = 4,
        colour = "#2166AC"
    ) +
    geom_text(
        aes(label = display),
        nudge_y = .18,
        size = 3.7
    ) +
    scale_x_continuous(
        labels = scales::label_number(
            accuracy = .1
        ),
        expand = expansion(
            mult = c(.12, .12)
        )
    ) +
    scale_y_discrete(
        expand = expansion(add = .6)
    ) +
    labs(
        title = "Cohort covariate and technical imbalance",

        subtitle = "140 RA and 25 healthy samples",

        x = "Standardised mean difference: RA minus healthy",

        y = NULL,

        caption = paste(
            "Reference lines at +/-0.1 are descriptive.",
            "Covariate balance does not establish absence of confounding."
        )
    )

save_plot(
    p,
    "H09_Cohort_balance",
    10, 5.5
)

# ==================================================
# 5. H13 — DIRECT DISEASE-STAGE EVIDENCE
# ==================================================

stage <- read_table(
    file.path(
        previous,
        "tables/direct_stage_evidence_summary.tsv"
    )
)

stopifnot(
    all(stage$comparable_features > 0),

    all(
        stage$significant_direct_stage_contrast <=
        stage$comparable_features
    )
)

stage$fraction <-
    stage$significant_direct_stage_contrast /
    stage$comparable_features

stage$label <- paste0(
    stage$significant_direct_stage_contrast,
    "/",
    stage$comparable_features
)

stage$small_denominator <-
    stage$comparable_features < 10

p <- ggplot(
    stage,
    aes(
        fraction,
        reorder(
            discovery_category,
            fraction
        )
    )
) +
    geom_segment(
        aes(
            x = 0,
            xend = fraction,
            yend = reorder(
                discovery_category,
                fraction
            )
        ),
        colour = "#A8B4BF",
        linewidth = .8
    ) +
    geom_point(
        aes(shape = small_denominator),
        colour = "#007F73",
        size = 4
    ) +
    geom_text(
        aes(label = label),
        nudge_y = .2,
        hjust = ifelse(
            stage$fraction > .9,
            1.1,
            -.15
        ),
        size = 3.6
    ) +
    scale_shape_manual(
        values = c(
            "TRUE" = 1,
            "FALSE" = 16
        ),
        labels = c(
            "TRUE" = "Fewer than 10 features",
            "FALSE" = "At least 10 features"
        )
    ) +
    scale_x_continuous(
        limits = c(0, 1),
        breaks = seq(0, 1, .25),
        labels = scales::label_percent()
    ) +
    scale_y_discrete(
        expand = expansion(add = .6)
    ) +
    labs(
        title =
            "Direct evidence of disease-stage differences",

        subtitle =
            "Established versus early RA",

        x =
            "Fraction significant in direct stage comparison",

        y = NULL,

        shape = NULL,

        caption = paste(
            "The 100% result is based on only two features.",
            "Discovery-set asymmetry alone is not evidence",
            "of a stage-specific effect."
        )
    )

save_plot(
    p,
    "H13_Direct_stage_evidence",
    11, 6
)

# ==================================================
# 6. H11 — ABUNDANCE STRATIFICATION
# ==================================================

abundance <- read_table(
    file.path(
        previous,
        "tables/abundance_stratified_discovery_summary.tsv"
    )
)

abundance_levels <- c(
    "Below 0",
    "0 to 2",
    "2 to 4",
    "4 to 6",
    "6 to 8",
    "Above 8"
)

abundance$abundance <- factor(
    abundance$abundance,
    levels = abundance_levels
)

stopifnot(!anyNA(abundance$abundance))

stopifnot(
    all(abundance$family_records > 0),

    all(
        abundance$discoveries <=
        abundance$available
    )
)

z <- abundance[
    abundance$method %in%
        c("DESeq2", "Limma_voom"),
]

denominator <- aggregate(
    family_records ~ method + threshold,
    z,
    sum
)

stopifnot(
    nrow(denominator) == 6,
    all(denominator$family_records == 20177)
)

n <- z[
    z$method == "Limma_voom" &
    z$threshold == 0,
]

stopifnot(
    nrow(n) == 6,
    sum(n$family_records) == 20177
)

n <- n[
    match(
        abundance_levels,
        as.character(n$abundance)
    ),
]

bin_labels <- paste0(
    c(
        "<0",
        "[0,2)",
        "[2,4)",
        "[4,6)",
        "[6,8)",
        ">=8"
    ),
    "\n(n=",
    scales::comma(n$family_records),
    ")"
)

z$method <- ifelse(
    z$method == "Limma_voom",
    "limma",
    "DESeq2"
)

z$threshold <- factor(
    z$threshold,
    levels = c(0, .5, 1),
    labels = c(
        "Ordinary expression test",
        "Minimum |log2FC| = 0.5",
        "Minimum |log2FC| = 1"
    )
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
    geom_point(size = 2.7) +
    facet_wrap(~threshold) +
    scale_x_discrete(
        labels = setNames(
            bin_labels,
            abundance_levels
        )
    ) +
    scale_y_continuous(
        limits = c(0, 1),
        breaks = seq(0, 1, .25),
        labels = scales::label_percent()
    ) +
    scale_colour_manual(
        values = c(
            DESeq2 = "#2166AC",
            limma = "#D55E00"
        )
    ) +
    labs(
        title = "Expression abundance and discovery burden",

        subtitle = paste(
            "140 RA versus 25 healthy samples;",
            "age and sex adjusted"
        ),

        x = "Historical average log2 CPM interval",

        y = "Fraction of retained features discovered",

        colour = NULL,

        caption = paste(
            "Bin denominators shown on x-axis.",
            "Whole-family BH adjustment retained.",
            "Unavailable tests remain in the denominator."
        )
    ) +
    theme(
        axis.text.x = element_text(size = 8)
    )

save_plot(
    p,
    "H11_Abundance_stratified_discoveries",
    15, 6
)

# ==================================================
# 7. H08 — IMPROVED TEST AVAILABILITY
# ==================================================

availability <- read_table(
    file.path(
        previous,
        "tables/DESeq2_unavailable_test_summary.tsv"
    )
)

stopifnot(
    availability$retained_features == 20177,

    availability$unavailable_original == 289,

    availability$restored_without_Cooks_filter == 289,

    availability$still_unavailable == 0
)

availability_plot <- data.frame(
    group = factor(
        c(
            "Originally available",
            "Cook's-filtered"
        ),
        levels = c(
            "Cook's-filtered",
            "Originally available"
        )
    ),
    count = c(19888, 289)
)

availability_plot$fraction <-
    availability_plot$count / 20177

p <- ggplot(
    availability_plot,
    aes(
        fraction,
        1,
        fill = group
    )
) +
    geom_col(
        width = .35,
        position = "stack"
    ) +
    scale_fill_manual(
        values = c(
            "Originally available" = "#2166AC",
            "Cook's-filtered" = "#D55E00"
        )
    ) +
    scale_x_continuous(
        limits = c(0, 1),
        labels = scales::label_percent(),
        expand = expansion(mult = 0)
    ) +
    labs(
        title = "DESeq2 probability-test availability",

        subtitle =
            "19,888 available; 289 filtered; 20,177 retained",

        x = "Fraction of retained features",

        y = NULL,

        fill = NULL,

        caption = paste(
            "All 289 missing probabilities return when",
            "Cook's filtering is disabled diagnostically.",
            "Original inference remains unchanged."
        )
    ) +
    theme(
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.line.y = element_blank()
    )

save_plot(
    p,
    "H08_DESeq2_test_availability",
    10, 4
)

# ==================================================
# 8. SCIENTIFIC VALIDATION SUMMARY
# ==================================================

validation <- data.frame(
    check = c(
        "Four full secondary contrast families",
        "80,100 feature-contrast tests",
        "Historical local BH discoveries reproduced",
        "Historical pooled BH discovery counts",
        "Cohort axis formatting",
        "Direct-stage percentage axis",
        "Abundance denominators verified",
        "DESeq2 missingness explained"
    ),
    status = c(
        "PASS",
        "PASS",
        "PASS",
        if (all(verification$pooled_match)) {
            "PASS"
        } else {
            "REVIEW_REQUIRED"
        },
        "PASS",
        "PASS",
        "PASS",
        "PASS"
    )
)

save_table(
    validation,
    "final_bulk_validation"
)

writeLines(
    capture.output(sessionInfo()),
    file.path(
        out,
        "provenance",
        "R_session_info.txt"
    )
)

print(summary)
print(validation)

cat("\nFINAL BULK CORRECTIONS FINISHED\n")
