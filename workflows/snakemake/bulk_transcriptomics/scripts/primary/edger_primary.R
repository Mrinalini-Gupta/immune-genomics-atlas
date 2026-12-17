options(stringsAsFactors = FALSE, digits = 16)

root <- Sys.getenv("IGA_ROOT")
eda <- Sys.getenv("IGA_EDA")
run <- Sys.getenv("IGA_RUN")

out <- file.path(run, "results")
fig <- file.path(run, "figures")

project <- file.path(root, "environments/r")
setwd(project)
source(file.path(project, "renv/activate.R"))

library(edgeR)
library(limma)

stopifnot(packageVersion("edgeR") >= "4.0.0")

cat("edgeR:", as.character(packageVersion("edgeR")), "\n")
cat("limma:", as.character(packageVersion("limma")), "\n")

writeLines(
    capture.output(sessionInfo()),
    file.path(run, "sessionInfo.txt")
)

write_tsv <- function(x, name) {
    write.table(
        x, file.path(out, name),
        sep = "\t", quote = FALSE,
        row.names = FALSE, na = "NA"
    )
}

obj <- readRDS(
    file.path(eda, "results/cohort_eda.rds")
)

counts <- obj$counts
metadata <- obj$metadata

dominant <- rownames(counts)[obj$dominant_features]

rm(obj)

stopifnot(
    identical(dim(counts), c(25049L, 218L)),
    identical(colnames(counts), metadata$geo_accession),
    all(is.finite(counts)),
    all(counts >= 0),
    sum(counts != floor(counts)) == 614697,
    length(dominant) == 6
)

qc <- read.delim(
    file.path(eda, "results/library_qc.tsv")
)

stopifnot(
    !anyDuplicated(qc$sample),
    setequal(qc$sample, colnames(counts))
)

metadata$dominant_percent <-
    qc$dominant_feature_percent[
        match(metadata$geo_accession, qc$sample)
    ]

metadata$extreme_composition <-
    metadata$dominant_percent >= 50

stopifnot(sum(metadata$extreme_composition) == 8)

cat("\n===== 3. DEFINE PRIMARY ANALYSIS POPULATION =====\n")

eligible_group <- metadata$group %in% c(
    "healthy", "early_RA", "established_RA"
)

eligible <- eligible_group &
    metadata$adjusted_eligible

d <- metadata[eligible, , drop = FALSE]

d$case <- as.integer(d$group != "healthy")
d$sex <- factor(d$sex, levels = c("F", "M"))

stopifnot(
    nrow(d) == 165,
    sum(d$case == 1) == 140,
    sum(d$case == 0) == 25,
    !anyNA(d$age),
    !anyNA(d$sex),
    all(d$age >= 18)
)

cat("Primary cases:", sum(d$case == 1), "\n")
cat("Primary controls:", sum(d$case == 0), "\n")

print(table(d$case, d$sex))

write_tsv(
    d[, c(
        "geo_accession", "group", "case",
        "age", "sex", "dominant_percent",
        "extreme_composition"
    )],
    "primary_analysis_population.tsv"
)

disposition <- data.frame(
    sample = metadata$geo_accession,
    group = metadata$group,
    primary_inclusion = eligible,
    reason = ifelse(
        !eligible_group, "outside_primary_contrast",
        ifelse(
            is.na(metadata$age), "missing_age",
            ifelse(
                metadata$age < 18, "under_18",
                ifelse(
                    is.na(metadata$sex),
                    "missing_sex", "included"
                )
            )
        )
    )
)

write_tsv(disposition, "sample_disposition.tsv")

cat("\n===== 4. FIX ANALYSIS SPECIFICATION =====\n")

age_center <- mean(d$age)

make_design <- function(data, adjusted = TRUE) {

    data$age10 <- (data$age - age_center) / 10

    data$sex <- droplevels(data$sex)

    design <- if (adjusted) {
        model.matrix(~ age10 + sex + case, data = data)
    } else {
        model.matrix(~ case, data = data)
    }

    stopifnot(
        nrow(design) == nrow(data),
        qr(design)$rank == ncol(design),
        nrow(design) > ncol(design),
        "case" %in% colnames(design)
    )

    rownames(design) <- data$geo_accession
    design
}

primary_design <- make_design(d)

stopifnot(
    qr(primary_design)$rank == 4,
    nrow(primary_design) - ncol(primary_design) == 161
)

base_y <- DGEList(
    counts = counts[, d$geo_accession, drop = FALSE]
)

keep <- filterByExpr(
    base_y, design = primary_design
)

universe <- rownames(base_y)[keep]

stopifnot(length(universe) >= 500)

write_tsv(
    data.frame(
        feature_id = rownames(counts),
        retained_for_primary_test =
            rownames(counts) %in% universe,
        dominant_feature =
            rownames(counts) %in% dominant
    ),
    "primary_feature_universe.tsv"
)

writeLines(
    c(
        "Primary contrast: all RA versus healthy adults",
        "Primary model: age and sex adjusted",
        "Age unit: decades, centred at primary cohort mean",
        "Primary filtering: filterByExpr with primary design",
        "Sensitivity tests use the primary feature universe",
        "Sensitivity all-zero features are omitted and recorded",
        "Normalisation: TMM after primary feature filtering",
        "Primary inference: edgeR modern robust quasi-likelihood",
        "Multiple testing: BH within each analysis",
        "FDR threshold: 0.05",
        "Original fractional counts preserved",
        "No effect-size threshold used for primary significance",
        "No causal or clinical interpretation"
    ),
    file.path(run, "analysis_specification.txt")
)

cat("Primary features retained:", length(universe), "\n")

rm(base_y)

models <- list(
    M01_primary = list(
        data = d, adjusted = TRUE, alternative = FALSE
    ),
    M02_unadjusted = list(
        data = d, adjusted = FALSE, alternative = FALSE
    ),
    M03_no_extreme_composition = list(
        data = d[!d$extreme_composition, , drop = FALSE],
        adjusted = TRUE, alternative = FALSE
    ),
    M04_common_age_range = list(
        data = d[d$age >= 24 & d$age <= 73, , drop = FALSE],
        adjusted = TRUE, alternative = FALSE
    ),
    M05_alternative_TMM = list(
        data = d, adjusted = TRUE, alternative = TRUE
    )
)

cat("\n===== 5. FIT FIVE EDGER MODELS =====\n")

fit_model <- function(name, spec) {

    cat("\nMODEL:", name, "\n")

    data <- spec$data

    stopifnot(
        sum(data$case == 1) > 0,
        sum(data$case == 0) > 0
    )

    design <- make_design(data, spec$adjusted)

    m <- counts[
        universe, data$geo_accession, drop = FALSE
    ]

    nonzero <- rowSums(m) > 0
    omitted <- rownames(m)[!nonzero]

    m <- m[nonzero, , drop = FALSE]

    y <- DGEList(counts = m)

    y <- calcNormFactors(y, method = "TMM")

    standard_factors <- y$samples$norm.factors

    if (spec$alternative) {

        norm_keep <- !rownames(y) %in% dominant

        alt <- DGEList(
            counts = y$counts[norm_keep, , drop = FALSE],
            lib.size = y$samples$lib.size
        )

        alt <- calcNormFactors(alt, method = "TMM")

        y$samples$norm.factors <-
            alt$samples$norm.factors
    }

    stopifnot(
        identical(colnames(y), rownames(design)),
        all(y$samples$norm.factors > 0),
        all(is.finite(y$samples$norm.factors))
    )

    # Modern edgeR QL pipeline; no integer rounding.
    fit <- glmQLFit(
        y,
        design = design,
        robust = TRUE,
        legacy = FALSE
    )

    test <- glmQLFTest(
        fit, coef = which(colnames(design) == "case")
    )

    tab <- topTags(
        test,
        n = Inf,
        adjust.method = "BH",
        sort.by = "none"
    )$table

    stopifnot(
        nrow(tab) == nrow(y),
        identical(rownames(tab), rownames(y)),
        all(is.finite(tab$logFC)),
        all(is.finite(tab$PValue)),
        all(is.finite(tab$FDR)),
        all(tab$PValue >= 0 & tab$PValue <= 1),
        all(tab$FDR >= 0 & tab$FDR <= 1),
        max(abs(
            tab$FDR - p.adjust(tab$PValue, "BH")
        )) < 1e-10
    )

    tab$feature_id <- rownames(tab)
    tab$significant <- tab$FDR < 0.05

    tab$direction <- ifelse(
        tab$logFC > 0, "higher_in_RA",
        ifelse(tab$logFC < 0, "lower_in_RA", "zero")
    )

    tab <- tab[, c(
        "feature_id",
        setdiff(names(tab), "feature_id")
    )]

    write_tsv(
        tab, paste0(name, "_results.tsv")
    )

    write_tsv(
        data.frame(
            sample = data$geo_accession,
            design, check.names = FALSE
        ),
        paste0(name, "_design.tsv")
    )

    write_tsv(
        data.frame(
            sample = data$geo_accession,
            library_size = y$samples$lib.size,
            standard_TMM = standard_factors,
            fitted_TMM = y$samples$norm.factors,
            effective_library_size =
                y$samples$lib.size *
                y$samples$norm.factors
        ),
        paste0(name, "_normalisation.tsv")
    )

    writeLines(
        omitted,
        file.path(
            out, paste0(name, "_omitted_zero_features.txt")
        )
    )

    sig <- tab$significant

    summary <- data.frame(
        model = name,
        samples = nrow(data),
        cases = sum(data$case == 1),
        controls = sum(data$case == 0),
        tested_features = nrow(tab),
        omitted_zero_features = length(omitted),
        design_rank = qr(design)$rank,
        design_columns = ncol(design),
        residual_df = nrow(design) - ncol(design),
        condition_number = kappa(design, exact = TRUE),
        FDR_significant = sum(sig),
        higher_in_RA = sum(sig & tab$logFC > 0),
        lower_in_RA = sum(sig & tab$logFC < 0),
        FDR_significant_abs_logFC_ge_1 =
            sum(sig & abs(tab$logFC) >= 1),
        minimum_FDR = min(tab$FDR)
    )

    print(summary)

    if (name == "M01_primary") {

        saveRDS(
            list(
                dge = y,
                metadata = data,
                design = design,
                age_center = age_center,
                feature_universe = universe
            ),
            file.path(out, "primary_model_inputs.rds")
        )

        saveRDS(
            list(fit = fit, test = test),
            file.path(out, "primary_edger_fit.rds")
        )

        ranked <- tab[order(tab$FDR, tab$PValue), ]

        write_tsv(
            head(ranked, 50),
            "primary_top50_features.tsv"
        )

        colour <- ifelse(
            !sig, "#B8B8B8",
            ifelse(tab$logFC > 0, "#C44E52", "#427AA1")
        )

        png(
            file.path(fig, "01_primary_volcano.png"),
            width = 1600, height = 1300, res = 160
        )

        plot(
            tab$logFC,
            -log10(pmax(tab$FDR, 1e-300)),
            col = colour, pch = 16, cex = 0.6,
            xlab = "Adjusted log2 fold change",
            ylab = "-log10(BH FDR)",
            main = "GSE89408 | RA versus healthy"
        )

        abline(h = -log10(0.05), lty = 2)

        legend(
            "topright",
            legend = c("Higher in RA", "Lower in RA",
                       "FDR >= 0.05"),
            col = c("#C44E52", "#427AA1", "#B8B8B8"),
            pch = 16, bty = "n"
        )

        dev.off()

        png(
            file.path(fig, "02_primary_MD.png"),
            width = 1600, height = 1200, res = 160
        )

        plot(
            tab$logCPM, tab$logFC,
            col = colour, pch = 16, cex = 0.6,
            xlab = "Average log2 CPM",
            ylab = "Adjusted log2 fold change",
            main = "Primary differential expression"
        )

        abline(h = 0, lty = 2)

        dev.off()

        png(
            file.path(fig, "03_primary_QL_dispersion.png"),
            width = 1500, height = 1200, res = 150
        )

        plotQLDisp(fit)

        dev.off()
    }

    list(table = tab, summary = summary)
}

results <- list()

for (name in names(models)) {
    results[[name]] <- fit_model(name, models[[name]])
    invisible(gc())
}

model_summary <- do.call(
    rbind, lapply(results, function(x) x$summary)
)

write_tsv(model_summary, "model_summary.tsv")

cat("\n===== 6. CROSS-MODEL ROBUSTNESS =====\n")

primary <- results[["M01_primary"]]$table

comparisons <- list()

for (name in setdiff(names(results), "M01_primary")) {

    other <- results[[name]]$table

    joined <- merge(
        primary[, c("feature_id", "logFC", "FDR")],
        other[, c("feature_id", "logFC", "FDR")],
        by = "feature_id",
        suffixes = c("_primary", "_sensitivity")
    )

    a <- joined$FDR_primary < 0.05
    b <- joined$FDR_sensitivity < 0.05

    same <- sign(joined$logFC_primary) ==
        sign(joined$logFC_sensitivity)

    comparisons[[name]] <- data.frame(
        model = name,
        shared_tested_features = nrow(joined),
        logFC_pearson = cor(
            joined$logFC_primary,
            joined$logFC_sensitivity
        ),
        logFC_spearman = cor(
            joined$logFC_primary,
            joined$logFC_sensitivity,
            method = "spearman"
        ),
        primary_significant_in_shared_set = sum(a),
        sensitivity_significant_in_shared_set = sum(b),
        significant_in_both = sum(a & b),
        significant_in_both_same_direction = sum(a & b & same),
        primary_significant_same_direction = sum(a & same),
        median_absolute_logFC_change = median(abs(
            joined$logFC_primary -
            joined$logFC_sensitivity
        ))
    )

    write_tsv(
        joined,
        paste0(name, "_comparison.tsv")
    )

    png(
        file.path(fig, paste0(name, "_concordance.png")),
        width = 1400, height = 1200, res = 150
    )

    plot(
        joined$logFC_primary,
        joined$logFC_sensitivity,
        pch = 16, cex = 0.45,
        col = rgb(0.2, 0.4, 0.6, 0.3),
        xlab = "Primary adjusted log2 FC",
        ylab = "Sensitivity log2 FC",
        main = name
    )

    abline(0, 1, lty = 2)

    dev.off()
}

comparison_summary <- do.call(rbind, comparisons)

write_tsv(
    comparison_summary,
    "sensitivity_summary.tsv"
)

cat("\nFINAL MODEL SUMMARY:\n")
print(model_summary)

cat("\nFINAL SENSITIVITY SUMMARY:\n")
print(comparison_summary)

cat("\nPASS: Primary and sensitivity edgeR models.\n")
