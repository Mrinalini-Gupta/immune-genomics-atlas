options(stringsAsFactors = FALSE, digits = 16)

root <- Sys.getenv("IGA_ROOT")
eda <- Sys.getenv("IGA_EDA")
primary_dir <- Sys.getenv("IGA_PRIMARY")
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

rm(obj)

stopifnot(
    identical(dim(counts), c(25049L, 218L)),
    identical(colnames(counts), metadata$geo_accession),
    all(is.finite(counts)),
    all(counts >= 0),
    sum(counts != floor(counts)) == 614697
)

specs <- list(
    C01_early_RA_vs_healthy = list(
        case = "early_RA",
        control = "healthy",
        expected = c(57L, 25L)
    ),
    C02_established_RA_vs_healthy = list(
        case = "established_RA",
        control = "healthy",
        expected = c(83L, 25L)
    ),
    C03_established_vs_early_RA = list(
        case = "established_RA",
        control = "early_RA",
        expected = c(83L, 57L)
    ),
    C04_all_RA_vs_OA = list(
        case = c("early_RA", "established_RA"),
        control = "osteoarthritis",
        expected = c(140L, 14L)
    )
)

writeLines(
    c(
        "Secondary exploratory contrasts",
        "Complete-case adults with available age and sex",
        "Separate pairwise models",
        "Age centred within contrast, in decades",
        "Sex reference: female",
        "Positive logFC indicates higher expression in case group",
        "Contrast-specific filterByExpr",
        "TMM after expression filtering",
        "Robust modern edgeR quasi-likelihood inference",
        "BH correction within contrast and across all secondary tests",
        "Original fractional counts retained",
        "No automatic composition-based sample exclusion"
    ),
    file.path(run, "analysis_specification.txt")
)

fit_one <- function(name, spec) {

    cat("\nCONTRAST:", name, "\n")

    eligible <- metadata$adjusted_eligible &
        metadata$group %in% c(spec$case, spec$control)

    d <- metadata[eligible, , drop = FALSE]

    d$case <- as.integer(d$group %in% spec$case)
    d$sex <- factor(d$sex, levels = c("F", "M"))
    d$age10 <- (d$age - mean(d$age)) / 10

    stopifnot(
        sum(d$case == 1) == spec$expected[1],
        sum(d$case == 0) == spec$expected[2],
        all(d$age >= 18),
        !anyNA(d$age10),
        !anyNA(d$sex)
    )

    design <- model.matrix(
        ~ age10 + sex + case, data = d
    )

    rownames(design) <- d$geo_accession

    stopifnot(
        qr(design)$rank == 4,
        nrow(design) == nrow(d)
    )

    y <- DGEList(
        counts = counts[, d$geo_accession, drop = FALSE]
    )

    stopifnot(
        identical(colnames(y), rownames(design))
    )

    keep <- filterByExpr(y, design = design)

    stopifnot(sum(keep) >= 500)

    y <- y[keep, , keep.lib.sizes = FALSE]

    y <- calcNormFactors(y, method = "TMM")

    stopifnot(
        all(is.finite(y$samples$norm.factors)),
        all(y$samples$norm.factors > 0)
    )

    fit <- glmQLFit(
        y,
        design = design,
        robust = TRUE,
        legacy = FALSE
    )

    test <- glmQLFTest(
        fit,
        coef = which(colnames(design) == "case")
    )

    tab <- topTags(
        test,
        n = Inf,
        sort.by = "none",
        adjust.method = "BH"
    )$table

    stopifnot(
        identical(rownames(tab), rownames(y)),
        all(is.finite(tab$logFC)),
        all(is.finite(tab$PValue)),
        all(tab$PValue >= 0 & tab$PValue <= 1),
        all(is.finite(tab$FDR)),
        max(abs(
            tab$FDR - p.adjust(tab$PValue, "BH")
        )) < 1e-10
    )

    tab$feature_id <- rownames(tab)

    tab <- tab[, c(
        "feature_id", setdiff(names(tab), "feature_id")
    )]

    write_tsv(
        data.frame(
            sample = d$geo_accession,
            group = d$group,
            age = d$age,
            sex = d$sex,
            design,
            check.names = FALSE
        ),
        paste0(name, "_design.tsv")
    )

    write_tsv(
        data.frame(
            sample = d$geo_accession,
            library_size = y$samples$lib.size,
            TMM_factor = y$samples$norm.factors,
            effective_library_size =
                y$samples$lib.size *
                y$samples$norm.factors
        ),
        paste0(name, "_normalisation.tsv")
    )

    write_tsv(
        data.frame(
            feature_id = rownames(counts),
            tested = keep
        ),
        paste0(name, "_feature_universe.tsv")
    )

    significant <- tab$FDR < 0.05

    colour <- ifelse(
        !significant, "#B8B8B8",
        ifelse(tab$logFC > 0, "#C44E52", "#427AA1")
    )

    title <- gsub("_", " ", sub("^C[0-9]+_", "", name))

    draw_volcano <- function() {

        plot(
            tab$logFC,
            -log10(pmax(tab$FDR, 1e-300)),
            pch = 16, cex = 0.55, col = colour,
            xlab = "Adjusted log2 fold change",
            ylab = "-log10(BH FDR)",
            main = title
        )

        abline(h = -log10(0.05), lty = 2)

        legend(
            "topright",
            legend = c(
                "Higher in case group",
                "Lower in case group",
                "FDR >= 0.05"
            ),
            col = c("#C44E52", "#427AA1", "#B8B8B8"),
            pch = 16, bty = "n"
        )
    }

    png(
        file.path(fig, paste0(name, "_volcano.png")),
        width = 1600, height = 1300, res = 160
    )

    draw_volcano()
    dev.off()

    pdf(
        file.path(fig, paste0(name, "_volcano.pdf")),
        width = 10, height = 8
    )

    draw_volcano()
    dev.off()

    summary <- data.frame(
        contrast = name,
        samples = nrow(d),
        cases = sum(d$case == 1),
        controls = sum(d$case == 0),
        tested_features = nrow(tab),
        design_rank = qr(design)$rank,
        residual_df = nrow(design) - ncol(design),
        condition_number = kappa(design, exact = TRUE),
        significant = sum(significant),
        higher_in_case = sum(
            significant & tab$logFC > 0
        ),
        lower_in_case = sum(
            significant & tab$logFC < 0
        ),
        significant_abs_logFC_ge_1 = sum(
            significant & abs(tab$logFC) >= 1
        ),
        minimum_FDR = min(tab$FDR)
    )

    print(summary)

    list(table = tab, summary = summary)
}

cat("\n===== 3. FIT FOUR SECONDARY CONTRASTS =====\n")

results <- list()

for (name in names(specs)) {
    results[[name]] <- fit_one(name, specs[[name]])
    invisible(gc())
}

cat("\n===== 4. SECONDARY FAMILY MULTIPLE TESTING =====\n")

pooled_p <- unlist(
    lapply(results, function(x) x$table$PValue),
    use.names = FALSE
)

pooled_fdr <- p.adjust(pooled_p, method = "BH")

offset <- 0L

for (name in names(results)) {

    n <- nrow(results[[name]]$table)
    positions <- offset + seq_len(n)

    tab <- results[[name]]$table

    tab$FDR_secondary_family <- pooled_fdr[positions]

    tab$significant_within_contrast <- tab$FDR < 0.05

    tab$significant_secondary_family <-
        tab$FDR_secondary_family < 0.05

    results[[name]]$table <- tab

    results[[name]]$summary$secondary_family_significant <-
        sum(tab$significant_secondary_family)

    write_tsv(
        tab, paste0(name, "_results.tsv")
    )

    write_tsv(
        head(tab[order(tab$FDR, tab$PValue), ], 30),
        paste0(name, "_top30.tsv")
    )

    offset <- offset + n
}

stopifnot(offset == length(pooled_p))

summary <- do.call(
    rbind, lapply(results, function(x) x$summary)
)

write_tsv(summary, "secondary_model_summary.tsv")

cat("\n===== 5. INTEGRATE DISEASE-STAGE RESULTS =====\n")

combined <- data.frame(
    feature_id = rownames(counts)
)

for (name in names(results)) {

    tab <- results[[name]]$table

    i <- match(combined$feature_id, tab$feature_id)

    prefix <- substr(name, 1, 3)

    combined[[paste0(prefix, "_tested")]] <- !is.na(i)
    combined[[paste0(prefix, "_logFC")]] <- tab$logFC[i]
    combined[[paste0(prefix, "_FDR")]] <- tab$FDR[i]
}

# Independently recover the primary robustness selection.
read_primary <- function(name) {
    read.delim(
        file.path(primary_dir, "results",
                  paste0(name, "_results.tsv")),
        check.names = FALSE
    )
}

p <- read_primary("M01_primary")

stable <- p$FDR < 0.05

for (name in c(
    "M03_no_extreme_composition",
    "M04_common_age_range",
    "M05_alternative_TMM"
)) {

    tab <- read_primary(name)
    i <- match(p$feature_id, tab$feature_id)

    stable <- stable & !is.na(i) &
        tab$FDR[i] < 0.05 &
        sign(tab$logFC[i]) == sign(p$logFC)

    stable[is.na(stable)] <- FALSE
}

stopifnot(sum(stable) == 13572)

combined$primary_robust <-
    combined$feature_id %in% p$feature_id[stable]

is_sig <- function(fdr) {
    !is.na(fdr) & fdr < 0.05
}

early <- is_sig(combined$C01_FDR)
established <- is_sig(combined$C02_FDR)
stage <- is_sig(combined$C03_FDR)
oa <- is_sig(combined$C04_FDR)

same_direction <- !is.na(combined$C01_logFC) &
    !is.na(combined$C02_logFC) &
    sign(combined$C01_logFC) ==
    sign(combined$C02_logFC)

combined$shared_RA_association <-
    early & established & same_direction

combined$early_detected_only <-
    early & combined$C02_tested & !established

combined$established_detected_only <-
    established & combined$C01_tested & !early

combined$direct_stage_difference <- stage

combined$RA_vs_OA_association <- oa

combined$shared_and_primary_robust <-
    combined$shared_RA_association &
    combined$primary_robust

primary_fc <- p$logFC[
    match(combined$feature_id, p$feature_id)
]

combined$shared_primary_robust_and_RA_vs_OA <-
    combined$shared_and_primary_robust &
    oa & !is.na(primary_fc) &
    sign(combined$C04_logFC) == sign(primary_fc) &
    sign(combined$C01_logFC) == sign(primary_fc)

stopifnot(
    !anyNA(combined$shared_RA_association),
    !anyNA(combined$shared_primary_robust_and_RA_vs_OA)
)

write_tsv(combined, "integrated_secondary_evidence.tsv")

write_tsv(
    combined[combined$shared_and_primary_robust, ],
    "shared_robust_RA_features.tsv"
)

write_tsv(
    combined[combined$direct_stage_difference, ],
    "direct_stage_difference_features.tsv"
)

write_tsv(
    combined[
        combined$shared_primary_robust_and_RA_vs_OA, ],
    "multi_contrast_candidate_features.tsv"
)

integration <- data.frame(
    metric = c(
        "tested_in_both_healthy_comparisons",
        "shared_RA_association",
        "shared_higher_in_RA",
        "shared_lower_in_RA",
        "early_detected_only",
        "established_detected_only",
        "direct_stage_difference",
        "RA_vs_OA_association",
        "shared_and_primary_robust",
        "shared_primary_robust_and_RA_vs_OA"
    ),
    value = c(
        sum(combined$C01_tested & combined$C02_tested),
        sum(combined$shared_RA_association),
        sum(combined$shared_RA_association &
            combined$C01_logFC > 0, na.rm = TRUE),
        sum(combined$shared_RA_association &
            combined$C01_logFC < 0, na.rm = TRUE),
        sum(combined$early_detected_only),
        sum(combined$established_detected_only),
        sum(stage),
        sum(oa),
        sum(combined$shared_and_primary_robust),
        sum(combined$shared_primary_robust_and_RA_vs_OA)
    )
)

write_tsv(integration, "integration_summary.tsv")

cat("\n===== 6. DISEASE-STAGE CONCORDANCE =====\n")

common <- combined$C01_tested & combined$C02_tested

x <- combined$C01_logFC[common]
y <- combined$C02_logFC[common]

cat("Shared tested features:", length(x), "\n")
cat("Pearson correlation:", cor(x, y), "\n")
cat("Spearman correlation:",
    cor(x, y, method = "spearman"), "\n")

write_tsv(
    data.frame(
        shared_features = length(x),
        Pearson = cor(x, y),
        Spearman = cor(x, y, method = "spearman")
    ),
    "stage_concordance.tsv"
)

draw_stage <- function() {

    plot(
        x, y, pch = 16, cex = 0.5,
        col = rgb(0.2, 0.4, 0.6, 0.3),
        xlab = "Early RA vs healthy: log2 FC",
        ylab = "Established RA vs healthy: log2 FC",
        main = "Disease-stage expression concordance"
    )

    abline(0, 1, lty = 2)
    abline(h = 0, v = 0, col = "grey70")
}

png(
    file.path(fig, "stage_concordance.png"),
    width = 1400, height = 1200, res = 150
)

draw_stage()
dev.off()

pdf(
    file.path(fig, "stage_concordance.pdf"),
    width = 9, height = 8
)

draw_stage()
dev.off()

print(summary)
print(integration)

cat("\nPASS: Four secondary clinical contrasts.\n")
cat("PASS: Pooled secondary BH correction.\n")
cat("PASS: Multi-contrast evidence integration.\n")
