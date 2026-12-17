options(stringsAsFactors = FALSE, digits = 16)

root <- Sys.getenv("IGA_ROOT")
primary <- Sys.getenv("IGA_PRIMARY")
run <- Sys.getenv("IGA_RUN")

out <- file.path(run, "results")
fig <- file.path(run, "figures")

setwd(file.path(root, "environments/r"))
source("renv/activate.R")

library(edgeR)
library(limma)

cat("limma:", as.character(packageVersion("limma")), "\n")
cat("edgeR:", as.character(packageVersion("edgeR")), "\n")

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

read_model <- function(name) {
    read.delim(
        file.path(primary, "results",
                  paste0(name, "_results.tsv")),
        check.names = FALSE
    )
}

cat("\n===== 3. REUSE EXACT PRIMARY INPUTS =====\n")

obj <- readRDS(
    file.path(primary, "results/primary_model_inputs.rds")
)

y <- obj$dge
design <- obj$design
metadata <- obj$metadata

edge <- read_model("M01_primary")

stopifnot(
    identical(dim(y$counts), c(20177L, 165L)),
    identical(colnames(y), rownames(design)),
    identical(colnames(y), metadata$geo_accession),
    identical(rownames(y), edge$feature_id),
    sum(metadata$case == 1) == 140,
    sum(metadata$case == 0) == 25,
    qr(design)$rank == 4,
    all(y$counts >= 0),
    all(is.finite(y$counts)),
    any(y$counts != floor(y$counts))
)

effective <- y$samples$lib.size *
    y$samples$norm.factors

stopifnot(all(is.finite(effective)), all(effective > 0))

cat("PASS: Identical samples, features and design.\n")
cat("PASS: Original TMM factors and fractional counts retained.\n")

cat("\n===== 4. ESTIMATE VOOM PRECISION WEIGHTS =====\n")

png(
    file.path(fig, "01_voom_mean_variance.png"),
    width = 1500, height = 1200, res = 150
)

v <- voom(
    y,
    design = design,
    normalize.method = "none",
    plot = TRUE,
    save.plot = TRUE
)

dev.off()

stopifnot(
    identical(dim(v$E), dim(y$counts)),
    identical(dim(v$weights), dim(y$counts)),
    all(is.finite(v$E)),
    all(is.finite(v$weights)),
    all(v$weights > 0),
    isTRUE(all.equal(
        as.numeric(v$targets$lib.size),
        as.numeric(effective)
    ))
)


# Independently verify the actual log-CPM transformation.
stopifnot(
    length(v$targets$lib.size) == ncol(y$counts),
    identical(colnames(v$E), colnames(y$counts)),
    identical(rownames(v$E), rownames(y$counts))
)

expected_logcpm <- log2(
    sweep(y$counts + 0.5, 2, effective + 1, "/") * 1e6
)

maximum_logcpm_error <- max(
    abs(v$E - expected_logcpm)
)

stopifnot(maximum_logcpm_error < 1e-8)

write_tsv(
    data.frame(
        sample = colnames(y$counts),
        expected_effective_library_size = effective,
        voom_effective_library_size = v$targets$lib.size
    ),
    "effective_library_verification.tsv"
)

writeLines(
    format(maximum_logcpm_error, scientific = TRUE),
    file.path(run, "logcpm_verification.txt")
)

cat("Maximum independent log-CPM difference:",
    maximum_logcpm_error, "\\n")

rm(expected_logcpm)

cat("PASS: Voom weights validated.\n")
print(summary(as.vector(v$weights)))

cat("\n===== 5. FIT MODERATED LINEAR MODEL =====\n")

fit <- lmFit(v, design)
fit <- eBayes(fit, robust = TRUE)

tab <- topTable(
    fit,
    coef = "case",
    number = Inf,
    sort.by = "none",
    adjust.method = "BH",
    confint = TRUE
)

stopifnot(
    identical(rownames(tab), edge$feature_id),
    all(is.finite(tab$logFC)),
    all(is.finite(tab$t)),
    all(is.finite(tab$P.Value)),
    all(tab$P.Value >= 0 & tab$P.Value <= 1),
    all(is.finite(tab$adj.P.Val)),
    max(abs(
        tab$adj.P.Val - p.adjust(tab$P.Value, "BH")
    )) < 1e-10
)

tab$feature_id <- rownames(tab)
tab <- tab[, c("feature_id",
               setdiff(names(tab), "feature_id"))]

write_tsv(tab, "limma_voom_results.tsv")

write_tsv(
    head(tab[order(tab$adj.P.Val, tab$P.Value), ], 50),
    "limma_voom_top50.tsv"
)

cat("\n===== 6. RECONSTRUCT PRIMARY ROBUSTNESS =====\n")

stable <- edge$FDR < 0.05

for (name in c(
    "M03_no_extreme_composition",
    "M04_common_age_range",
    "M05_alternative_TMM"
)) {
    other <- read_model(name)
    i <- match(edge$feature_id, other$feature_id)

    stable <- stable & !is.na(i) &
        other$FDR[i] < 0.05 &
        sign(other$logFC[i]) == sign(edge$logFC)

    stable[is.na(stable)] <- FALSE
}

stopifnot(sum(stable) == 13572)

cat("\n===== 7. CROSS-METHOD COMPARISON =====\n")

a <- edge$FDR < 0.05
b <- tab$adj.P.Val < 0.05

same <- sign(edge$logFC) == sign(tab$logFC)

both <- a & b & same
consensus <- stable & b & same

comparison <- data.frame(
    feature_id = edge$feature_id,
    edgeR_logFC = edge$logFC,
    edgeR_FDR = edge$FDR,
    voom_logFC = tab$logFC,
    voom_FDR = tab$adj.P.Val,
    voom_CI_lower = tab$CI.L,
    voom_CI_upper = tab$CI.R,
    same_direction = same,
    edgeR_significant = a,
    voom_significant = b,
    significant_both_same_direction = both,
    stable_adjusted_edgeR = stable,
    cross_method_consensus = consensus,
    absolute_logFC_difference =
        abs(edge$logFC - tab$logFC)
)

write_tsv(
    comparison,
    "cross_method_comparison.tsv"
)

write_tsv(
    comparison[consensus, ],
    "cross_method_consensus.tsv"
)

write_tsv(
    comparison[
        consensus & abs(edge$logFC) >= 1 &
        abs(tab$logFC) >= 1, ],
    "cross_method_large_effect.tsv"
)

summary <- data.frame(
    tested_features = nrow(tab),
    edgeR_significant = sum(a),
    voom_significant = sum(b),
    voom_higher_in_RA = sum(b & tab$logFC > 0),
    voom_lower_in_RA = sum(b & tab$logFC < 0),
    significant_both = sum(a & b),
    significant_both_same_direction = sum(both),
    significant_both_opposite_direction = sum(a & b & !same),
    edgeR_only = sum(a & !b),
    voom_only = sum(b & !a),
    neither_significant = sum(!a & !b),
    stable_edgeR_features = sum(stable),
    cross_method_consensus = sum(consensus),
    cross_method_large_effect = sum(
        consensus & abs(edge$logFC) >= 1 &
        abs(tab$logFC) >= 1
    ),
    consensus_retained_percent =
        100 * sum(consensus) / sum(stable),
    Pearson = cor(edge$logFC, tab$logFC),
    Spearman = cor(
        edge$logFC, tab$logFC, method = "spearman"
    ),
    median_absolute_logFC_difference = median(
        comparison$absolute_logFC_difference
    ),
    maximum_absolute_logFC_difference = max(
        comparison$absolute_logFC_difference
    )
)

write_tsv(summary, "cross_method_summary.tsv")

print(summary)

cat("\n===== 8. GENERATE COMPARISON FIGURES =====\n")

colour <- ifelse(
    !b, "#B8B8B8",
    ifelse(tab$logFC > 0, "#C44E52", "#427AA1")
)

png(
    file.path(fig, "02_voom_volcano.png"),
    width = 1600, height = 1300, res = 160
)

plot(
    tab$logFC,
    -log10(pmax(tab$adj.P.Val, 1e-300)),
    pch = 16, cex = 0.55, col = colour,
    xlab = "Adjusted log2 fold change",
    ylab = "-log10(BH FDR)",
    main = "GSE89408 | limma-voom"
)

abline(h = -log10(0.05), lty = 2)
dev.off()

draw_concordance <- function() {

    limits <- range(c(edge$logFC, tab$logFC))

    plot(
        edge$logFC, tab$logFC,
        xlim = limits, ylim = limits, asp = 1,
        pch = 16, cex = 0.5,
        col = ifelse(
            consensus,
            rgb(0.15, 0.45, 0.65, 0.45),
            rgb(0.6, 0.6, 0.6, 0.25)
        ),
        xlab = "edgeR adjusted log2 FC",
        ylab = "limma-voom adjusted log2 FC",
        main = sprintf(
            "Cross-method concordance | r = %.4f",
            summary$Pearson
        )
    )

    abline(0, 1, lty = 2)
}

png(
    file.path(fig, "03_cross_method_concordance.png"),
    width = 1400, height = 1400, res = 150
)

draw_concordance()
dev.off()

pdf(
    file.path(fig, "03_cross_method_concordance.pdf"),
    width = 8, height = 8
)

draw_concordance()
dev.off()

saveRDS(
    list(
        voom = v,
        fit = fit,
        design = design,
        metadata = metadata
    ),
    file.path(out, "limma_voom_fit.rds")
)

cat("\nPASS: Limma-voom analysis completed.\n")
cat("PASS: Cross-method consensus generated.\n")
