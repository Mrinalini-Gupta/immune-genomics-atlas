options(stringsAsFactors = FALSE, digits = 16)

root <- Sys.getenv("IGA_ROOT")
primary <- Sys.getenv("IGA_PRIMARY")
voom <- Sys.getenv("IGA_VOOM")
secondary <- Sys.getenv("IGA_SECONDARY")
run <- Sys.getenv("IGA_RUN")

out <- file.path(run, "results")
fig <- file.path(run, "figures")

setwd(file.path(root, "environments/r"))
source("renv/activate.R")

library(edgeR)
library(DESeq2)

cat("DESeq2 version:",
    as.character(packageVersion("DESeq2")), "\n")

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

cat("\n===== 3. REUSE IDENTICAL PRIMARY INPUTS =====\n")

obj <- readRDS(
    file.path(primary, "results/primary_model_inputs.rds")
)

y <- obj$dge
original <- y$counts
metadata <- obj$metadata

stopifnot(
    identical(dim(original), c(20177L, 165L)),
    identical(colnames(original), metadata$geo_accession),
    all(is.finite(original)),
    all(original >= 0)
)

d <- data.frame(
    age10 = (metadata$age - obj$age_center) / 10,
    sex = factor(metadata$sex, levels = c("F", "M")),
    condition = factor(
        ifelse(metadata$case == 1, "RA", "healthy"),
        levels = c("healthy", "RA")
    ),
    row.names = metadata$geo_accession
)

design <- model.matrix(
    ~ age10 + sex + condition, data = d
)

stopifnot(
    qr(design)$rank == 4,
    identical(dim(design), dim(obj$design)),
    identical(rownames(design), rownames(obj$design)),
    identical(
        colnames(design),
        c("(Intercept)", "age10", "sexM", "conditionRA")
    ),
    identical(
        colnames(obj$design),
        c("(Intercept)", "age10", "sexM", "case")
    ),
    all(is.finite(design)),
    all(is.finite(obj$design)),
    max(abs(
        as.numeric(design) -
        as.numeric(obj$design)
    )) < 1e-12,
    all(
        design[, "conditionRA"] ==
        metadata$case
    ),
    sum(d$condition == "RA") == 140,
    sum(d$condition == "healthy") == 25
)


design_difference <- max(abs(
    as.numeric(design) -
    as.numeric(obj$design)
))

cat("Maximum numerical design difference:",
    design_difference, "\\n")

write_tsv(
    data.frame(
        sample = rownames(design),
        design,
        check.names = FALSE
    ),
    "verified_design.tsv"
)

writeLines(
    format(design_difference, scientific = TRUE),
    file.path(run, "design_verification.txt")
)

cat("PASS: Identical analysis design.\n")

cat("\n===== 4. AUDIT COUNT ROUNDING =====\n")

rounded <- round(original)

stopifnot(
    max(rounded) <= .Machine$integer.max,
    max(abs(rounded - original)) <= 0.5
)

rounding_summary <- data.frame(
    measurements = length(original),
    fractional_measurements =
        sum(original != floor(original)),
    changed_by_rounding = sum(original != rounded),
    positive_values_rounded_to_zero =
        sum(original > 0 & rounded == 0),
    maximum_absolute_change =
        max(abs(original - rounded)),
    mean_absolute_change =
        mean(abs(original - rounded)),
    maximum_library_percent_change =
        max(abs(
            colSums(rounded) / colSums(original) - 1
        )) * 100,
    all_zero_features_after_rounding =
        sum(rowSums(rounded) == 0)
)

print(rounding_summary)

write_tsv(rounding_summary, "rounding_audit.tsv")

storage.mode(rounded) <- "integer"

stopifnot(
    all(rounded >= 0),
    identical(dimnames(rounded), dimnames(original))
)

cat("\n===== 5. CREATE DESEQ2 DATASET =====\n")

dds <- DESeqDataSetFromMatrix(
    countData = rounded,
    colData = d,
    design = ~ age10 + sex + condition
)

effective <- y$samples$lib.size *
    y$samples$norm.factors

sf <- effective / exp(mean(log(effective)))

stopifnot(
    all(is.finite(sf)),
    all(sf > 0)
)

sizeFactors(dds) <- sf

write_tsv(
    data.frame(
        sample = colnames(original),
        effective_TMM_library_size = effective,
        DESeq2_size_factor = sf,
        original_library_size = colSums(original),
        rounded_library_size = colSums(rounded)
    ),
    "normalisation_and_rounding.tsv"
)

cat("PASS: Original effective library ratios retained.\n")

cat("\n===== 6. FIT DESEQ2 WALD MODEL =====\n")

dds <- DESeq(
    dds,
    test = "Wald",
    fitType = "parametric",
    betaPrior = FALSE,
    minReplicatesForReplace = Inf,
    parallel = FALSE
)

stopifnot(isTRUE(all.equal(
    as.numeric(sizeFactors(dds)),
    as.numeric(sf)
)))

stopifnot(identical(
    DESeq2::counts(dds), rounded
))

print(resultsNames(dds))

res <- results(
    dds,
    contrast = c("condition", "RA", "healthy"),
    alpha = 0.05,
    independentFiltering = FALSE,
    cooksCutoff = TRUE
)

tab <- as.data.frame(res)

stopifnot(
    identical(rownames(tab), rownames(original)),
    nrow(tab) == 20177
)

# Conservative BH denominator: all primary features.
tab$FDR_full_universe <- p.adjust(
    tab$pvalue,
    method = "BH",
    n = nrow(tab)
)

tab$feature_id <- rownames(tab)

tab$all_zero_after_rounding <-
    rowSums(rounded) == 0

converged <- S4Vectors::mcols(dds)$betaConv

if (is.null(converged)) {
    converged <- rep(NA, nrow(tab))
}

tab$beta_converged <- converged

tab$test_available <-
    is.finite(tab$pvalue) &
    is.finite(tab$log2FoldChange) &
    !is.na(tab$FDR_full_universe)

# Explicitly exclude known non-converged estimates
# from the consensus selection.
tab$eligible_for_consensus <-
    tab$test_available &
    (is.na(converged) | converged)

tab <- tab[, c(
    "feature_id",
    setdiff(names(tab), "feature_id")
)]

write_tsv(tab, "deseq2_results.tsv")

write_tsv(
    head(tab[order(tab$FDR_full_universe), ], 50),
    "deseq2_top50.tsv"
)

cat("\n===== 7. INTEGRATE THREE METHODS =====\n")

cross <- read.delim(
    file.path(
        voom, "results/cross_method_comparison.tsv"
    ),
    check.names = FALSE
)

stopifnot(
    nrow(cross) == 20177,
    !anyDuplicated(cross$feature_id),
    sum(cross$stable_adjusted_edgeR) == 13572
)

i <- match(cross$feature_id, tab$feature_id)

stopifnot(!anyNA(i))

cross$DESeq2_logFC <- tab$log2FoldChange[i]
cross$DESeq2_FDR <- tab$FDR_full_universe[i]
cross$DESeq2_test_available <- tab$test_available[i]

cross$DESeq2_significant <-
    tab$eligible_for_consensus[i] &
    !is.na(cross$DESeq2_FDR) &
    cross$DESeq2_FDR < 0.05

cross$three_method_consensus <-
    cross$cross_method_consensus &
    cross$DESeq2_significant &
    !is.na(cross$DESeq2_logFC) &
    sign(cross$edgeR_logFC) ==
        sign(cross$DESeq2_logFC)

cross$three_method_large_effect <-
    cross$three_method_consensus &
    abs(cross$edgeR_logFC) >= 1 &
    abs(cross$voom_logFC) >= 1 &
    abs(cross$DESeq2_logFC) >= 1

stopifnot(
    !anyNA(cross$three_method_consensus),
    !anyNA(cross$three_method_large_effect)
)

clinical <- read.delim(
    file.path(
        secondary,
        "results/integrated_secondary_evidence.tsv"
    ),
    check.names = FALSE
)

j <- match(cross$feature_id, clinical$feature_id)

stopifnot(!anyNA(j))

cross$shared_RA_association <-
    clinical$shared_RA_association[j]

cross$direct_stage_difference <-
    clinical$direct_stage_difference[j]

cross$multi_contrast_evidence <-
    clinical$shared_primary_robust_and_RA_vs_OA[j]

cross$three_method_multi_contrast <-
    cross$three_method_consensus &
    cross$multi_contrast_evidence

cross$three_method_multi_contrast_large_effect <-
    cross$three_method_large_effect &
    cross$multi_contrast_evidence

write_tsv(
    cross, "three_method_comparison.tsv"
)

write_tsv(
    cross[cross$three_method_consensus, ],
    "three_method_consensus.tsv"
)

write_tsv(
    cross[cross$three_method_large_effect, ],
    "three_method_large_effect.tsv"
)

write_tsv(
    cross[cross$three_method_multi_contrast, ],
    "three_method_multi_contrast.tsv"
)

write_tsv(
    cross[
        cross$three_method_multi_contrast_large_effect, ],
    "three_method_multi_contrast_large_effect.tsv"
)

correlation <- cor(
    cross[, c(
        "edgeR_logFC",
        "voom_logFC",
        "DESeq2_logFC"
    )],
    use = "pairwise.complete.obs"
)

write_tsv(
    data.frame(method = rownames(correlation),
               correlation, check.names = FALSE),
    "method_correlation.tsv"
)

summary <- data.frame(
    tested_features = nrow(cross),
    edgeR_significant = sum(cross$edgeR_significant),
    voom_significant = sum(cross$voom_significant),
    DESeq2_significant = sum(cross$DESeq2_significant),
    DESeq2_unavailable = sum(
        !cross$DESeq2_test_available
    ),
    DESeq2_nonconverged = sum(
        converged == FALSE, na.rm = TRUE
    ),
    two_method_consensus = sum(
        cross$cross_method_consensus
    ),
    three_method_consensus = sum(
        cross$three_method_consensus
    ),
    three_method_higher_in_RA = sum(
        cross$three_method_consensus &
        cross$edgeR_logFC > 0
    ),
    three_method_lower_in_RA = sum(
        cross$three_method_consensus &
        cross$edgeR_logFC < 0
    ),
    three_method_large_effect = sum(
        cross$three_method_large_effect
    ),
    three_method_multi_contrast = sum(
        cross$three_method_multi_contrast
    ),
    three_method_multi_contrast_large_effect = sum(
        cross$three_method_multi_contrast_large_effect
    ),
    edgeR_DESeq2_Pearson = correlation[1, 3],
    voom_DESeq2_Pearson = correlation[2, 3]
)

print(summary)
print(correlation)

write_tsv(summary, "three_method_summary.tsv")

cat("\n===== 8. GENERATE STATISTICAL FIGURES =====\n")

png(
    file.path(fig, "01_DESeq2_dispersion.png"),
    width = 1500, height = 1200, res = 150
)

plotDispEsts(dds)
dev.off()

png(
    file.path(fig, "02_DESeq2_volcano.png"),
    width = 1500, height = 1200, res = 150
)

ok <- cross$DESeq2_test_available

colour <- ifelse(
    !cross$DESeq2_significant, "#B8B8B8",
    ifelse(cross$DESeq2_logFC > 0,
           "#C44E52", "#427AA1")
)

plot(
    cross$DESeq2_logFC[ok],
    -log10(pmax(cross$DESeq2_FDR[ok], 1e-300)),
    col = colour[ok],
    pch = 16, cex = 0.5,
    xlab = "Adjusted log2 fold change",
    ylab = "-log10(BH FDR)",
    main = "GSE89408 | DESeq2 sensitivity"
)

abline(h = -log10(0.05), lty = 2)
dev.off()

for (method in c("edgeR", "voom")) {

    x <- cross[[paste0(method, "_logFC")]]
    z <- cross$DESeq2_logFC

    keep <- is.finite(x) & is.finite(z)
    limits <- range(c(x[keep], z[keep]))

    png(
        file.path(
            fig, paste0(method, "_DESeq2_concordance.png")
        ),
        width = 1400, height = 1400, res = 150
    )

    plot(
        x[keep], z[keep],
        xlim = limits, ylim = limits, asp = 1,
        col = rgb(0.2, 0.4, 0.6, 0.3),
        pch = 16, cex = 0.5,
        xlab = paste(method, "log2 FC"),
        ylab = "DESeq2 log2 FC",
        main = sprintf(
            "%s vs DESeq2 | r = %.4f",
            method, cor(x[keep], z[keep])
        )
    )

    abline(0, 1, lty = 2)
    dev.off()
}

saveRDS(
    dds,
    file.path(out, "deseq2_fit.rds")
)

cat("\nPASS: DESeq2 sensitivity analysis.\n")
cat("PASS: Three-method evidence integration.\n")
