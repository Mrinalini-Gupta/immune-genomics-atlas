#!/usr/bin/env Rscript

# ImmuneGenomics Atlas
# Controlled synthetic RNA-seq experiment.
# No real patient or clinical data are used.

suppressPackageStartupMessages({
    library(DESeq2)
    library(edgeR)
    library(limma)
    library(ggplot2)
})

output <- Sys.getenv("IGA_OUTPUT")

stopifnot(nzchar(output), dir.exists(output))

set.seed(20261201)

n_genes <- 2000L
n_samples <- 12L
alpha <- 0.05

genes <- sprintf("SIM_GENE_%04d", seq_len(n_genes))
samples <- sprintf("SIM_SAMPLE_%02d", seq_len(n_samples))

condition <- factor(
    rep(c("control", "disease"), each = 6),
    levels = c("control", "disease")
)

metadata <- data.frame(
    sample = samples,
    condition = condition,
    row.names = samples
)

write_tsv <- function(x, filename) {
    write.table(
        x,
        file.path(output, filename),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )
}

save_plot <- function(p, filename, width = 8, height = 6) {
    ggsave(
        filename = file.path(output, filename),
        plot = p,
        width = width,
        height = height,
        dpi = 180,
        bg = "white"
    )
}

cat("\n===== SIMULATE RNA-SEQ EXPRESSION =====\n")

# Known ground truth.
true_lfc <- c(
    rep(2, 100),
    rep(-2, 100),
    rep(0, 1800)
)

truth <- data.frame(
    gene = genes,
    true_log2FC = true_lfc,
    truth = ifelse(
        true_lfc > 0, "upregulated",
        ifelse(true_lfc < 0, "downregulated", "null")
    )
)

# Gene-specific baseline abundance.
baseline <- exp(
    runif(n_genes, log(50), log(1000))
)

# Gene-specific negative binomial dispersion.
dispersion <- runif(n_genes, 0.05, 0.15)

# Sample-specific sequencing depth.
depth <- runif(n_samples, 0.75, 1.25)
depth <- depth / exp(mean(log(depth)))

metadata$simulated_depth <- depth

# Expected counts:
# mu_ij = baseline_i * depth_j * 2^(beta_i * disease_j)

mu <- outer(baseline, depth) *
    2^outer(true_lfc, as.integer(condition == "disease"))

counts <- matrix(
    rnbinom(
        n_genes * n_samples,
        mu = as.vector(mu),
        size = rep(1 / dispersion, times = n_samples)
    ),
    nrow = n_genes,
    ncol = n_samples,
    dimnames = list(genes, samples)
)

storage.mode(counts) <- "integer"

stopifnot(
    identical(dim(counts), c(2000L, 12L)),
    all(counts >= 0),
    all(rowSums(counts) > 0),
    sum(true_lfc == 2) == 100,
    sum(true_lfc == -2) == 100,
    sum(true_lfc == 0) == 1800
)

truth$baseline_mean <- baseline
truth$dispersion <- dispersion

write_tsv(truth, "simulation_ground_truth.tsv")
write_tsv(metadata, "sample_metadata.tsv")

write_tsv(
    data.frame(gene = genes, counts),
    "synthetic_counts.tsv"
)

print(table(truth$truth))

cat("PASS: Synthetic count matrix generated.\n")

cat("\n===== DESEQ2 ANALYSIS =====\n")

dds <- DESeqDataSetFromMatrix(
    countData = counts,
    colData = metadata,
    design = ~ condition
)

dds <- DESeq(
    dds,
    parallel = FALSE,
    quiet = TRUE
)

dr <- as.data.frame(
    results(
        dds,
        contrast = c("condition", "disease", "control"),
        alpha = alpha,
        independentFiltering = FALSE,
        pAdjustMethod = "BH"
    )
)

cat("PASS: DESeq2 model fitted.\n")

cat("\n===== EDGER ANALYSIS =====\n")

design <- model.matrix(~ condition, data = metadata)

y <- DGEList(
    counts = counts,
    group = condition
)

y <- calcNormFactors(y, method = "TMM")

y <- estimateDisp(
    y,
    design,
    robust = TRUE
)

fit_edge <- glmQLFit(
    y,
    design,
    robust = TRUE
)

test_edge <- glmQLFTest(
    fit_edge,
    coef = 2
)

er <- topTags(
    test_edge,
    n = Inf,
    sort.by = "none"
)$table

cat("PASS: edgeR quasi-likelihood model fitted.\n")

cat("\n===== LIMMA-VOOM ANALYSIS =====\n")

v <- voom(
    y,
    design,
    plot = FALSE
)

fit_limma <- lmFit(v, design)
fit_limma <- eBayes(fit_limma)

lr <- topTable(
    fit_limma,
    coef = 2,
    number = Inf,
    sort.by = "none",
    adjust.method = "BH"
)

cat("PASS: limma-voom model fitted.\n")

cat("\n===== STANDARDISE RESULT TABLES =====\n")

standardise <- function(tab, method, fc, p, adj) {

    stopifnot(
        nrow(tab) == length(genes),
        setequal(rownames(tab), genes)
    )

    tab <- tab[genes, , drop = FALSE]

    ans <- data.frame(
        gene = genes,
        method = method,
        log2FC = tab[[fc]],
        p_value = tab[[p]],
        adjusted_p = tab[[adj]],
        true_log2FC = true_lfc,
        truth = truth$truth
    )

    ans$significant <- (
        !is.na(ans$adjusted_p) &
        ans$adjusted_p < alpha
    )

    ans
}

results_list <- list(
    DESeq2 = standardise(
        dr, "DESeq2",
        "log2FoldChange", "pvalue", "padj"
    ),
    edgeR = standardise(
        er, "edgeR",
        "logFC", "PValue", "FDR"
    ),
    limma_voom = standardise(
        lr, "limma_voom",
        "logFC", "P.Value", "adj.P.Val"
    )
)

for (method in names(results_list)) {
    write_tsv(
        results_list[[method]],
        paste0(method, "_results.tsv")
    )
}

combined <- do.call(rbind, results_list)

write_tsv(
    combined,
    "combined_differential_expression.tsv"
)

cat("\n===== EVALUATE AGAINST GROUND TRUTH =====\n")

safe_ratio <- function(a, b) {
    if (b == 0) NA_real_ else a / b
}

evaluate <- function(res) {

    actual <- res$true_log2FC != 0
    predicted <- res$significant

    TP <- sum(actual & predicted)
    FP <- sum(!actual & predicted)
    TN <- sum(!actual & !predicted)
    FN <- sum(actual & !predicted)

    directional_TP <- sum(
        actual & predicted &
        sign(res$log2FC) == sign(res$true_log2FC),
        na.rm = TRUE
    )

    data.frame(
        method = res$method[1],
        TP = TP,
        FP = FP,
        TN = TN,
        FN = FN,
        discoveries = TP + FP,
        sensitivity = safe_ratio(TP, TP + FN),
        specificity = safe_ratio(TN, TN + FP),
        precision = safe_ratio(TP, TP + FP),
        observed_FDP = FP / max(TP + FP, 1),
        directional_accuracy = safe_ratio(directional_TP, TP),
        log2FC_RMSE = sqrt(mean(
            (res$log2FC - res$true_log2FC)^2,
            na.rm = TRUE
        )),
        missing_adjusted_p = sum(is.na(res$adjusted_p))
    )
}

metrics <- do.call(
    rbind,
    lapply(results_list, evaluate)
)

rownames(metrics) <- NULL

print(metrics)

write_tsv(metrics, "method_performance.tsv")

cat("\n===== VALIDATE SCIENTIFIC SIGNAL RECOVERY =====\n")

for (method in names(results_list)) {

    res <- results_list[[method]]

    up <- median(
        res$log2FC[res$truth == "upregulated"],
        na.rm = TRUE
    )

    down <- median(
        res$log2FC[res$truth == "downregulated"],
        na.rm = TRUE
    )

    null <- median(
        res$log2FC[res$truth == "null"],
        na.rm = TRUE
    )

    cat(
        method,
        "| Up:", round(up, 3),
        "| Down:", round(down, 3),
        "| Null:", round(null, 3),
        "\n"
    )

    # Smoke-test criteria for this strong-effect simulation.
    stopifnot(
        up > 1,
        down < -1,
        abs(null) < 0.5
    )
}

stopifnot(
    all(metrics$TP + metrics$FN == 200),
    all(metrics$TN + metrics$FP == 1800),
    all(metrics$TP >= 100)
)

cat("PASS: Expected differential expression signals recovered.\n")

cat("\n===== PRINCIPAL COMPONENT ANALYSIS =====\n")

transformed <- varianceStabilizingTransformation(
    dds,
    blind = TRUE
)

expression <- assay(transformed)

pca <- prcomp(
    t(expression),
    center = TRUE,
    scale. = FALSE
)

variance <- 100 * pca$sdev^2 / sum(pca$sdev^2)

pca_data <- data.frame(
    sample = samples,
    condition = condition,
    PC1 = pca$x[, 1],
    PC2 = pca$x[, 2]
)

write_tsv(pca_data, "pca_coordinates.tsv")

p <- ggplot(
    pca_data,
    aes(PC1, PC2, colour = condition)
) +
    geom_point(size = 4) +
    geom_text(
        aes(label = sub("SIM_SAMPLE_", "S", sample)),
        size = 3.2,
        vjust = -1,
        check_overlap = TRUE,
        show.legend = FALSE
    ) +
    scale_x_continuous(
        expand = expansion(mult = 0.15)
    ) +
    scale_y_continuous(
        expand = expansion(mult = c(0.08, 0.12))
    ) +
    labs(
        title = "Synthetic RNA-seq: PCA",
        x = sprintf("PC1 (%.1f%%)", variance[1]),
        y = sprintf("PC2 (%.1f%%)", variance[2])
    ) +
    theme_bw()

save_plot(p, "pca.png")

cat("PASS: PCA generated.\n")

cat("\n===== VOLCANO PLOTS =====\n")

combined$classification <- ifelse(
    combined$significant,
    ifelse(combined$log2FC > 0, "Up", "Down"),
    "Not significant"
)

combined$minus_log10_FDR <- -log10(
    pmax(combined$adjusted_p, 1e-300)
)

p <- ggplot(
    combined,
    aes(
        log2FC,
        minus_log10_FDR,
        colour = classification
    )
) +
    geom_point(alpha = 0.55, size = 0.8, na.rm = TRUE) +
    geom_hline(
        yintercept = -log10(alpha),
        linetype = "dashed"
    ) +
    facet_wrap(~ method, nrow = 1) +
    scale_colour_manual(
        values = c(
            "Up" = "#C0392B",
            "Down" = "#2471A3",
            "Not significant" = "grey70"
        )
    ) +
    labs(
        title = "Differential expression method comparison",
        x = "Estimated log2 fold change",
        y = "-log10 adjusted p-value",
        colour = NULL
    ) +
    theme_bw() +
    theme(legend.position = "bottom")

save_plot(p, "volcano_comparison.png", 12, 5)

cat("\n===== DESEQ2 MA PLOT =====\n")

ma <- data.frame(
    baseMean = dr$baseMean,
    log2FC = dr$log2FoldChange,
    significant = !is.na(dr$padj) & dr$padj < alpha
)

p <- ggplot(
    ma,
    aes(baseMean, log2FC, colour = significant)
) +
    geom_point(size = 1, alpha = 0.6, na.rm = TRUE) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    scale_x_log10() +
    labs(
        title = "DESeq2 MA plot",
        x = "Mean normalised expression",
        y = "Estimated log2 fold change"
    ) +
    theme_bw()

save_plot(p, "deseq2_ma.png")

cat("\n===== EXPRESSION HEATMAP =====\n")

ordered <- order(dr$padj, na.last = NA)

stopifnot(length(ordered) >= 40)

selected <- rownames(dr)[head(ordered, 40)]

z <- t(scale(t(expression[selected, , drop = FALSE])))

z <- z[apply(z, 1, function(x) all(is.finite(x))), , drop = FALSE]

cluster <- hclust(dist(z))

heatmap_data <- as.data.frame(
    as.table(z[cluster$order, , drop = FALSE])
)

names(heatmap_data) <- c("gene", "sample", "z_score")

p <- ggplot(
    heatmap_data,
    aes(sample, gene, fill = z_score)
) +
    geom_tile() +
    scale_fill_gradient2(
        low = "#2166AC",
        mid = "white",
        high = "#B2182B",
        midpoint = 0
    ) +
    labs(
        title = "Top 40 DESeq2-ranked genes",
        subtitle = "First six samples: control; last six: disease",
        x = NULL,
        y = NULL,
        fill = "Row z-score"
    ) +
    theme_minimal() +
    theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        axis.text.y = element_text(size = 6)
    )

save_plot(p, "expression_heatmap.png", 10, 9)

cat("\n===== METHOD PERFORMANCE VISUALISATION =====\n")

performance <- rbind(
    data.frame(
        method = metrics$method,
        metric = "Sensitivity",
        value = metrics$sensitivity
    ),
    data.frame(
        method = metrics$method,
        metric = "Precision",
        value = metrics$precision
    ),
    data.frame(
        method = metrics$method,
        metric = "Specificity",
        value = metrics$specificity
    ),
    data.frame(
        method = metrics$method,
        metric = "Observed FDP",
        value = metrics$observed_FDP
    )
)

p <- ggplot(
    performance,
    aes(method, value, fill = method)
) +
    geom_col(width = 0.65) +
    facet_wrap(~ metric, scales = "fixed") +
    coord_cartesian(ylim = c(0, 1)) +
    labs(
        title = "Performance against simulation ground truth",
        x = NULL,
        y = "Proportion"
    ) +
    theme_bw() +
    theme(
        legend.position = "none",
        axis.text.x = element_text(angle = 20, hjust = 1)
    )

save_plot(p, "method_performance.png", 9, 7)

cat("\n===== METHOD AGREEMENT =====\n")

agreement <- outer(
    names(results_list),
    names(results_list),
    Vectorize(function(a, b) {

        A <- results_list[[a]]$gene[
            results_list[[a]]$significant
        ]

        B <- results_list[[b]]$gene[
            results_list[[b]]$significant
        ]

        safe_ratio(
            length(intersect(A, B)),
            length(union(A, B))
        )
    })
)

dimnames(agreement) <- list(
    names(results_list),
    names(results_list)
)

print(agreement)

write_tsv(
    data.frame(method = rownames(agreement), agreement),
    "jaccard_agreement.tsv"
)

cat("\n===== RECORD COMPUTATIONAL PROVENANCE =====\n")

writeLines(
    capture.output(sessionInfo()),
    file.path(output, "session_info.txt")
)

writeLines(
    c(
        "Experiment: synthetic RNA-seq pilot",
        "Seed: 20261201",
        "Genes: 2000",
        "Samples: 12",
        "Controls: 6",
        "Disease: 6",
        "Upregulated: 100",
        "Downregulated: 100",
        "Null: 1800",
        "Adjusted p-value threshold: 0.05",
        "Data: entirely synthetic",
        "Interpretation: single simulation, not formal benchmarking"
    ),
    file.path(output, "experiment_parameters.txt")
)

cat("\n===== FINAL PERFORMANCE SUMMARY =====\n")
print(metrics)

cat("\n===== SYNTHETIC RNA-SEQ EXPERIMENT PASSED =====\n")
