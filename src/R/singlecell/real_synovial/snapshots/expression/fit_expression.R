args <- commandArgs(trailingOnly = TRUE)

stopifnot(length(args) == 5L)

counts_file <- args[1]
metadata_file <- args[2]
out <- args[3]
selected_samples <- strsplit(args[4], ";", fixed = TRUE)[[1]]
primary_fit <- identical(args[5], "primary")

.libPaths(c(Sys.getenv("IGA_R_LIB"), .libPaths()))

suppressPackageStartupMessages({
    library(edgeR)
    library(DESeq2)
    library(limma)
})

options(stringsAsFactors = FALSE, digits = 16)

set.seed(187001)

check <- function(condition, message) {
    if (!isTRUE(condition)) stop(message, call. = FALSE)
}

write_tsv <- function(x, name) {
    path <- file.path(out, name)
    if (endsWith(name, ".gz")) {
        con <- gzfile(path, open = "wt", compression = 4)
        on.exit(close(con))
    } else {
        con <- path
    }

    write.table(
        x, con, sep = "\t",
        row.names = FALSE,
        col.names = TRUE,
        quote = FALSE,
        na = "NA"
    )
}

adjust_bh <- function(p) {
    check(
        all(is.na(p) | (is.finite(p) & p >= 0 & p <= 1)),
        "Invalid probability values"
    )
    p.adjust(p, method = "BH", n = length(p))
}

cat("\n===== LOAD INTEGER EXPRESSION COUNTS =====\n")

input <- read.delim(
    counts_file,
    check.names = FALSE,
    stringsAsFactors = FALSE
)

meta <- read.delim(
    metadata_file,
    check.names = FALSE,
    stringsAsFactors = FALSE
)

check(
    nrow(input) == 33538L &&
    names(input)[1] == "gene_id" &&
    !anyDuplicated(input$gene_id) &&
    !anyDuplicated(meta$sample_accession),
    "Invalid original input inventory"
)

check(
    identical(names(input)[-1], meta$sample_accession),
    "Original count/metadata order differs"
)

check(
    all(selected_samples %in% meta$sample_accession) &&
    !anyDuplicated(selected_samples),
    "Invalid selected sample inventory"
)

meta <- meta[
    match(selected_samples, meta$sample_accession),
    ,
    drop = FALSE
]

raw <- as.matrix(
    input[, selected_samples, drop = FALSE]
)

rownames(raw) <- input$gene_id

check(
    is.numeric(raw) &&
    all(is.finite(raw)) &&
    all(raw >= 0) &&
    all(raw == floor(raw)) &&
    max(raw) <= .Machine$integer.max,
    "Invalid original raw integer counts"
)

storage.mode(raw) <- "integer"

check(
    identical(colnames(raw), meta$sample_accession) &&
    all(colSums(raw) == meta$library_size) &&
    all(colSums(raw) > 0) &&
    all(colSums(raw > 0) == meta$detected_genes),
    "Original library totals differ"
)

meta$disease_group <- factor(
    meta$disease_group,
    levels = c("PsA", "RA")
)

rownames(meta) <- meta$sample_accession

design <- model.matrix(~ disease_group, data = meta)

check(
    ncol(design) == 2L &&
    qr(design)$rank == 2L &&
    all(table(meta$disease_group) >= 3L) &&
    identical(colnames(design), c("(Intercept)", "disease_groupRA")),
    "Invalid RA minus PsA design"
)

cat("Samples:", ncol(raw), "\n")
print(table(meta$disease_group))

cat("\n===== COMMON GENE FILTER =====\n")

original_y <- DGEList(
    counts = raw,
    group = meta$disease_group
)

keep <- filterByExpr(original_y, design = design)

check(
    length(keep) == nrow(raw) &&
    sum(keep) >= 50L,
    "Insufficient expressed genes"
)

filtered <- raw[keep, , drop = FALSE]

gene_ids <- rownames(filtered)

cat("Retained genes:", sum(keep), "\n")
cat("Filtered genes:", sum(!keep), "\n")

cat("\n===== METHOD 1: edgeR ROBUST QUASI-LIKELIHOOD =====\n")

fit_edge <- function(counts, metadata) {

    x <- model.matrix(
        ~ disease_group,
        data = metadata
    )

    check(
        qr(x)$rank == 2L,
        "Rank-deficient edgeR design"
    )

    y <- DGEList(
        counts = counts,
        group = metadata$disease_group
    )

    y <- normLibSizes(y, method = "TMM")

    check(
        all(is.finite(y$samples$norm.factors)) &&
        all(y$samples$norm.factors > 0),
        "Invalid TMM normalisation"
    )

    fit <- glmQLFit(
        y,
        design = x,
        robust = TRUE,
        legacy = FALSE
    )

    test <- glmQLFTest(fit, coef = 2L)

    result <- test$table

    check(
        identical(rownames(result), rownames(counts)) &&
        all(is.finite(result$logFC)) &&
        all(is.finite(result$F)) &&
        all(result$F >= 0) &&
        all(is.finite(result$PValue)),
        "Invalid edgeR result inventory"
    )

    list(
        y = y,
        fit = fit,
        result = result
    )
}

edge <- fit_edge(filtered, meta)

e <- edge$result

edge_fdr <- adjust_bh(e$PValue)

cat("edgeR FDR < 0.05:", sum(edge_fdr < .05), "\n")

cat("\n===== METHOD 2: DESeq2 WALD =====\n")

dds <- DESeqDataSetFromMatrix(
    countData = filtered,
    colData = meta[, "disease_group", drop = FALSE],
    design = ~ disease_group
)

dds <- DESeq(
    dds,
    sfType = "poscounts",
    fitType = "parametric",
    minReplicatesForReplace = Inf,
    parallel = FALSE,
    quiet = TRUE
)

contrast <- c("disease_group", "RA", "PsA")

d <- results(
    dds,
    contrast = contrast,
    independentFiltering = FALSE,
    alpha = .05
)

# Diagnostic comparison only: identify p-values
# suppressed by the default Cook's-distance rule.
# These unfiltered p-values are not used for discoveries.

d_no_cooks <- results(
    dds,
    contrast = contrast,
    independentFiltering = FALSE,
    cooksCutoff = FALSE,
    alpha = .05
)

check(
    identical(rownames(d), gene_ids),
    "DESeq2 gene order differs"
)

convergence <- S4Vectors::mcols(dds)$betaConv

if (is.null(convergence)) {
    convergence <- rep(NA, length(gene_ids))
}

nonconverged <- !is.na(convergence) & !convergence

cooks_filtered <- (
    is.na(d$pvalue) &
    is.finite(d_no_cooks$pvalue)
)

d_p <- d$pvalue
d_p[nonconverged] <- NA_real_

d_fdr <- adjust_bh(d_p)

cat(
    "DESeq2 missing p-values:",
    sum(is.na(d_p)), "\n"
)

cat(
    "Cook's-filtered genes:",
    sum(cooks_filtered), "\n"
)

cat(
    "Nonconverged genes:",
    sum(nonconverged), "\n"
)

cat(
    "DESeq2 FDR < 0.05:",
    sum(d_fdr < .05, na.rm = TRUE), "\n"
)

cat("\n===== METHOD 3: LIMMA-VOOM =====\n")

v <- voom(
    edge$y,
    design = design,
    plot = FALSE,
    normalize.method = "none"
)

check(
    identical(rownames(v$E), gene_ids) &&
    identical(colnames(v$E), selected_samples) &&
    all(is.finite(v$weights)) &&
    all(v$weights > 0),
    "Invalid voom expression or precision weights"
)

lf <- lmFit(v, design)

lf <- eBayes(
    lf,
    robust = TRUE
)

limma_p <- lf$p.value[, 2]
limma_fdr <- adjust_bh(limma_p)

check(
    identical(rownames(lf$coefficients), gene_ids) &&
    all(is.finite(lf$coefficients[, 2])) &&
    all(is.finite(limma_p)),
    "Invalid limma result inventory"
)

cat(
    "limma-voom FDR < 0.05:",
    sum(limma_fdr < .05), "\n"
)

cat("\n===== RECONCILE ALL 33,538 ORIGINAL GENES =====\n")

result <- data.frame(
    gene_id = rownames(raw),
    retained_by_common_filter = keep,
    raw_total_counts = rowSums(raw),
    samples_with_positive_counts = rowSums(raw > 0)
)

put <- function(name, values) {
    check(
        length(values) == sum(keep),
        paste("Invalid result length:", name)
    )
    result[[name]] <<- rep(NA, nrow(result))
    result[[name]][keep] <<- values
}

put("edgeR_log2FC", e$logFC)
put("edgeR_logCPM", e$logCPM)
put("edgeR_F", e$F)
put("edgeR_pvalue", e$PValue)
put("edgeR_FDR", edge_fdr)

put(
    "edgeR_signed_rank_statistic",
    sign(e$logFC) * sqrt(e$F)
)

put("DESeq2_log2FC", d$log2FoldChange)
put("DESeq2_baseMean", d$baseMean)
put("DESeq2_lfcSE", d$lfcSE)
put("DESeq2_Wald_statistic", d$stat)
put("DESeq2_pvalue", d_p)
put("DESeq2_FDR", d_fdr)
put("DESeq2_cooks_filtered", cooks_filtered)
put("DESeq2_nonconverged", nonconverged)

put("limma_log2FC", lf$coefficients[, 2])
put("limma_t", lf$t[, 2])
put("limma_pvalue", limma_p)
put("limma_FDR", limma_fdr)

write_tsv(result, "all_gene_results.tsv.gz")

write_tsv(
    data.frame(
        sample_accession = selected_samples,
        intercept = design[, 1],
        RA_indicator = design[, 2]
    ),
    "fitted_design_matrix.tsv"
)

cat("\n===== SAMPLE-LEVEL NORMALISATION DIAGNOSTICS =====\n")

cooks <- SummarizedExperiment::assays(dds)[["cooks"]]

cook_limit <- qf(
    .99,
    ncol(design),
    nrow(design) - ncol(design)
)

cook_counts <- if (is.null(cooks)) {
    rep(NA_integer_, ncol(raw))
} else {
    colSums(cooks > cook_limit, na.rm = TRUE)
}

log_cpm <- cpm(
    edge$y,
    log = TRUE,
    prior.count = 2
)

variances <- apply(log_cpm, 1, var)

variable_genes <- order(
    variances,
    decreasing = TRUE
)[seq_len(min(500L, nrow(log_cpm)))]

pca <- prcomp(
    t(log_cpm[variable_genes, , drop = FALSE]),
    center = TRUE,
    scale. = FALSE
)

explained <- pca$sdev^2 / sum(pca$sdev^2)

qc <- data.frame(
    sample_accession = selected_samples,
    disease_group = as.character(meta$disease_group),
    profiles = meta$profiles,
    original_library_size = colSums(raw),
    filtered_library_size = colSums(filtered),
    library_fraction_after_filter =
        colSums(filtered) / colSums(raw),
    detected_genes = colSums(raw > 0),
    retained_detected_genes = colSums(filtered > 0),
    TMM_factor = edge$y$samples$norm.factors,
    TMM_effective_library_size =
        edge$y$samples$lib.size *
        edge$y$samples$norm.factors,
    DESeq2_size_factor = sizeFactors(dds),
    voom_mean_precision_weight = colMeans(v$weights),
    genes_with_large_cooks_distance = cook_counts,
    PC1 = pca$x[, 1],
    PC2 = pca$x[, 2],
    PC1_variance_fraction = explained[1],
    PC2_variance_fraction = explained[2]
)

write_tsv(qc, "library_normalisation_QC.tsv")

top <- order(
    e$PValue,
    -abs(e$logFC),
    gene_ids
)[seq_len(min(30L, nrow(filtered)))]

heat <- data.frame(
    gene_id = gene_ids[top],
    log_cpm[top, , drop = FALSE],
    check.names = FALSE
)

write_tsv(heat, "top30_logCPM.tsv")

fit_type <- attr(
    dispersionFunction(dds),
    "fitType"
)

if (is.null(fit_type)) fit_type <- "not_reported"

diagnostics <- data.frame(
    original_genes = nrow(raw),
    retained_genes = sum(keep),
    samples = ncol(raw),
    RA_samples = sum(meta$disease_group == "RA"),
    PsA_samples = sum(meta$disease_group == "PsA"),
    residual_df = nrow(design) - qr(design)$rank,
    edgeR_tested = sum(is.finite(e$PValue)),
    DESeq2_tested = sum(is.finite(d_p)),
    limma_tested = sum(is.finite(limma_p)),
    DESeq2_missing_pvalues = sum(is.na(d_p)),
    DESeq2_cooks_filtered_genes = sum(cooks_filtered),
    DESeq2_nonconverged_genes = sum(nonconverged),
    DESeq2_dispersion_fit_type = paste(fit_type, collapse = ";"),
    original_library_size_ratio =
        max(colSums(raw)) / min(colSums(raw)),
    TMM_effective_library_size_ratio =
        max(qc$TMM_effective_library_size) /
        min(qc$TMM_effective_library_size)
)

write_tsv(diagnostics, "fit_diagnostics.tsv")

cat("\n===== PRIMARY SAMPLE-INFLUENCE ANALYSIS =====\n")

if (primary_fit) {

    omission_results <- vector(
        "list", ncol(raw)
    )

    omission_inventory <- vector(
        "list", ncol(raw)
    )

    for (j in seq_len(ncol(raw))) {

        omitted <- colnames(raw)[j]

        cat("Omitting:", omitted, "\n")

        om <- meta[-j, , drop = FALSE]

        sub_raw <- raw[, -j, drop = FALSE]

        om_design <- model.matrix(
            ~ disease_group,
            data = om
        )

        check(
            qr(om_design)$rank == 2L &&
            all(table(om$disease_group) >= 2L),
            "Omission design is not estimable"
        )

        # Refilter after omission.
        # Compare effects only for genes retained
        # in both the full and omission analyses.

        om_y <- DGEList(
            counts = sub_raw,
            group = om$disease_group
        )

        om_keep <- filterByExpr(
            om_y,
            design = om_design
        )

        check(
            sum(om_keep) >= 50L,
            "Insufficient genes after sample omission"
        )

        om_fit <- fit_edge(
            sub_raw[om_keep, , drop = FALSE],
            om
        )

        overlap <- intersect(
            gene_ids,
            rownames(om_fit$result)
        )

        full_fc <- e[overlap, "logFC"]
        omitted_fc <- om_fit$result[overlap, "logFC"]

        omission_results[[j]] <- data.frame(
            gene_id = overlap,
            omitted_sample = omitted,
            full_log2FC = full_fc,
            omitted_log2FC = omitted_fc,
            absolute_log2FC_change =
                abs(omitted_fc - full_fc),
            direction_preserved =
                sign(full_fc) == sign(omitted_fc)
        )

        omission_inventory[[j]] <- data.frame(
            omitted_sample = omitted,
            RA_samples = sum(om$disease_group == "RA"),
            PsA_samples = sum(om$disease_group == "PsA"),
            retained_genes = sum(om_keep),
            overlapping_genes = length(overlap),
            residual_df =
                nrow(om_design) - qr(om_design)$rank,
            formal_discovery_analysis = FALSE
        )

        rm(om_fit, om_y, sub_raw)
        invisible(gc())
    }

    write_tsv(
        do.call(rbind, omission_results),
        "omission_effects.tsv.gz"
    )

    write_tsv(
        do.call(rbind, omission_inventory),
        "omission_inventory.tsv"
    )
}

capture.output(
    sessionInfo(),
    file = file.path(out, "R_sessionInfo.txt")
)

cat("\nPASS: Complete expression design fitted.\n")
