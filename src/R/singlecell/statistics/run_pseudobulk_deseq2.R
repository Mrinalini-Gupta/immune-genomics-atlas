#!/usr/bin/env Rscript

# Donor-level DESeq2 sensitivity analysis.
# The simulation truth is not loaded by this program.

options(stringsAsFactors = FALSE, digits = 16)

args <- commandArgs(trailingOnly = TRUE)

stopifnot(length(args) == 5L)

pb <- normalizePath(args[1])
des <- normalizePath(args[2])
edger <- normalizePath(args[3])
out <- normalizePath(args[4])
rlib <- normalizePath(args[5])

.libPaths(c(rlib, .Library))

stopifnot(
    as.character(getRversion()) == "4.6.0",
    requireNamespace("DESeq2", quietly = TRUE),
    as.character(packageVersion("DESeq2")) == "1.54.0",
    identical(
        normalizePath(find.package("DESeq2")),
        normalizePath(file.path(rlib, "DESeq2"))
    )
)

suppressPackageStartupMessages(
    library(DESeq2)
)

cat("================================================\n")
cat("IMMUNE GENOMICS ATLAS\n")
cat("CODE 18D.8B\n")
cat("DESEQ2 SENSITIVITY ANALYSIS\n")
cat("================================================\n")

DATASETS <- c(
    "A1", "A2", "B1", "B2",
    "C1", "C2", "D1"
)

TYPES <- c(
    "Macrophage",
    "Monocyte",
    "T_cell",
    "B_cell",
    "Fibroblast",
    "Endothelial"
)

CONTRASTS <- list(
    RA_vs_HC = c("disease_group", "RA", "HC"),
    PsA_vs_HC = c("disease_group", "PsA", "HC"),
    RA_vs_PsA = c("disease_group", "RA", "PsA")
)

ALPHA <- 0.05

write_tsv <- function(x, name) {

    write.table(
        x,
        file = file.path(out, name),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE,
        na = "NA"
    )
}

read_tsv <- function(folder, name, ...) {

    read.delim(
        file.path(folder, name),
        check.names = FALSE,
        ...
    )
}

bh <- function(p) {

    # Retain the complete eligible family size,
    # including hypotheses with unavailable p-values.

    stopifnot(
        all(is.na(p) | (p >= 0 & p <= 1))
    )

    adjusted <- rep(NA_real_, length(p))

    valid <- is.finite(p)

    if (any(valid)) {

        adjusted[valid] <- p.adjust(
            p[valid],
            method = "BH",
            n = length(p)
        )
    }

    adjusted
}

significant <- function(q) {

    !is.na(q) & q <= ALPHA
}

configuration <- data.frame(
    parameter = c(
        "method",
        "version",
        "design",
        "test",
        "size_factor_type",
        "requested_dispersion_fit",
        "beta_prior",
        "independent_filtering",
        "automatic_count_replacement",
        "cooks_filtering",
        "fdr_missing_hypotheses_policy",
        "gene_filter",
        "fdr_threshold",
        "primary_fdr_scope"
    ),
    value = c(
        "DESeq2",
        "1.54.0",
        "~ technical_batch + disease_group",
        "Wald",
        "ratio",
        "parametric",
        "FALSE",
        "FALSE",
        "FALSE",
        "package_default",
        "retain_full_eligible_family_size",
        "frozen_edgeR_filterByExpr",
        "0.05",
        "dataset_wide"
    )
)

write_tsv(
    configuration,
    "deseq2_configuration.tsv"
)

genes <- read_tsv(
    pb, "gene_inventory.tsv"
)$gene_id

filters <- read_tsv(
    des, "gene_filter_inventory.tsv"
)

reference_design <- read_tsv(
    des, "donor_design_matrix.tsv"
)

stopifnot(
    length(genes) == 3000L,
    nrow(filters) == 126000L,
    nrow(reference_design) == 18L
)

all_results <- list()
all_diagnostics <- list()
all_size_factors <- list()

cat("\n===== 1. FIT ALL 42 DESEQ2 MODELS =====\n")

for (dataset in DATASETS) {

    cat("\nDATASET:", dataset, "\n")

    counts <- as.matrix(
        read_tsv(
            file.path(pb, dataset),
            "counts.tsv",
            row.names = 1
        )
    )

    metadata <- read_tsv(
        file.path(pb, dataset),
        "sample_metadata.tsv"
    )

    stopifnot(
        identical(dim(counts), c(3000L, 108L)),
        identical(rownames(counts), genes),
        identical(colnames(counts), metadata$sample_id),
        all(is.finite(counts)),
        all(counts >= 0),
        all(counts == floor(counts)),
        all(colSums(counts) == metadata$library_size)
    )

    for (population in TYPES) {

        key <- paste(
            dataset, population, sep = "__"
        )

        meta <- metadata[
            metadata$cell_type == population,
            ,
            drop = FALSE
        ]

        meta <- meta[
            order(meta$donor_id),
            ,
            drop = FALSE
        ]

        stopifnot(
            nrow(meta) == 18L,
            !anyDuplicated(meta$donor_id),
            identical(
                meta$donor_id,
                reference_design$donor_id
            )
        )

        meta$disease_group <- factor(
            meta$disease_group,
            levels = c("HC", "RA", "PsA")
        )

        meta$technical_batch <- factor(
            meta$technical_batch,
            levels = c("A", "B")
        )

        rownames(meta) <- meta$sample_id

        stopifnot(
            all(
                table(
                    meta$disease_group,
                    meta$technical_batch
                ) == 3
            )
        )

        X <- model.matrix(
            ~ technical_batch + disease_group,
            data = meta
        )

        stopifnot(
            qr(X)$rank == 4L,
            all(
                X == as.matrix(
                    reference_design[, -1]
                )
            )
        )

        frozen <- filters[
            filters$dataset == dataset
            & filters$cell_type == population,
            ,
            drop = FALSE
        ]

        stopifnot(
            nrow(frozen) == 3000L,
            identical(frozen$gene_id, genes),
            all(frozen$retained %in% c(0, 1))
        )

        keep <- frozen$retained == 1L

        y <- counts[
            keep,
            meta$sample_id,
            drop = FALSE
        ]

        stopifnot(
            nrow(y) == sum(keep),
            ncol(y) == 18L,
            all(colSums(y) > 0),
            all(rowSums(y) > 0),
            all(y <= .Machine$integer.max),
            identical(
                colnames(y),
                rownames(meta)
            )
        )

        # DESeq2 requires raw integer counts.

        storage.mode(y) <- "integer"

        all_positive_genes <- sum(
            rowSums(y > 0) == ncol(y)
        )

        stopifnot(all_positive_genes > 0L)

        dds <- DESeqDataSetFromMatrix(
            countData = y,
            colData = meta,
            design = ~ technical_batch + disease_group
        )

        dds <- DESeq(
            dds,
            test = "Wald",
            fitType = "parametric",
            sfType = "ratio",
            betaPrior = FALSE,
            minReplicatesForReplace = Inf,
            parallel = FALSE,
            quiet = TRUE
        )

        stopifnot(
            identical(counts(dds), y)
            || all(counts(dds) == y)
        )

        sf <- sizeFactors(dds)

        disp <- dispersions(dds)

        converged <- S4Vectors::mcols(dds)$betaConv

        stopifnot(
            length(sf) == 18L,
            all(is.finite(sf)),
            all(sf > 0),
            length(disp) == nrow(y),
            all(is.finite(disp)),
            all(disp > 0),
            length(converged) == nrow(y)
        )

        converged <- !is.na(converged) & converged

        actual_fit <- attr(
            dispersionFunction(dds),
            "fitType"
        )

        if (is.null(actual_fit)) {
            actual_fit <- "unreported"
        }

        cooks <- SummarizedExperiment::assays(
            dds
        )[["cooks"]]

        stopifnot(
            identical(dim(cooks), dim(y))
        )

        max_cooks <- apply(
            cooks,
            1,
            function(z) {

                z <- z[is.finite(z)]

                if (length(z) == 0L) {
                    return(NA_real_)
                }

                max(z)
            }
        )

        cooks_threshold <- qf(
            0.99,
            df1 = ncol(X),
            df2 = nrow(X) - ncol(X)
        )

        high_cooks <- (
            !is.na(max_cooks)
            & max_cooks > cooks_threshold
        )

        all_size_factors[[key]] <- data.frame(
            dataset = dataset,
            cell_type = population,
            sample_id = meta$sample_id,
            donor_id = meta$donor_id,
            disease_group = meta$disease_group,
            technical_batch = meta$technical_batch,
            n_cells = meta$n_cells,
            filtered_library_size = colSums(y),
            size_factor = as.numeric(sf),
            row.names = NULL
        )

        all_diagnostics[[key]] <- data.frame(
            dataset = dataset,
            cell_type = population,
            donors = nrow(meta),
            design_rank = qr(X)$rank,
            nominal_residual_df =
                nrow(X) - qr(X)$rank,
            eligible_genes = nrow(y),
            size_factor_reference_genes =
                all_positive_genes,
            actual_dispersion_fit =
                as.character(actual_fit),
            minimum_dispersion = min(disp),
            median_dispersion = median(disp),
            maximum_dispersion = max(disp),
            minimum_size_factor = min(sf),
            maximum_size_factor = max(sf),
            nonconverged_genes = sum(!converged),
            high_cooks_genes = sum(high_cooks),
            cooks_diagnostic_threshold =
                cooks_threshold
        )

        for (contrast in names(CONTRASTS)) {

            # Principal sensitivity result:
            # retain DESeq2's default Cook's filtering.

            guarded <- results(
                dds,
                contrast = CONTRASTS[[contrast]],
                alpha = ALPHA,
                independentFiltering = FALSE,
                pAdjustMethod = "BH"
            )

            # Diagnostic result without Cook's suppression.

            unfiltered <- results(
                dds,
                contrast = CONTRASTS[[contrast]],
                alpha = ALPHA,
                independentFiltering = FALSE,
                cooksCutoff = FALSE,
                pAdjustMethod = "BH"
            )

            guarded <- as.data.frame(guarded)

            unfiltered <- as.data.frame(unfiltered)

            stopifnot(
                identical(rownames(guarded), rownames(y)),
                identical(
                    rownames(unfiltered),
                    rownames(y)
                )
            )

            p <- guarded$pvalue

            cooks_suppressed <- (
                is.na(guarded$pvalue)
                & is.finite(unfiltered$pvalue)
            )

            # Preserve nonconverged rows, but do not
            # count them as valid discoveries.

            valid <- (
                converged
                & is.finite(p)
                & is.finite(guarded$log2FoldChange)
                & is.finite(guarded$lfcSE)
                & guarded$lfcSE > 0
            )

            p[!valid] <- NA_real_

            tab <- data.frame(
                dataset = dataset,
                cell_type = population,
                contrast = contrast,
                gene_id = rownames(y),
                baseMean = guarded$baseMean,
                logFC = guarded$log2FoldChange,
                lfcSE = guarded$lfcSE,
                WaldStatistic = guarded$stat,
                PValue = p,
                PValue_unfiltered = unfiltered$pvalue,
                FDR_family = bh(p),
                beta_converged = as.integer(converged),
                max_cooks_distance =
                    as.numeric(max_cooks),
                high_cooks_diagnostic =
                    as.integer(high_cooks),
                cooks_suppressed =
                    as.integer(cooks_suppressed),
                row.names = NULL
            )

            result_key <- paste(
                key, contrast, sep = "__"
            )

            all_results[[result_key]] <- tab
        }

        cat(
            "PASS:", population,
            "| donors:", ncol(y),
            "| genes:", nrow(y),
            "| dispersion fit:", actual_fit,
            "| nonconverged:", sum(!converged),
            "| high Cook's:", sum(high_cooks),
            "\n"
        )

        rm(dds, cooks, y)

        invisible(gc())
    }
}

cat("\n===== 2. MULTIPLE-TESTING CORRECTION =====\n")

z <- do.call(rbind, all_results)

diagnostics <- do.call(
    rbind, all_diagnostics
)

size_factors <- do.call(
    rbind, all_size_factors
)

rownames(z) <- NULL

rownames(diagnostics) <- NULL

rownames(size_factors) <- NULL

stopifnot(
    nrow(z) == 210993L,
    nrow(diagnostics) == 42L,
    nrow(size_factors) == 756L
)

KEYS <- c(
    "dataset",
    "cell_type",
    "contrast",
    "gene_id"
)

stopifnot(
    !anyDuplicated(z[KEYS])
)

z$FDR_dataset <- NA_real_

for (dataset in DATASETS) {

    selected <- z$dataset == dataset

    z$FDR_dataset[selected] <- bh(
        z$PValue[selected]
    )
}

z$significant_family <- as.integer(
    significant(z$FDR_family)
)

z$significant_dataset <- as.integer(
    significant(z$FDR_dataset)
)

z$significant_dataset_large_effect <-
    as.integer(
        significant(z$FDR_dataset)
        & is.finite(z$logFC)
        & abs(z$logFC) >= 1
    )

cat(
    "PASS:", nrow(z),
    "eligible gene-level records.\n"
)

cat(
    "Unavailable tests:",
    sum(is.na(z$PValue)), "\n"
)

cat("\n===== 3. VERIFY CLEAN-REFERENCE AND ORACLE =====\n")

remove_dataset <- function(x, dataset) {

    a <- x[
        x$dataset == dataset,
        setdiff(colnames(x), "dataset"),
        drop = FALSE
    ]

    rownames(a) <- NULL

    a
}

for (x in list(z, diagnostics, size_factors)) {

    stopifnot(
        identical(
            remove_dataset(x, "C1"),
            remove_dataset(x, "D1")
        )
    )
}

cat("PASS: Exact C1 and D1 numerical results.\n")

write_tsv(z, "deseq2_results.tsv")

write_tsv(
    diagnostics,
    "deseq2_fit_diagnostics.tsv"
)

write_tsv(
    size_factors,
    "deseq2_size_factors.tsv"
)

cat("\n===== 4. CONSTRUCT CONTRAST SUMMARIES =====\n")

summary_rows <- list()

for (dataset in DATASETS) {

    for (population in TYPES) {

        for (contrast in names(CONTRASTS)) {

            sub <- z[
                z$dataset == dataset
                & z$cell_type == population
                & z$contrast == contrast,
                ,
                drop = FALSE
            ]

            stopifnot(nrow(sub) > 0L)

            sig <- significant(sub$FDR_dataset)

            key <- paste(
                dataset, population, contrast,
                sep = "__"
            )

            summary_rows[[key]] <- data.frame(
                dataset = dataset,
                cell_type = population,
                contrast = contrast,
                eligible_genes = nrow(sub),
                valid_tests =
                    sum(is.finite(sub$PValue)),
                unavailable_tests =
                    sum(is.na(sub$PValue)),
                cooks_suppressed =
                    sum(sub$cooks_suppressed),
                family_fdr_significant =
                    sum(sub$significant_family),
                dataset_fdr_significant =
                    sum(sub$significant_dataset),
                dataset_fdr_upregulated =
                    sum(sig & sub$logFC > 0, na.rm = TRUE),
                dataset_fdr_downregulated =
                    sum(sig & sub$logFC < 0, na.rm = TRUE),
                dataset_fdr_and_large_effect =
                    sum(
                        sub$significant_dataset_large_effect
                    )
            )
        }
    }
}

contrast_summary <- do.call(
    rbind, summary_rows
)

write_tsv(
    contrast_summary,
    "deseq2_contrast_summary.tsv"
)

cat("\nPRIMARY A1 DESEQ2 RESULTS\n")

print(
    contrast_summary[
        contrast_summary$dataset == "A1",
        c(
            "cell_type",
            "contrast",
            "eligible_genes",
            "valid_tests",
            "family_fdr_significant",
            "dataset_fdr_significant"
        )
    ],
    row.names = FALSE
)

cat("\n===== 5. MATCH EDGER AND DESEQ2 RESULTS =====\n")

e <- read_tsv(
    edger, "edger_results.tsv"
)

stopifnot(
    nrow(e) == nrow(z),
    !anyDuplicated(e[KEYS])
)

e <- e[
    c(
        KEYS,
        "logFC",
        "PValue",
        "FDR_family",
        "FDR_dataset"
    )
]

names(e)[5:8] <- paste0(
    "edgeR_",
    names(e)[5:8]
)

d <- z[
    c(
        KEYS,
        "logFC",
        "lfcSE",
        "PValue",
        "FDR_family",
        "FDR_dataset",
        "cooks_suppressed",
        "beta_converged"
    )
]

names(d)[5:ncol(d)] <- paste0(
    "DESeq2_",
    names(d)[5:ncol(d)]
)

matched <- merge(
    e,
    d,
    by = KEYS,
    all = TRUE,
    sort = FALSE
)

stopifnot(
    nrow(matched) == 210993L,
    !anyDuplicated(matched[KEYS]),
    all(is.finite(matched$edgeR_PValue)),
    !anyNA(matched$DESeq2_beta_converged)
)

matched$DESeq2_test_available <- as.integer(
    is.finite(matched$DESeq2_PValue)
)

matched$logFC_difference <- (
    matched$DESeq2_logFC
    - matched$edgeR_logFC
)

matched$direction_agreement <- as.integer(
    sign(matched$DESeq2_logFC)
    == sign(matched$edgeR_logFC)
)

matched$edgeR_significant <- as.integer(
    significant(matched$edgeR_FDR_dataset)
)

matched$DESeq2_significant <- as.integer(
    significant(matched$DESeq2_FDR_dataset)
)

matched$consensus_significant <- as.integer(
    matched$edgeR_significant == 1L
    & matched$DESeq2_significant == 1L
)

matched$consensus_same_direction <- as.integer(
    matched$consensus_significant == 1L
    & !is.na(matched$direction_agreement)
    & matched$direction_agreement == 1L
)

write_tsv(
    matched,
    "edger_deseq2_matched_results.tsv"
)

cat("\n===== 6. QUANTIFY METHOD AGREEMENT =====\n")

agreement_rows <- list()

for (dataset in DATASETS) {

    for (population in TYPES) {

        for (contrast in names(CONTRASTS)) {

            sub <- matched[
                matched$dataset == dataset
                & matched$cell_type == population
                & matched$contrast == contrast,
                ,
                drop = FALSE
            ]

            valid <- (
                sub$DESeq2_test_available == 1L
                & is.finite(sub$DESeq2_logFC)
                & is.finite(sub$edgeR_logFC)
            )

            a <- sub[
                valid,
                ,
                drop = FALSE
            ]

            stopifnot(nrow(a) > 1L)

            es <- a$edgeR_significant == 1L
            ds <- a$DESeq2_significant == 1L

            intersection <- sum(es & ds)
            union <- sum(es | ds)

            key <- paste(
                dataset, population, contrast,
                sep = "__"
            )

            agreement_rows[[key]] <- data.frame(
                dataset = dataset,
                cell_type = population,
                contrast = contrast,
                matched_eligible_genes = nrow(sub),
                jointly_evaluable_genes = nrow(a),
                deseq2_unavailable =
                    sum(!valid),
                logFC_pearson = cor(
                    a$edgeR_logFC,
                    a$DESeq2_logFC,
                    method = "pearson"
                ),
                logFC_spearman = cor(
                    a$edgeR_logFC,
                    a$DESeq2_logFC,
                    method = "spearman"
                ),
                mean_absolute_logFC_difference =
                    mean(abs(a$logFC_difference)),
                rmse_logFC_difference =
                    sqrt(
                        mean(a$logFC_difference^2)
                    ),
                direction_agreement =
                    mean(a$direction_agreement),
                edger_significant_all =
                    sum(sub$edgeR_significant),
                deseq2_significant_all =
                    sum(sub$DESeq2_significant),
                both_significant = intersection,
                both_same_direction = sum(
                    a$consensus_same_direction
                ),
                edger_only = sum(es & !ds),
                deseq2_only = sum(!es & ds),
                neither_significant =
                    sum(!es & !ds),
                edger_significant_deseq2_unavailable =
                    sum(
                        sub$edgeR_significant == 1L
                        & !valid
                    ),
                fdr_decision_agreement =
                    mean(es == ds),
                significant_jaccard =
                    if (union > 0L) {
                        intersection / union
                    } else {
                        NA_real_
                    }
            )
        }
    }
}

agreement <- do.call(
    rbind, agreement_rows
)

stopifnot(nrow(agreement) == 126L)

write_tsv(
    agreement,
    "method_agreement_summary.tsv"
)

primary <- z[
    z$dataset == "A1",
    ,
    drop = FALSE
]

stopifnot(nrow(primary) == 31506L)

primary_significant <- primary[
    primary$significant_dataset == 1L,
    ,
    drop = FALSE
]

primary_significant <- primary_significant[
    order(
        primary_significant$FDR_dataset,
        primary_significant$PValue
    ),
    ,
    drop = FALSE
]

write_tsv(
    primary,
    "primary_deseq2_results.tsv"
)

write_tsv(
    primary_significant,
    "primary_deseq2_significant.tsv"
)

consensus <- matched[
    matched$dataset == "A1"
    & matched$consensus_same_direction == 1L,
    ,
    drop = FALSE
]

consensus <- consensus[
    order(consensus$edgeR_FDR_dataset),
    ,
    drop = FALSE
]

write_tsv(
    consensus,
    "primary_consensus_de_genes.tsv"
)

cat("\nPRIMARY A1 METHOD AGREEMENT\n")

print(
    agreement[
        agreement$dataset == "A1",
        c(
            "cell_type",
            "contrast",
            "logFC_pearson",
            "mean_absolute_logFC_difference",
            "both_significant",
            "edger_only",
            "deseq2_only"
        )
    ],
    row.names = FALSE
)

cat("\nDATASET-LEVEL DISCOVERY SUMMARY\n")

dataset_summary <- aggregate(
    cbind(
        eligible_genes,
        valid_tests,
        unavailable_tests,
        family_fdr_significant,
        dataset_fdr_significant
    ) ~ dataset,
    data = contrast_summary,
    FUN = sum
)

print(dataset_summary, row.names = FALSE)

write_tsv(
    dataset_summary,
    "deseq2_dataset_summary.tsv"
)

cat("\nTOP 20 PRIMARY CONSENSUS RESULTS\n")

print(
    head(consensus, 20L)[
        c(
            "cell_type",
            "contrast",
            "gene_id",
            "edgeR_logFC",
            "DESeq2_logFC",
            "edgeR_FDR_dataset",
            "DESeq2_FDR_dataset"
        )
    ],
    row.names = FALSE
)

capture.output(
    sessionInfo(),
    file = file.path(out, "r_session_info.txt")
)

cat("\nPASS: All 42 DESeq2 models.\n")
cat("PASS: Complete matched-method inventory.\n")
cat("PASS: Original eligibility preserved.\n")
cat("PASS: Cook's and convergence diagnostics retained.\n")
cat("PASS: No simulation truth used for inference.\n")

