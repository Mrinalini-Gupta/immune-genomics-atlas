#!/usr/bin/env Rscript

# Modern edgeR quasi-likelihood inference.
# Synthetic donor-level pseudobulk benchmark.

options(
    stringsAsFactors = FALSE,
    digits = 16
)

args <- commandArgs(trailingOnly = TRUE)

stopifnot(length(args) == 4L)

pb <- normalizePath(args[1], mustWork = TRUE)
des <- normalizePath(args[2], mustWork = TRUE)
out <- normalizePath(args[3], mustWork = TRUE)
rlib <- normalizePath(args[4], mustWork = TRUE)

.libPaths(c(rlib, .Library))

stopifnot(
    as.character(getRversion()) == "4.6.0",
    requireNamespace("edgeR", quietly = TRUE),
    requireNamespace("limma", quietly = TRUE),
    as.character(packageVersion("edgeR")) == "5.0.0",
    as.character(packageVersion("limma")) == "4.0.0"
)

for (pkg in c("edgeR", "limma")) {

    stopifnot(
        identical(
            normalizePath(find.package(pkg)),
            normalizePath(file.path(rlib, pkg))
        )
    )
}

cat("================================================\n")
cat("IMMUNE GENOMICS ATLAS\n")
cat("CODE 18D.8A\n")
cat("EDGER QUASI-LIKELIHOOD INFERENCE\n")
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

ALPHA <- 0.05

LFC <- 1

write_tsv <- function(x, name) {

    write.table(
        x,
        file = file.path(out, name),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE,
        col.names = TRUE,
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

near <- function(x, y, tolerance = 1e-10) {

    isTRUE(
        all.equal(
            as.numeric(x),
            as.numeric(y),
            tolerance = tolerance,
            check.attributes = FALSE
        )
    )
}

configuration <- data.frame(
    parameter = c(
        "method",
        "edgeR_version",
        "legacy",
        "robust",
        "dispersion",
        "abundance_trend",
        "nthreads",
        "primary_dataset",
        "replication_unit",
        "normalisation",
        "primary_gene_filter",
        "primary_fdr_scope",
        "secondary_fdr_scope",
        "fdr_threshold",
        "large_effect_absolute_log2fc",
        "low_cell_sensitivity",
        "simulation_truth_used"
    ),
    value = c(
        "glmQLFit_glmQLFTest",
        "5.0.0",
        "FALSE",
        "TRUE",
        "internally_estimated",
        "TRUE",
        "1",
        "A1",
        "donor",
        "TMM",
        "frozen_filterByExpr",
        "dataset_wide",
        "population_contrast",
        "0.05",
        "1",
        "A1_Endothelial_minimum20",
        "FALSE"
    )
)

write_tsv(
    configuration,
    "edger_configuration.tsv"
)

genes <- read_tsv(
    pb, "gene_inventory.tsv"
)$gene_id

design_reference <- read_tsv(
    des, "donor_design_matrix.tsv"
)

contrast_table <- read_tsv(
    des, "contrast_matrix.tsv"
)

contrasts <- as.matrix(
    contrast_table[, -1, drop = FALSE]
)

rownames(contrasts) <- contrast_table$contrast

expected_contrasts <- rbind(
    RA_vs_HC = c(0, 0, 1, 0),
    PsA_vs_HC = c(0, 0, 0, 1),
    RA_vs_PsA = c(0, 0, 1, -1)
)

stopifnot(
    length(genes) == 3000L,
    !anyDuplicated(genes),
    identical(
        rownames(contrasts),
        rownames(expected_contrasts)
    ),
    all(contrasts == expected_contrasts)
)

filter_inventory <- read_tsv(
    des, "gene_filter_inventory.tsv"
)

norm_inventory <- read_tsv(
    des, "sample_normalisation.tsv"
)

design_summary <- read_tsv(
    des, "design_filtering_summary.tsv"
)

stopifnot(
    nrow(filter_inventory) == 126000L,
    nrow(norm_inventory) == 756L,
    nrow(design_summary) == 42L
)

make_design <- function(meta) {

    X <- cbind(
        Intercept = 1,
        batch_B = as.integer(
            meta$technical_batch == "B"
        ),
        disease_RA = as.integer(
            meta$disease_group == "RA"
        ),
        disease_PsA = as.integer(
            meta$disease_group == "PsA"
        )
    )

    rownames(X) <- meta$sample_id

    stopifnot(
        qr(X)$rank == 4L,
        identical(
            colnames(X),
            colnames(contrasts)
        )
    )

    X
}

prepare_dge <- function(y, X) {

    stopifnot(
        ncol(y) == nrow(X),
        identical(
            colnames(y),
            rownames(X)
        ),
        all(is.finite(y)),
        all(y >= 0),
        all(y == floor(y)),
        all(colSums(y) > 0)
    )

    dge <- edgeR::DGEList(counts = y)

    keep <- edgeR::filterByExpr(
        dge,
        design = X,
        min.count = 10,
        min.total.count = 15,
        large.n = 10,
        min.prop = 0.7
    )

    stopifnot(
        !anyNA(keep),
        sum(keep) > 0
    )

    dge <- dge[
        keep, ,
        keep.lib.sizes = FALSE
    ]

    dge <- edgeR::normLibSizes(
        dge,
        method = "TMM",
        logratioTrim = 0.3,
        sumTrim = 0.05,
        doWeighting = TRUE,
        Acutoff = -1e10
    )

    stopifnot(
        all(dge$samples$lib.size > 0),
        all(dge$samples$norm.factors > 0),
        abs(
            sum(log(dge$samples$norm.factors))
        ) < 1e-8
    )

    list(dge = dge, keep = keep)
}

fit_model <- function(dge, X) {

    fit <- edgeR::glmQLFit(
        dge,
        design = X,
        dispersion = NULL,
        abundance.trend = TRUE,
        robust = TRUE,
        legacy = FALSE,
        winsor.tail.p = c(0.05, 0.1),
        nthreads = 1
    )

    stopifnot(
        nrow(fit$coefficients) == nrow(dge),
        ncol(fit$coefficients) == 4L,
        all(is.finite(fit$coefficients)),
        length(fit$dispersion) > 0L,
        all(is.finite(fit$dispersion)),
        all(fit$dispersion >= 0),
        length(fit$s2.post) == nrow(dge),
        all(is.finite(fit$s2.post)),
        all(fit$s2.post >= 0)
    )

    fit
}

test_contrasts <- function(
    fit, dataset, population
) {

    results <- list()

    for (contrast in rownames(contrasts)) {

        test <- edgeR::glmQLFTest(
            fit,
            contrast = contrasts[contrast, ]
        )

        tab <- test$table

        required <- c(
            "logFC", "logCPM", "F", "PValue"
        )

        stopifnot(
            all(required %in% colnames(tab)),
            nrow(tab) == nrow(fit$coefficients),
            identical(
                rownames(tab),
                rownames(fit$coefficients)
            ),
            all(is.finite(
                as.matrix(tab[, required])
            )),
            all(tab$PValue >= 0),
            all(tab$PValue <= 1),
            all(tab$F >= 0)
        )

        results[[contrast]] <- data.frame(
            dataset = dataset,
            cell_type = population,
            contrast = contrast,
            gene_id = rownames(tab),
            logFC = tab$logFC,
            logCPM = tab$logCPM,
            F = tab$F,
            PValue = tab$PValue,
            FDR_family = p.adjust(
                tab$PValue,
                method = "BH"
            ),
            row.names = NULL
        )
    }

    do.call(rbind, results)
}

results <- list()
diagnostics <- list()

sensitivity_source <- NULL

cat("\n===== 1. FIT ALL 42 PRIMARY MODELS =====\n")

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
        identical(
            dim(counts), c(3000L, 108L)
        ),
        identical(rownames(counts), genes),
        identical(
            colnames(counts),
            metadata$sample_id
        ),
        all(
            colSums(counts)
            == metadata$library_size
        )
    )

    for (population in TYPES) {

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
                design_reference$donor_id
            ),
            all(
                table(
                    meta$disease_group,
                    meta$technical_batch
                ) == 3
            )
        )

        X <- make_design(meta)

        stopifnot(
            all(
                X == as.matrix(
                    design_reference[, -1]
                )
            )
        )

        y <- counts[
            ,
            meta$sample_id,
            drop = FALSE
        ]

        prepared <- prepare_dge(y, X)

        dge <- prepared$dge

        frozen_filter <- filter_inventory[
            filter_inventory$dataset == dataset
            & filter_inventory$cell_type == population,
            ,
            drop = FALSE
        ]

        stopifnot(
            nrow(frozen_filter) == 3000L,
            identical(
                frozen_filter$gene_id, genes
            ),
            all(
                as.integer(prepared$keep)
                == frozen_filter$retained
            )
        )

        frozen_norm <- norm_inventory[
            norm_inventory$dataset == dataset
            & norm_inventory$cell_type == population,
            ,
            drop = FALSE
        ]

        frozen_norm <- frozen_norm[
            match(
                meta$sample_id,
                frozen_norm$sample_id
            ),
            ,
            drop = FALSE
        ]

        stopifnot(
            identical(
                meta$sample_id,
                frozen_norm$sample_id
            ),
            all(
                dge$samples$lib.size
                == frozen_norm$filtered_library_size
            ),
            near(
                dge$samples$norm.factors,
                frozen_norm$tmm_factor
            ),
            near(
                dge$samples$lib.size
                * dge$samples$norm.factors,
                frozen_norm$effective_library_size
            ),
            near(
                log(
                    dge$samples$lib.size
                    * dge$samples$norm.factors
                ),
                frozen_norm$log_offset
            )
        )

        key <- paste(
            dataset, population, sep = "__"
        )

        fit <- fit_model(dge, X)

        tab <- test_contrasts(
            fit, dataset, population
        )

        stopifnot(
            nrow(tab) == 3L * nrow(dge)
        )

        results[[key]] <- tab

        diagnostics[[key]] <- data.frame(
            dataset = dataset,
            cell_type = population,
            donors = nrow(meta),
            design_rank = qr(X)$rank,
            nominal_residual_df =
                nrow(X) - qr(X)$rank,
            genes_tested = nrow(dge),
            minimum_nb_dispersion =
                min(fit$dispersion),
            median_nb_dispersion =
                median(fit$dispersion),
            maximum_nb_dispersion =
                max(fit$dispersion),
            minimum_ql_posterior =
                min(fit$s2.post),
            median_ql_posterior =
                median(fit$s2.post),
            maximum_ql_posterior =
                max(fit$s2.post),
            minimum_tmm =
                min(dge$samples$norm.factors),
            maximum_tmm =
                max(dge$samples$norm.factors)
        )

        if (
            dataset == "A1"
            && population == "Endothelial"
        ) {

            sensitivity_source <- list(
                counts = y,
                metadata = meta
            )
        }

        cat(
            "PASS:", population,
            "| donors:", nrow(meta),
            "| genes:", nrow(dge),
            "| tests:", nrow(tab),
            "| family FDR significant:",
            sum(tab$FDR_family <= ALPHA),
            "\n"
        )

        rm(fit, dge, prepared, tab)

        invisible(gc())
    }
}

cat("\n===== 2. DATASET-WIDE FDR CORRECTION =====\n")

all_results <- do.call(rbind, results)

rownames(all_results) <- NULL

fit_diagnostics <- do.call(rbind, diagnostics)

rownames(fit_diagnostics) <- NULL

stopifnot(
    nrow(all_results) == 210993L,
    nrow(fit_diagnostics) == 42L,
    !anyDuplicated(
        all_results[
            c(
                "dataset",
                "cell_type",
                "contrast",
                "gene_id"
            )
        ]
    )
)

all_results$FDR_dataset <- NA_real_

for (dataset in DATASETS) {

    selected <- all_results$dataset == dataset

    all_results$FDR_dataset[selected] <-
        p.adjust(
            all_results$PValue[selected],
            method = "BH"
        )
}

stopifnot(
    !anyNA(all_results$FDR_dataset),
    all(
        all_results$FDR_dataset
        >= all_results$PValue - 1e-14
    ),
    all(
        all_results$FDR_family
        >= all_results$PValue - 1e-14
    )
)

all_results$significant_family <- as.integer(
    all_results$FDR_family <= ALPHA
)

all_results$significant_dataset <- as.integer(
    all_results$FDR_dataset <= ALPHA
)

all_results$large_effect <- as.integer(
    abs(all_results$logFC) >= LFC
)

all_results$significant_dataset_large_effect <-
    as.integer(
        all_results$significant_dataset == 1L
        & all_results$large_effect == 1L
    )

cat("PASS: 210,993 gene-level tests.\n")
cat("PASS: 126 population-contrast FDR families.\n")
cat("PASS: Seven dataset-wide FDR families.\n")

cat("\n===== 3. VERIFY CLEAN-REFERENCE AND ORACLE =====\n")

remove_dataset <- function(x, dataset) {

    y <- x[
        x$dataset == dataset,
        setdiff(colnames(x), "dataset"),
        drop = FALSE
    ]

    rownames(y) <- NULL

    y
}

clean <- remove_dataset(
    all_results, "C1"
)

oracle <- remove_dataset(
    all_results, "D1"
)

stopifnot(
    identical(clean, oracle),
    identical(
        remove_dataset(
            fit_diagnostics, "C1"
        ),
        remove_dataset(
            fit_diagnostics, "D1"
        )
    )
)

cat("PASS: Exact C1 and D1 DE results.\n")
cat("PASS: Exact C1 and D1 model diagnostics.\n")

cat("\n===== 4. CONSTRUCT SCIENTIFIC SUMMARIES =====\n")

summary_rows <- list()

for (dataset in DATASETS) {

    for (population in TYPES) {

        for (contrast in rownames(contrasts)) {

            z <- all_results[
                all_results$dataset == dataset
                & all_results$cell_type == population
                & all_results$contrast == contrast,
                ,
                drop = FALSE
            ]

            stopifnot(nrow(z) > 0)

            key <- paste(
                dataset,
                population,
                contrast,
                sep = "__"
            )

            selected <- z$significant_dataset == 1L

            summary_rows[[key]] <- data.frame(
                dataset = dataset,
                cell_type = population,
                contrast = contrast,
                genes_tested = nrow(z),
                family_fdr_significant =
                    sum(z$significant_family),
                dataset_fdr_significant =
                    sum(z$significant_dataset),
                dataset_fdr_upregulated =
                    sum(selected & z$logFC > 0),
                dataset_fdr_downregulated =
                    sum(selected & z$logFC < 0),
                dataset_fdr_and_large_effect =
                    sum(
                        z$significant_dataset_large_effect
                    ),
                minimum_pvalue = min(z$PValue),
                minimum_family_fdr =
                    min(z$FDR_family),
                minimum_dataset_fdr =
                    min(z$FDR_dataset)
            )
        }
    }
}

contrast_summary <- do.call(
    rbind, summary_rows
)

rownames(contrast_summary) <- NULL

stopifnot(
    nrow(contrast_summary) == 126L,
    sum(contrast_summary$genes_tested) == 210993L
)

write_tsv(
    all_results,
    "edger_results.tsv"
)

write_tsv(
    fit_diagnostics,
    "edger_fit_diagnostics.tsv"
)

write_tsv(
    contrast_summary,
    "edger_contrast_summary.tsv"
)

primary <- all_results[
    all_results$dataset == "A1",
    ,
    drop = FALSE
]

stopifnot(nrow(primary) == 31506L)

primary_summary <- contrast_summary[
    contrast_summary$dataset == "A1",
    ,
    drop = FALSE
]

write_tsv(
    primary,
    "primary_edger_results.tsv"
)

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
    primary_significant,
    "primary_edger_significant.tsv"
)

cat("\nPRIMARY A1 CONTRAST SUMMARY\n")

print(
    primary_summary[
        c(
            "cell_type",
            "contrast",
            "genes_tested",
            "family_fdr_significant",
            "dataset_fdr_significant",
            "dataset_fdr_upregulated",
            "dataset_fdr_downregulated"
        )
    ],
    row.names = FALSE
)

cat("\nTOP 20 PRIMARY GENES BY DATASET-WIDE FDR\n")

print(
    head(primary_significant, 20L)[
        c(
            "cell_type",
            "contrast",
            "gene_id",
            "logFC",
            "PValue",
            "FDR_dataset"
        )
    ],
    row.names = FALSE
)

cat("\n===== 5. ENDOTHELIAL 20-CELL SENSITIVITY =====\n")

stopifnot(
    !is.null(sensitivity_source)
)

meta <- sensitivity_source$metadata

selected <- meta$n_cells >= 20L

reduced_meta <- meta[
    selected, ,
    drop = FALSE
]

reduced_counts <- sensitivity_source$counts[
    ,
    reduced_meta$sample_id,
    drop = FALSE
]

reduced_X <- make_design(reduced_meta)

stopifnot(
    nrow(reduced_meta) == 16L,
    qr(reduced_X)$rank == 4L,
    all(
        table(
            factor(
                reduced_meta$disease_group,
                levels = c("HC", "RA", "PsA")
            )
        ) >= 3L
    )
)

# Filtering and TMM normalisation are recomputed
# for the reduced donor set.

prepared <- prepare_dge(
    reduced_counts, reduced_X
)

reduced_fit <- fit_model(
    prepared$dge,
    reduced_X
)

sensitivity <- test_contrasts(
    reduced_fit,
    "A1_threshold20",
    "Endothelial"
)

# Separate sensitivity testing family:
# all three endothelial disease contrasts.

sensitivity$FDR_sensitivity <- p.adjust(
    sensitivity$PValue,
    method = "BH"
)

write_tsv(
    sensitivity,
    "endothelial_threshold20_results.tsv"
)

reference <- primary[
    primary$cell_type == "Endothelial",
    c(
        "contrast",
        "gene_id",
        "logFC",
        "FDR_family"
    )
]

names(reference)[3:4] <- c(
    "full_logFC",
    "full_FDR_family"
)

matched <- merge(
    sensitivity,
    reference,
    by = c("contrast", "gene_id")
)

matched$logFC_change <-
    matched$logFC - matched$full_logFC

matched$direction_agreement <- as.integer(
    sign(matched$logFC)
    == sign(matched$full_logFC)
)

write_tsv(
    matched,
    "endothelial_threshold20_matched_comparison.tsv"
)

sensitivity_summary <- list()

for (contrast in rownames(contrasts)) {

    z <- sensitivity[
        sensitivity$contrast == contrast,
        ,
        drop = FALSE
    ]

    comparison <- matched[
        matched$contrast == contrast,
        ,
        drop = FALSE
    ]

    sensitivity_summary[[contrast]] <- data.frame(
        contrast = contrast,
        donors = nrow(reduced_meta),
        donors_removed = sum(!selected),
        design_rank = qr(reduced_X)$rank,
        residual_df =
            nrow(reduced_X) - qr(reduced_X)$rank,
        genes_tested = nrow(z),
        matched_genes = nrow(comparison),
        family_fdr_significant =
            sum(z$FDR_family <= ALPHA),
        sensitivity_fdr_significant =
            sum(z$FDR_sensitivity <= ALPHA),
        mean_absolute_logFC_change =
            mean(abs(comparison$logFC_change)),
        logFC_direction_agreement =
            mean(comparison$direction_agreement),
        matched_family_fdr_decision_agreement =
            mean(
                (comparison$FDR_family <= ALPHA)
                ==
                (comparison$full_FDR_family <= ALPHA)
            )
    )
}

sensitivity_summary <- do.call(
    rbind,
    sensitivity_summary
)

write_tsv(
    sensitivity_summary,
    "endothelial_threshold20_summary.tsv"
)

cat("\nENDOTHELIAL THRESHOLD SENSITIVITY\n")

print(
    sensitivity_summary,
    row.names = FALSE
)

cat("\n===== 6. SAVE COMPUTATIONAL PROVENANCE =====\n")

capture.output(
    sessionInfo(),
    file = file.path(out, "r_session_info.txt")
)

cat("\nPASS: 42 primary model fits.\n")
cat("PASS: One additional threshold sensitivity fit.\n")
cat("PASS: All 18 donors preserved in primary models.\n")
cat("PASS: No simulation gene truth used for inference.\n")
cat("PASS: All expected statistical outputs saved.\n")

