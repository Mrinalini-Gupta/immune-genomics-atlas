#!/usr/bin/env Rscript

# Donor-level pseudobulk statistical preparation.
# No differential expression tests are performed.

options(
    stringsAsFactors = FALSE,
    digits = 16
)

args <- commandArgs(trailingOnly = TRUE)

stopifnot(length(args) == 3L)

pre <- normalizePath(args[1], mustWork = TRUE)
out <- normalizePath(args[2], mustWork = TRUE)
rlib <- normalizePath(args[3], mustWork = TRUE)

.libPaths(c(rlib, .Library))

cat("================================================\n")
cat("IMMUNE GENOMICS ATLAS\n")
cat("CODE 18D.7B\n")
cat("PSEUDOBULK EXPERIMENTAL DESIGN\n")
cat("================================================\n")

cat("\n===== 1. VERIFY EXISTING R ENVIRONMENT =====\n")

expected <- c(
    edgeR = "5.0.0",
    DESeq2 = "1.54.0",
    limma = "4.0.0"
)

stopifnot(
    as.character(getRversion()) == "4.6.0"
)

package_records <- list()

for (pkg in names(expected)) {

    stopifnot(
        requireNamespace(pkg, quietly = TRUE)
    )

    observed <- as.character(
        packageVersion(pkg)
    )

    stopifnot(
        observed == expected[[pkg]]
    )

    location <- normalizePath(
        find.package(pkg),
        mustWork = TRUE
    )

    expected_location <- normalizePath(
        file.path(rlib, pkg),
        mustWork = TRUE
    )

    stopifnot(
        identical(location, expected_location)
    )

    package_records[[pkg]] <- data.frame(
        package = pkg,
        version = observed
    )

    cat("PASS:", pkg, observed, "\n")
}

write_tsv <- function(x, name, row_names = FALSE) {

    write.table(
        x,
        file = file.path(out, name),
        sep = "\t",
        quote = FALSE,
        row.names = row_names,
        col.names = TRUE,
        na = "NA"
    )
}

write_tsv(
    do.call(rbind, package_records),
    "r_package_versions.tsv"
)

capture.output(
    sessionInfo(),
    file = file.path(out, "r_session_info.txt")
)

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

genes <- read.delim(
    file.path(pre, "gene_inventory.tsv"),
    check.names = FALSE
)$gene_id

stopifnot(
    length(genes) == 3000L,
    !anyDuplicated(genes)
)

configuration <- data.frame(
    parameter = c(
        "primary_dataset",
        "oracle_dataset",
        "replication_unit",
        "design_formula",
        "reference_disease",
        "reference_batch",
        "min_count",
        "min_total_count",
        "large_n",
        "min_prop",
        "normalisation",
        "primary_sample_exclusion",
        "gene_truth_used_for_filtering",
        "differential_expression_performed"
    ),
    value = c(
        "A1",
        "D1",
        "donor",
        "~ technical_batch + disease_group",
        "HC",
        "A",
        "10",
        "15",
        "10",
        "0.7",
        "TMM",
        "none",
        "false",
        "false"
    )
)

write_tsv(
    configuration,
    "statistical_preparation_configuration.tsv"
)

contrasts <- rbind(
    RA_vs_HC  = c(0, 0, 1, 0),
    PsA_vs_HC = c(0, 0, 0, 1),
    RA_vs_PsA = c(0, 0, 1, -1)
)

colnames(contrasts) <- c(
    "Intercept",
    "batch_B",
    "disease_RA",
    "disease_PsA"
)

write_tsv(
    data.frame(
        contrast = rownames(contrasts),
        contrasts,
        check.names = FALSE
    ),
    "contrast_matrix.tsv"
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

    X
}

summary_rows <- list()
normalisation_rows <- list()
filter_rows <- list()
threshold_rows <- list()
mds_rows <- list()

masks <- setNames(
    vector("list", length(DATASETS)),
    DATASETS
)

design_reference <- NULL

cat("\n===== 2. PREPARE ALL 42 DATASET-POPULATION GROUPS =====\n")

for (dataset in DATASETS) {

    cat("\nDATASET:", dataset, "\n")

    folder <- file.path(pre, dataset)

    counts <- as.matrix(
        read.delim(
            file.path(folder, "counts.tsv"),
            row.names = 1,
            check.names = FALSE
        )
    )

    metadata <- read.delim(
        file.path(folder, "sample_metadata.tsv"),
        check.names = FALSE
    )

    stopifnot(
        identical(dim(counts), c(3000L, 108L)),
        identical(rownames(counts), genes),
        identical(
            colnames(counts),
            metadata$sample_id
        ),
        !anyDuplicated(metadata$sample_id),
        all(metadata$dataset == dataset),
        is.numeric(counts),
        all(is.finite(counts)),
        all(counts >= 0),
        all(counts == floor(counts)),
        all(
            colSums(counts)
            == metadata$library_size
        )
    )

    masks[[dataset]] <- list()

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
            all(meta$n_cells > 0),
            all(meta$library_size > 0)
        )

        balance <- table(
            factor(
                meta$disease_group,
                levels = c("HC", "RA", "PsA")
            ),
            factor(
                meta$technical_batch,
                levels = c("A", "B")
            )
        )

        stopifnot(
            identical(dim(balance), c(3L, 2L)),
            all(balance == 3)
        )

        X <- make_design(meta)

        rank <- qr(X)$rank

        stopifnot(
            identical(dim(X), c(18L, 4L)),
            rank == 4L
        )

        donor_design <- data.frame(
            donor_id = meta$donor_id,
            X,
            row.names = NULL,
            check.names = FALSE
        )

        if (is.null(design_reference)) {

            design_reference <- donor_design

            write_tsv(
                design_reference,
                "donor_design_matrix.tsv"
            )

        } else {

            stopifnot(
                identical(
                    design_reference,
                    donor_design
                )
            )
        }

        y <- counts[
            ,
            meta$sample_id,
            drop = FALSE
        ]

        stopifnot(
            all(colSums(y) > 0)
        )

        dge <- edgeR::DGEList(counts = y)

        # Expression-only filtering. No simulation
        # gene truth or DE p-values are consulted.

        keep <- edgeR::filterByExpr(
            dge,
            design = X,
            min.count = 10,
            min.total.count = 15,
            large.n = 10,
            min.prop = 0.7
        )

        stopifnot(
            length(keep) == 3000L,
            !anyNA(keep),
            sum(keep) > 0L
        )

        masks[[dataset]][[population]] <- keep

        key <- paste(
            dataset, population, sep = "__"
        )

        filter_rows[[key]] <- data.frame(
            dataset = dataset,
            cell_type = population,
            gene_id = genes,
            retained = as.integer(keep),
            total_raw_count = rowSums(y),
            samples_with_nonzero_count =
                rowSums(y > 0)
        )

        # Recompute library sizes after filtering.
        # Preserve integer counts and estimate offsets.

        filtered <- dge[
            keep, ,
            keep.lib.sizes = FALSE
        ]

        stopifnot(
            all(filtered$samples$lib.size > 0),
            all(filtered$counts == floor(filtered$counts))
        )

        filtered <- edgeR::calcNormFactors(
            filtered,
            method = "TMM",
            logratioTrim = 0.3,
            sumTrim = 0.05,
            doWeighting = TRUE,
            Acutoff = -1e10
        )

        factors <- filtered$samples$norm.factors
        library <- filtered$samples$lib.size

        effective <- library * factors

        stopifnot(
            all(is.finite(factors)),
            all(factors > 0),
            abs(sum(log(factors))) < 1e-8,
            all(is.finite(effective)),
            all(effective > 0)
        )

        normalisation_rows[[key]] <- data.frame(
            dataset = dataset,
            cell_type = population,
            sample_id = meta$sample_id,
            donor_id = meta$donor_id,
            disease_group = meta$disease_group,
            technical_batch = meta$technical_batch,
            n_cells = meta$n_cells,
            original_library_size = colSums(y),
            filtered_library_size = library,
            tmm_factor = factors,
            effective_library_size = effective,
            log_offset = log(effective),
            below_20_cells = as.integer(
                meta$n_cells < 20
            ),
            below_50_cells = as.integer(
                meta$n_cells < 50
            ),
            row.names = NULL
        )

        summary_rows[[key]] <- data.frame(
            dataset = dataset,
            cell_type = population,
            samples = ncol(y),
            independent_donors = length(
                unique(meta$donor_id)
            ),
            design_rank = rank,
            residual_df = nrow(X) - rank,
            original_genes = nrow(y),
            genes_retained = sum(keep),
            genes_filtered = sum(!keep),
            retained_gene_fraction = mean(keep),
            raw_counts_before = sum(y),
            raw_counts_retained = sum(
                filtered$counts
            ),
            raw_count_retention = sum(
                filtered$counts
            ) / sum(y),
            minimum_cells = min(meta$n_cells),
            minimum_tmm_factor = min(factors),
            maximum_tmm_factor = max(factors),
            minimum_effective_library = min(
                effective
            ),
            maximum_effective_library = max(
                effective
            )
        )

        # Expression diagnostics:
        # MDS is exploratory, never used to exclude donors.

        mds <- limma::plotMDS(
            filtered,
            top = min(500L, nrow(filtered)),
            plot = FALSE
        )

        stopifnot(
            length(mds$x) == 18L,
            length(mds$y) == 18L,
            all(is.finite(mds$x)),
            all(is.finite(mds$y))
        )

        mds_rows[[key]] <- data.frame(
            dataset = dataset,
            cell_type = population,
            sample_id = meta$sample_id,
            donor_id = meta$donor_id,
            disease_group = meta$disease_group,
            technical_batch = meta$technical_batch,
            MDS1 = unname(mds$x),
            MDS2 = unname(mds$y)
        )

        # Assess feasibility of two possible
        # low-cell-count sensitivity analyses.

        for (threshold in c(20L, 50L)) {

            selected <- meta$n_cells >= threshold

            reduced <- X[
                selected, ,
                drop = FALSE
            ]

            disease_counts <- table(
                factor(
                    meta$disease_group[selected],
                    levels = c("HC", "RA", "PsA")
                )
            )

            reduced_rank <- if (
                nrow(reduced) > 0L
            ) {
                qr(reduced)$rank
            } else {
                0L
            }

            feasible <- (
                reduced_rank == 4L
                && all(disease_counts >= 3L)
                && nrow(reduced) > 4L
            )

            threshold_key <- paste(
                key, threshold, sep = "__"
            )

            threshold_rows[[threshold_key]] <- data.frame(
                dataset = dataset,
                cell_type = population,
                minimum_cell_threshold = threshold,
                samples_retained = sum(selected),
                samples_removed = sum(!selected),
                HC = as.integer(
                    disease_counts["HC"]
                ),
                RA = as.integer(
                    disease_counts["RA"]
                ),
                PsA = as.integer(
                    disease_counts["PsA"]
                ),
                design_rank = reduced_rank,
                residual_df = nrow(reduced) -
                    reduced_rank,
                feasible = as.integer(feasible)
            )
        }

        cat(
            "PASS:", population,
            "| donors:", ncol(y),
            "| retained genes:", sum(keep),
            "| filtered genes:", sum(!keep),
            "| TMM range:",
            sprintf(
                "%.4f - %.4f",
                min(factors), max(factors)
            ),
            "\n"
        )
    }
}

cat("\n===== 3. CONSTRUCT MATCHED GENE INVENTORIES =====\n")

common_rows <- list()
common_summary <- list()

for (population in TYPES) {

    matrix <- do.call(
        cbind,
        lapply(
            DATASETS,
            function(dataset) {
                masks[[dataset]][[population]]
            }
        )
    )

    colnames(matrix) <- DATASETS

    all_common <- rowSums(matrix) ==
        length(DATASETS)

    qc_common <- rowSums(
        matrix[, c("A1", "A2", "B1", "B2")]
    ) == 4L

    cluster_common <- rowSums(
        matrix[, c("A1", "B1", "C1", "D1")]
    ) == 4L

    stopifnot(
        identical(
            matrix[, "C1"],
            matrix[, "D1"]
        )
    )

    common_rows[[population]] <- data.frame(
        cell_type = population,
        gene_id = genes,
        matrix * 1L,
        common_all_seven = as.integer(
            all_common
        ),
        common_qc_prediction_arms = as.integer(
            qc_common
        ),
        common_cluster_and_oracle = as.integer(
            cluster_common
        ),
        check.names = FALSE
    )

    common_summary[[population]] <- data.frame(
        cell_type = population,
        A1_genes = sum(matrix[, "A1"]),
        B1_genes = sum(matrix[, "B1"]),
        D1_genes = sum(matrix[, "D1"]),
        common_all_seven = sum(all_common),
        common_qc_prediction_arms = sum(qc_common),
        common_cluster_and_oracle = sum(
            cluster_common
        )
    )

    cat(
        population,
        "| all-seven intersection:",
        sum(all_common),
        "\n"
    )
}

cat("\n===== 4. SAVE STATISTICAL PREPARATION RESULTS =====\n")

summary <- do.call(rbind, summary_rows)
normalisation <- do.call(rbind, normalisation_rows)
filters <- do.call(rbind, filter_rows)
sensitivity <- do.call(rbind, threshold_rows)
mds <- do.call(rbind, mds_rows)

stopifnot(
    nrow(summary) == 42L,
    nrow(normalisation) == 756L,
    nrow(filters) == 126000L,
    nrow(sensitivity) == 84L,
    nrow(mds) == 756L
)

write_tsv(
    summary,
    "design_filtering_summary.tsv"
)

write_tsv(
    normalisation,
    "sample_normalisation.tsv"
)

write_tsv(
    filters,
    "gene_filter_inventory.tsv"
)

write_tsv(
    do.call(rbind, common_rows),
    "common_gene_inventory.tsv"
)

write_tsv(
    do.call(rbind, common_summary),
    "common_gene_summary.tsv"
)

write_tsv(
    sensitivity,
    "sample_threshold_feasibility.tsv"
)

write_tsv(
    mds,
    "sample_mds_coordinates.tsv"
)

cat("\nPRIMARY DATASET A1 — EXPRESSION FILTERING\n")

print(
    summary[
        summary$dataset == "A1",
        c(
            "cell_type",
            "samples",
            "design_rank",
            "genes_retained",
            "genes_filtered",
            "raw_count_retention",
            "minimum_tmm_factor",
            "maximum_tmm_factor"
        )
    ],
    row.names = FALSE
)

cat("\nMATCHED GENE INVENTORIES\n")

print(
    do.call(rbind, common_summary),
    row.names = FALSE
)

cat("\nPRIMARY LOW-CELL-COUNT SENSITIVITY FEASIBILITY\n")

print(
    sensitivity[
        sensitivity$dataset == "A1",
        ,
        drop = FALSE
    ],
    row.names = FALSE
)

cat("\nPASS: 42 full-rank designs.\n")
cat("PASS: 126,000 gene filter decisions.\n")
cat("PASS: 756 TMM-normalised sample offsets.\n")
cat("PASS: 84 threshold feasibility assessments.\n")
cat("PASS: Original raw counts remain unchanged.\n")
cat("No differential expression tests performed.\n")

