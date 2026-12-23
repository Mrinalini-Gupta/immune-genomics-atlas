options(warn = 1, digits = 17)

args <- commandArgs(trailingOnly = TRUE)

stopifnot(length(args) == 2)

contract_path <- args[1]
output <- args[2]

dir.create(
    output,
    recursive = TRUE,
    showWarnings = FALSE
)

contracts <- read.delim(
    contract_path,
    stringsAsFactors = FALSE,
    check.names = FALSE
)

stopifnot(
    all(
        c("input_id", "resolved_path") %in%
        names(contracts)
    ),
    !anyDuplicated(contracts$input_id)
)

get_input <- function(id) {

    index <- match(
        id,
        contracts$input_id
    )

    stopifnot(!is.na(index))

    path <- contracts$resolved_path[index]

    stopifnot(file.exists(path))

    path
}

save_table <- function(data, name) {

    write.table(
        data,
        file.path(output, name),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE,
        na = "NA"
    )
}

as_flag <- function(x) {

    if (is.logical(x)) {

        stopifnot(!anyNA(x))

        return(x)
    }

    s <- tolower(as.character(x))

    stopifnot(
        all(s %in% c(
            "true", "false",
            "1", "0",
            "t", "f"
        ))
    )

    s %in% c("true", "1", "t")
}

# ==================================================
# MODULE 1: EXACT DIFFERENTIAL ABUNDANCE INFERENCE
# ==================================================

cat("\n===== DIFFERENTIAL ABUNDANCE =====\n")

a <- read.delim(
    get_input("ABUNDANCE_PRIMARY"),
    stringsAsFactors = FALSE,
    check.names = FALSE
)

permutations <- read.delim(
    get_input("ABUNDANCE_PERMUTATIONS"),
    stringsAsFactors = FALSE,
    check.names = FALSE
)

required <- c(
    "annotation",
    "RA_minus_PsA_difference_pp",
    "exact_permutation_pvalue",
    "BH_FDR",
    "arm",
    "extreme_allocations",
    "total_allocations"
)

stopifnot(
    all(required %in% names(a)),
    nrow(a) == 6,
    !anyDuplicated(a$annotation)
)

stopifnot(
    all(
        c(
            "arm",
            "annotation",
            "allocation_id",
            "permuted_effect_pp"
        ) %in% names(permutations)
    )
)

results <- lapply(
    seq_len(nrow(a)),
    function(i) {

        observed <- a[i, ]

        null <- permutations[
            permutations$arm ==
                observed$arm &
            permutations$annotation ==
                observed$annotation,
        ]

        stopifnot(
            nrow(null) ==
                observed$total_allocations,
            !anyDuplicated(
                null$allocation_id
            ),
            all(
                is.finite(
                    null$permuted_effect_pp
                )
            )
        )

        # The tolerance protects against small numerical
        # differences when identifying equality at the
        # observed absolute effect.

        extreme <- sum(
            abs(null$permuted_effect_pp) >=
                abs(
                    observed$RA_minus_PsA_difference_pp
                ) - 1e-10
        )

        p <- extreme / nrow(null)

        data.frame(
            annotation = observed$annotation,
            arm = observed$arm,
            observed_difference_pp =
                observed$RA_minus_PsA_difference_pp,
            allocations = nrow(null),
            extreme_allocations = extreme,
            reconstructed_pvalue = p,
            historical_pvalue =
                observed$exact_permutation_pvalue,
            historical_BH_FDR =
                observed$BH_FDR,
            historical_extreme_allocations =
                observed$extreme_allocations
        )
    }
)

abundance <- do.call(rbind, results)

abundance$reconstructed_BH_FDR <- p.adjust(
    abundance$reconstructed_pvalue,
    method = "BH"
)

abundance$pvalue_abs_difference <- abs(
    abundance$reconstructed_pvalue -
    abundance$historical_pvalue
)

abundance$FDR_abs_difference <- abs(
    abundance$reconstructed_BH_FDR -
    abundance$historical_BH_FDR
)

stopifnot(
    all(
        abundance$extreme_allocations ==
        abundance$historical_extreme_allocations
    ),
    max(
        abundance$pvalue_abs_difference
    ) < 1e-10,
    max(
        abundance$FDR_abs_difference
    ) < 1e-10
)

save_table(
    abundance,
    "reproduced_abundance_inference.tsv"
)

print(abundance)

cat(
    "PASS: Exact permutation and BH inference reproduced\n"
)

# ==================================================
# MODULE 2: CROSS-TRANSCRIPTOMIC GENE CORRELATIONS
# ==================================================

cat("\n===== CROSS-TRANSCRIPTOMIC GENE EVIDENCE =====\n")

g <- read.delim(
    gzfile(get_input("CROSS_GENE")),
    stringsAsFactors = FALSE,
    check.names = FALSE
)

required <- c(
    "annotation",
    "gene_id",
    "bulk_log2FC",
    "edgeR_log2FC",
    "comparable_tested_gene"
)

stopifnot(
    all(required %in% names(g)),
    !anyDuplicated(
        g[, c("annotation", "gene_id")]
    )
)

g <- g[
    as_flag(
        g$comparable_tested_gene
    ) &
    is.finite(g$bulk_log2FC) &
    is.finite(g$edgeR_log2FC),
]

gene_summary <- do.call(
    rbind,
    lapply(
        split(g, g$annotation),
        function(z) {

            data.frame(
                annotation =
                    z$annotation[1],
                comparable_genes =
                    nrow(z),
                spearman_rho = cor(
                    z$bulk_log2FC,
                    z$edgeR_log2FC,
                    method = "spearman"
                )
            )
        }
    )
)

save_table(
    gene_summary,
    "reproduced_cross_gene_correlations.tsv"
)

print(gene_summary)

# ==================================================
# MODULE 3: CROSS-TRANSCRIPTOMIC PATHWAY CORRELATIONS
# ==================================================

cat("\n===== CROSS-TRANSCRIPTOMIC PATHWAY EVIDENCE =====\n")

p <- read.delim(
    gzfile(get_input("CROSS_PATHWAY")),
    stringsAsFactors = FALSE,
    check.names = FALSE
)

required <- c(
    "annotation",
    "database",
    "term_id",
    "NES",
    "bulk_NES",
    "comparable_pathway"
)

stopifnot(
    all(required %in% names(p)),
    !anyDuplicated(
        p[, c(
            "annotation",
            "database",
            "term_id"
        )]
    )
)

p <- p[
    as_flag(p$comparable_pathway) &
    is.finite(p$NES) &
    is.finite(p$bulk_NES),
]

pathway_summary <- do.call(
    rbind,
    lapply(
        split(
            p,
            interaction(
                p$annotation,
                p$database,
                drop = TRUE
            )
        ),
        function(z) {

            data.frame(
                annotation =
                    z$annotation[1],
                database =
                    z$database[1],
                comparable_pathways =
                    nrow(z),
                spearman_rho = cor(
                    z$bulk_NES,
                    z$NES,
                    method = "spearman"
                )
            )
        }
    )
)

save_table(
    pathway_summary,
    "reproduced_cross_pathway_correlations.tsv"
)

print(pathway_summary)

# ==================================================
# MODULE 4: ANNOTATION UNCERTAINTY
# ==================================================

cat("\n===== ANNOTATION UNCERTAINTY =====\n")

atlas <- read.delim(
    get_input("ATLAS_ANNOTATION"),
    stringsAsFactors = FALSE,
    check.names = FALSE
)

stopifnot(
    nrow(atlas) == 14,
    !anyDuplicated(
        atlas[, c(
            "population",
            "annotation"
        )]
    )
)

atlas_summary <- do.call(
    rbind,
    lapply(
        split(atlas, atlas$population),
        function(z) {

            unresolved <- z[
                z$annotation == "Unresolved",
            ]

            stopifnot(
                nrow(unresolved) == 1
            )

            total_broad <- sum(
                z$broad_cluster_profiles
            )

            total_strict <- sum(
                z$strict_marker_supported_profiles
            )

            stopifnot(
                total_broad == total_strict,
                total_broad > 0
            )

            broad_fraction <-
                unresolved$broad_cluster_profiles /
                total_broad

            strict_fraction <-
                unresolved$strict_marker_supported_profiles /
                total_strict

            stopifnot(
                abs(
                    broad_fraction -
                    unresolved$broad_cluster_fraction
                ) < 1e-12,

                abs(
                    strict_fraction -
                    unresolved$strict_annotation_fraction
                ) < 1e-12
            )

            data.frame(
                population =
                    z$population[1],
                profile_records =
                    total_broad,
                broad_unresolved_fraction =
                    broad_fraction,
                strict_unresolved_fraction =
                    strict_fraction,
                broad_resolved_fraction =
                    1 - broad_fraction,
                strict_resolved_fraction =
                    1 - strict_fraction
            )
        }
    )
)

save_table(
    atlas_summary,
    "reproduced_annotation_uncertainty.tsv"
)

print(atlas_summary)

writeLines(
    capture.output(sessionInfo()),
    file.path(
        output,
        "R_session_info.txt"
    )
)

cat(
    "\nPASS: Statistical reconstruction modules executed\n"
)
