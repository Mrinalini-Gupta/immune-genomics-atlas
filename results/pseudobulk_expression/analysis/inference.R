
options(
    warn = 1,
    digits = 17
)

.libPaths(
    c(
        Sys.getenv("IGA_R_LIBRARY"),
        .Library
    ),
    include.site = FALSE
)

suppressPackageStartupMessages({

    library(edgeR)
    library(limma)
    library(DESeq2)
    library(ggplot2)

})

root <- Sys.getenv("ROOT")
out <- Sys.getenv("OUT")

set.seed(20261223)

stopifnot(

    as.character(
        packageVersion("edgeR")
    ) == "5.0.0",

    as.character(
        packageVersion("limma")
    ) == "4.0.0",

    as.character(
        packageVersion("DESeq2")
    ) == "1.54.0"
)

for (p in c(
    "edgeR",
    "limma",
    "DESeq2",
    "ggplot2"
)) {

    stopifnot(

        identical(

            normalizePath(
                find.package(p)
            ),

            normalizePath(
                file.path(
                    Sys.getenv("IGA_R_LIBRARY"),
                    p
                )
            )
        )
    )
}

cat("PASS: Locked package provenance\n")

annotations <- c(

    "Endothelial",

    "Fibroblast",

    "Myeloid"
)

thresholds <- c(0, .5, 1)

target <- "ENSG00000173452"

pb <- file.path(

    root,

    "scratch",

    "real-synovial-pseudobulk-UmtgnP7x",

    "expression_designs"
)

de <- file.path(

    root,

    "scratch",

    "real-synovial-differential-expression-juL9l5cR"
)

results <- list()
status <- list()
invalid <- list()
inventory <- list()
historical <- list()
omissions <- list()
fit_errors <- list()

write_table <- function(

    x,

    name,

    local = FALSE
) {

    folder <- if (local) {

        "local"

    } else {

        "tables"
    }

    write.table(

        x,

        file.path(

            out,

            folder,

            paste0(name, ".tsv")
        ),

        sep = "\t",

        quote = FALSE,

        row.names = FALSE,

        na = "NA"
    )
}

read_table <- function(path) {

    stopifnot(file.exists(path))

    read.delim(

        path,

        stringsAsFactors = FALSE,

        check.names = FALSE
    )
}

append_status <- function(

    annotation,

    method,

    threshold,

    state,

    tested = NA_integer_,

    available = NA_integer_,

    invalid_n = NA_integer_,

    maximum_p = NA_real_,

    minimum_p = NA_real_,

    message = ""
) {

    row <- data.frame(

        annotation = annotation,

        method = method,

        threshold = threshold,

        status = state,

        tested = tested,

        available = available,

        invalid_probabilities = invalid_n,

        maximum_pvalue = maximum_p,

        minimum_pvalue = minimum_p,

        detail = message,

        stringsAsFactors = FALSE
    )

    status[[
        length(status) + 1
    ]] <<- row

    print(row)

    write_table(

        do.call(rbind, status),

        "execution_status"
    )
}

# ==================================================
# 1. VALIDATE EVERY PROBABILITY VECTOR INDEPENDENTLY
# ==================================================

register_results <- function(

    table,

    annotation,

    method,

    threshold,

    p_column,

    effect_column,

    n_RA,

    n_PsA,

    expected_genes,

    allow_missing = FALSE
) {

    stopifnot(

        p_column %in% names(table),

        effect_column %in% names(table),

        !anyDuplicated(rownames(table)),

        setequal(
            rownames(table),
            expected_genes
        )
    )

    p <- table[[p_column]]

    effect <- table[[effect_column]]

    finite <- is.finite(p)

    invalid_probability <-

        is.nan(p) |

        is.infinite(p) |

        (finite & (p < 0 | p > 1))

    missing <- is.na(p) &
        !is.nan(p)

    invalid_effect <-

        finite & !is.finite(effect)

    bad <-

        invalid_probability |

        invalid_effect |

        (!allow_missing & missing)

    if (

        any(bad) ||

        !any(finite)
    ) {

        if (any(bad)) {

            invalid[[
                length(invalid) + 1
            ]] <<- data.frame(

                annotation = annotation,

                method = method,

                threshold = threshold,

                gene_id = rownames(table)[bad],

                log2FC = effect[bad],

                raw_pvalue = p[bad],

                invalid_probability =
                    invalid_probability[bad],

                invalid_effect =
                    invalid_effect[bad],

                missing = missing[bad]
            )

            write_table(

                do.call(rbind, invalid),

                "invalid_gene_probabilities",

                local = TRUE
            )
        }

        write_table(

            data.frame(

                gene_id = rownames(table),

                table,

                check.names = FALSE
            ),

            paste0(

                "REJECTED_",

                annotation,

                "_",

                method,

                "_",

                threshold
            ),

            local = TRUE
        )

        append_status(

            annotation,

            method,

            threshold,

            "REJECTED_NUMERICAL",

            nrow(table),

            sum(finite),

            sum(invalid_probability),

            if (any(finite)) {

                max(p[finite])

            } else NA_real_,

            if (any(finite)) {

                min(p[finite])

            } else NA_real_,

            "Invalid or unavailable statistical output"
        )

        return(invisible(NULL))
    }

    adjusted <- rep(

        NA_real_,

        length(p)
    )

    adjusted[finite] <- p.adjust(

        p[finite],

        method = "BH",

        n = length(p)
    )

    stopifnot(

        all(

            is.na(adjusted) |

            (

                is.finite(adjusted) &

                adjusted >= 0 &

                adjusted <= 1
            )
        )
    )

    z <- data.frame(

        annotation = annotation,

        method = method,

        threshold = threshold,

        gene_id = rownames(table),

        RA_samples = n_RA,

        PsA_samples = n_PsA,

        log2FC = effect,

        pvalue = p,

        local_FDR = adjusted
    )

    results[[
        length(results) + 1
    ]] <<- z

    append_status(

        annotation,

        method,

        threshold,

        "PASS",

        nrow(z),

        sum(finite),

        0,

        max(p[finite]),

        min(p[finite])
    )

    # Save every successful analysis immediately.

    write_table(

        z,

        paste0(

            annotation,

            "_",

            method,

            "_",

            threshold
        ),

        local = TRUE
    )

    invisible(z)
}

safe_test <- function(

    annotation,

    method,

    threshold,

    expr
) {

    tryCatch({

        force(expr)

    }, error = function(e) {

        append_status(

            annotation,

            method,

            threshold,

            "EXECUTION_ERROR",

            message = conditionMessage(e)
        )

        NULL
    })
}

# ==================================================
# 2. LOAD AND VALIDATE BIOLOGICAL SAMPLE COUNTS
# ==================================================

load_inputs <- function(annotation) {

    job <- paste0(

        "B2__",

        annotation
    )

    path <- file.path(

        pb,

        job
    )

    raw <- read_table(

        file.path(

            path,

            "raw_counts.tsv.gz"
        )
    )

    meta <- read_table(

        file.path(

            path,

            "sample_metadata.tsv"
        )
    )

    stopifnot(

        !anyDuplicated(raw$gene_id),

        !anyDuplicated(
            meta$sample_accession
        ),

        all(

            meta$sample_accession %in%

            names(raw)
        )
    )

    counts <- as.matrix(

        raw[

            ,

            meta$sample_accession,

            drop = FALSE
        ]
    )

    storage.mode(counts) <- "double"

    rownames(counts) <- raw$gene_id

    stopifnot(

        all(is.finite(counts)),

        all(counts >= 0),

        all(counts == floor(counts)),

        all(colSums(counts) > 0)
    )

    group <- factor(

        meta$disease_group,

        levels = c("PsA", "RA")
    )

    stopifnot(

        !anyNA(group),

        all(table(group) >= 2)
    )

    design <- model.matrix(~group)

    stopifnot(

        qr(design)$rank == ncol(design),

        "groupRA" %in% colnames(design)
    )

    y <- edgeR::DGEList(

        counts,

        group = group
    )

    keep <- edgeR::filterByExpr(

        y,

        design = design
    )

    names(keep) <- rownames(counts)

    stopifnot(sum(keep) > 0)

    y <- y[

        keep,

        ,

        keep.lib.sizes = FALSE
    ]

    y <- edgeR::normLibSizes(

        y,

        method = "TMM"
    )

    list(

        counts = counts,

        metadata = meta,

        group = group,

        design = design,

        keep = keep,

        y = y,

        job = job
    )
}

# ==================================================
# 3. FIT ALL STATISTICAL FRAMEWORKS INDEPENDENTLY
# ==================================================

for (annotation in annotations) {

    cat(

        "\n====================================\n",

        "LINEAGE: ",

        annotation,

        "\n====================================\n",

        sep = ""
    )

    d <- load_inputs(annotation)

    n_RA <- sum(d$group == "RA")
    n_PsA <- sum(d$group == "PsA")

    genes <- rownames(d$y)

    print(table(d$group))

    inventory[[
        length(inventory) + 1
    ]] <- data.frame(

        annotation = annotation,

        RA_samples = n_RA,

        PsA_samples = n_PsA,

        original_genes =
            nrow(d$counts),

        retained_genes =
            length(genes)
    )

    write_table(

        do.call(rbind, inventory),

        "biological_sample_inventory"
    )

    # ----------------------------------------------
    # A. LEGACY EDGER
    # ----------------------------------------------

    cat("\n===== LEGACY EDGER MODEL =====\n")

    edge_fit <- tryCatch({

        y <- edgeR::estimateDisp(

            d$y,

            d$design,

            robust = TRUE
        )

        edgeR::glmQLFit(

            y,

            d$design,

            robust = TRUE,

            legacy = TRUE
        )

    }, error = function(e) {

        message(conditionMessage(e))

        e
    })

    for (threshold in thresholds) {

        method <- if (threshold == 0) {

            "edgeR_legacy_QL"

        } else {

            "edgeR_legacy_TREAT_worst"
        }

        cat(

            "\nRUN:",

            annotation,

            method,

            threshold,

            "\n"
        )

        if (inherits(edge_fit, "error")) {

            append_status(

                annotation,

                method,

                threshold,

                "FIT_ERROR",

                message =
                    conditionMessage(edge_fit)
            )

            next
        }

        safe_test(

            annotation,

            method,

            threshold,

            {

                test <- if (threshold == 0) {

                    edgeR::glmQLFTest(

                        edge_fit,

                        coef = "groupRA"
                    )

                } else {

                    edgeR::glmTreat(

                        edge_fit,

                        coef = "groupRA",

                        lfc = threshold,

                        null = "worst.case",

                        legacy = TRUE
                    )
                }

                register_results(

                    test$table,

                    annotation,

                    method,

                    threshold,

                    "PValue",

                    "logFC",

                    n_RA,

                    n_PsA,

                    genes
                )
            }
        )
    }

    # ----------------------------------------------
    # B. LIMMA-VOOM
    # ----------------------------------------------

    cat("\n===== LIMMA-VOOM MODEL =====\n")

    limma_fit <- tryCatch({

        v <- limma::voom(

            d$y,

            d$design,

            plot = FALSE
        )

        limma::lmFit(

            v,

            d$design
        )

    }, error = function(e) e)

    for (threshold in thresholds) {

        method <- if (threshold == 0) {

            "limma_voom"

        } else {

            "limma_voom_TREAT"
        }

        cat(

            "\nRUN:",

            annotation,

            method,

            threshold,

            "\n"
        )

        if (inherits(limma_fit, "error")) {

            append_status(

                annotation,

                method,

                threshold,

                "FIT_ERROR",

                message =
                    conditionMessage(limma_fit)
            )

            next
        }

        safe_test(

            annotation,

            method,

            threshold,

            {

                if (threshold == 0) {

                    f <- limma::eBayes(

                        limma_fit,

                        robust = TRUE
                    )

                    tab <- limma::topTable(

                        f,

                        coef = "groupRA",

                        number = Inf,

                        sort.by = "none"
                    )

                } else {

                    f <- limma::treat(

                        limma_fit,

                        lfc = threshold,

                        robust = TRUE
                    )

                    tab <- limma::topTreat(

                        f,

                        coef = "groupRA",

                        number = Inf,

                        sort.by = "none"
                    )
                }

                register_results(

                    tab,

                    annotation,

                    method,

                    threshold,

                    "P.Value",

                    "logFC",

                    n_RA,

                    n_PsA,

                    genes
                )
            }
        )
    }

    # ----------------------------------------------
    # C. DESEQ2
    # ----------------------------------------------

    cat("\n===== DESEQ2 MODEL =====\n")

    deseq_fit <- tryCatch({

        counts <- d$counts[

            d$keep,

            ,

            drop = FALSE
        ]

        stopifnot(

            max(counts) <=
                .Machine$integer.max
        )

        storage.mode(counts) <- "integer"

        metadata <- data.frame(

            group = d$group,

            row.names = colnames(counts)
        )

        dds <- DESeq2::DESeqDataSetFromMatrix(

            countData = counts,

            colData = metadata,

            design = ~group
        )

        DESeq2::DESeq(

            dds,

            quiet = TRUE,

            minReplicatesForReplace = Inf
        )

    }, error = function(e) e)

    for (threshold in thresholds) {

        method <- if (threshold == 0) {

            "DESeq2_Wald"

        } else {

            "DESeq2_threshold"
        }

        cat(

            "\nRUN:",

            annotation,

            method,

            threshold,

            "\n"
        )

        if (inherits(deseq_fit, "error")) {

            append_status(

                annotation,

                method,

                threshold,

                "FIT_ERROR",

                message =
                    conditionMessage(deseq_fit)
            )

            next
        }

        safe_test(

            annotation,

            method,

            threshold,

            {

                tab <- DESeq2::results(

                    deseq_fit,

                    contrast = c(

                        "group",

                        "RA",

                        "PsA"
                    ),

                    lfcThreshold = threshold,

                    altHypothesis = "greaterAbs",

                    independentFiltering = FALSE
                )

                register_results(

                    as.data.frame(tab),

                    annotation,

                    method,

                    threshold,

                    "pvalue",

                    "log2FoldChange",

                    n_RA,

                    n_PsA,

                    genes,

                    allow_missing = TRUE
                )
            }
        )
    }

    # ----------------------------------------------
    # D. HISTORICAL MODEL COMPARISON
    # ----------------------------------------------

    old <- read_table(

        file.path(

            de,

            "fits",

            d$job,

            "integrated_gene_results.tsv.gz"
        )
    )

    old <- old[

        is.finite(old$edgeR_pvalue),

    ]

    current <- Filter(

        function(z) {

            z$annotation[1] == annotation &&

            z$threshold[1] == 0
        },

        results
    )

    for (z in current) {

        m <- merge(

            old[

                ,

                c(

                    "gene_id",

                    "edgeR_log2FC",

                    "edgeR_FDR"
                )
            ],

            z[

                ,

                c(

                    "gene_id",

                    "log2FC",

                    "local_FDR"
                )
            ],

            by = "gene_id"
        )

        historical[[
            length(historical) + 1
        ]] <- data.frame(

            annotation = annotation,

            new_method = z$method[1],

            historical_tested =
                nrow(old),

            new_tested =
                nrow(z),

            shared_genes =
                nrow(m),

            effect_spearman =

                if (nrow(m) >= 3) {

                    cor(

                        m$edgeR_log2FC,

                        m$log2FC,

                        method = "spearman",

                        use = "complete.obs"
                    )

                } else NA_real_,

            median_absolute_effect_difference =

                median(

                    abs(

                        m$edgeR_log2FC -

                        m$log2FC
                    ),

                    na.rm = TRUE
                ),

            historical_discoveries =

                sum(

                    old$edgeR_FDR < .05,

                    na.rm = TRUE
                ),

            new_discoveries =

                sum(

                    z$local_FDR < .05,

                    na.rm = TRUE
                ),

            shared_directional_discoveries =

                sum(

                    m$edgeR_FDR < .05 &

                    m$local_FDR < .05 &

                    sign(m$edgeR_log2FC) ==

                    sign(m$log2FC),

                    na.rm = TRUE
                )
        )
    }

    # ----------------------------------------------
    # E. TMEM196 OMISSION AND FILTERING ANALYSIS
    # ----------------------------------------------

    if (annotation == "Myeloid") {

        stopifnot(

            target %in% rownames(d$counts),

            n_RA == 3,

            n_PsA == 5
        )

        expression <- data.frame(

            sample = colnames(d$counts),

            disease = d$group,

            count = as.numeric(

                d$counts[target, ]
            ),

            raw_CPM = as.numeric(

                1e6 *

                d$counts[target, ] /

                colSums(d$counts)
            )
        )

        write_table(

            expression,

            "TMEM196_sample_expression",

            local = TRUE
        )

        for (i in seq_along(d$group)) {

            selected <-

                seq_along(d$group) != i

            g <- droplevels(

                d$group[selected]
            )

            counts <- d$counts[

                ,

                selected,

                drop = FALSE
            ]

            design <- model.matrix(~g)

            yy <- edgeR::DGEList(

                counts,

                group = g
            )

            keep <- edgeR::filterByExpr(

                yy,

                design = design
            )

            names(keep) <- rownames(counts)

            retained <- isTRUE(keep[target])

            row <- data.frame(

                omission = i,

                omitted_group =
                    as.character(d$group[i]),

                remaining_RA =
                    sum(g == "RA"),

                remaining_PsA =
                    sum(g == "PsA"),

                retained_genes =
                    sum(keep),

                TMEM196_retained =
                    retained,

                status = if (retained) {

                    "PENDING"

                } else {

                    "FILTERED"
                },

                log2FC = NA_real_,

                pvalue = NA_real_,

                FDR = NA_real_
            )

            # Use the already numerically eligible
            # limma-voom framework for these refits.

            if (retained) {

                row <- tryCatch({

                    yy <- yy[

                        keep,

                        ,

                        keep.lib.sizes = FALSE
                    ]

                    yy <- edgeR::normLibSizes(

                        yy,

                        method = "TMM"
                    )

                    v <- limma::voom(

                        yy,

                        design,

                        plot = FALSE
                    )

                    fit <- limma::lmFit(

                        v,

                        design
                    )

                    fit <- limma::eBayes(

                        fit,

                        robust = TRUE
                    )

                    tab <- limma::topTable(

                        fit,

                        coef = "gRA",

                        number = Inf,

                        sort.by = "none"
                    )

                    stopifnot(

                        all(is.finite(tab$P.Value)),

                        all(tab$P.Value >= 0),

                        all(tab$P.Value <= 1),

                        target %in% rownames(tab)
                    )

                    q <- p.adjust(

                        tab$P.Value,

                        "BH"
                    )

                    row$status <- "ESTIMATED"

                    row$log2FC <-

                        tab[target, "logFC"]

                    row$pvalue <-

                        tab[target, "P.Value"]

                    row$FDR <-

                        q[match(

                            target,

                            rownames(tab)
                        )]

                    row

                }, error = function(e) {

                    row$status <- "FAILED"

                    message(

                        "Omission ", i,

                        ": ",

                        conditionMessage(e)
                    )

                    row
                })
            }

            omissions[[
                length(omissions) + 1
            ]] <- row

            print(row)
        }
    }

    rm(

        d,

        edge_fit,

        limma_fit,

        deseq_fit
    )

    invisible(gc())
}

# ==================================================
# 4. POOLED MULTIPLE TESTING — COMPLETE FAMILIES ONLY
# ==================================================

stopifnot(length(results) > 0)

all <- do.call(

    rbind,

    results
)

rownames(all) <- NULL

stopifnot(

    !anyDuplicated(

        all[

            ,

            c(

                "annotation",

                "method",

                "threshold",

                "gene_id"
            )
        ]
    )
)

all$pooled_FDR <- NA_real_

all$pooled_status <- "INCOMPLETE_FAMILY"

families <- split(

    seq_len(nrow(all)),

    interaction(

        all$method,

        all$threshold,

        drop = TRUE
    )
)

for (idx in families) {

    included <- unique(

        all$annotation[idx]
    )

    if (!setequal(

        included,

        annotations

    )) {

        cat(

            "POOLED FDR WITHHELD:",

            all$method[idx[1]],

            all$threshold[idx[1]],

            "| missing:",

            paste(

                setdiff(

                    annotations,

                    included
                ),

                collapse = ", "
            ),

            "\n"
        )

        next
    }

    available <- idx[

        is.finite(all$pvalue[idx])
    ]

    all$pooled_FDR[available] <- p.adjust(

        all$pvalue[available],

        method = "BH",

        n = length(idx)
    )

    all$pooled_status[idx] <-

        "COMPLETE_FAMILY"
}

write_table(

    all,

    "complete_valid_gene_results",

    local = TRUE
)

# ==================================================
# 5. SCIENTIFIC SUMMARY
# ==================================================

summary <- do.call(

    rbind,

    lapply(

        split(

            all,

            interaction(

                all$annotation,

                all$method,

                all$threshold,

                drop = TRUE
            )
        ),

        function(z) {

            complete <- all(

                z$pooled_status ==
                    "COMPLETE_FAMILY"
            )

            data.frame(

                annotation =
                    z$annotation[1],

                method =
                    z$method[1],

                threshold =
                    z$threshold[1],

                RA_samples =
                    z$RA_samples[1],

                PsA_samples =
                    z$PsA_samples[1],

                family_size =
                    nrow(z),

                available =
                    sum(is.finite(z$pvalue)),

                unavailable =
                    sum(is.na(z$pvalue)),

                local_discoveries =
                    sum(

                        z$local_FDR < .05,

                        na.rm = TRUE
                    ),

                pooled_status =
                    z$pooled_status[1],

                pooled_discoveries =

                    if (complete) {

                        sum(

                            z$pooled_FDR < .05,

                            na.rm = TRUE
                        )

                    } else NA_integer_
            )
        }
    )
)

write_table(

    summary,

    "formal_inference_summary"
)

print(summary)

if (length(historical)) {

    write_table(

        do.call(rbind, historical),

        "historical_model_comparison"
    )
}

gene <- all[

    all$gene_id == target &

    all$annotation == "Myeloid",

]

write_table(

    gene,

    "TMEM196_valid_method_evidence"
)

cat("\n===== TMEM196 EVIDENCE =====\n")

print(gene)

if (length(omissions)) {

    om <- do.call(

        rbind,

        omissions
    )

    stopifnot(nrow(om) == 8)

    write_table(

        om,

        "TMEM196_omission_details",

        local = TRUE
    )

    om_summary <- data.frame(

        method = "limma_voom",

        planned = nrow(om),

        filtered =
            sum(om$status == "FILTERED"),

        estimated =
            sum(om$status == "ESTIMATED"),

        failed =
            sum(om$status == "FAILED"),

        negative_effects =
            sum(om$log2FC < 0, na.rm = TRUE),

        complete_direction_stability =

            all(om$status == "ESTIMATED") &&

            all(om$log2FC < 0)
    )

    write_table(

        om_summary,

        "TMEM196_omission_summary"
    )

    print(om_summary)
}

# ==================================================
# 6. CROSS-METHOD AGREEMENT
# ==================================================

agreement <- list()

for (annotation in annotations) {

    for (threshold in thresholds) {

        z <- all[

            all$annotation == annotation &

            all$threshold == threshold,

        ]

        methods <- unique(z$method)

        if (length(methods) < 2) next

        pairs <- combn(

            methods,

            2,

            simplify = FALSE
        )

        for (pair in pairs) {

            a <- z[z$method == pair[1], ]
            b <- z[z$method == pair[2], ]

            m <- merge(

                a,

                b,

                by = "gene_id"
            )

            ok <- is.finite(

                m$local_FDR.x

            ) & is.finite(

                m$local_FDR.y
            )

            m <- m[ok, ]

            first <- m$local_FDR.x < .05
            second <- m$local_FDR.y < .05

            union_n <- sum(first | second)

            agreement[[
                length(agreement) + 1
            ]] <- data.frame(

                annotation = annotation,

                threshold = threshold,

                method_A = pair[1],

                method_B = pair[2],

                comparable_genes = nrow(m),

                shared_local_discoveries =

                    sum(first & second),

                shared_directional_discoveries =

                    sum(

                        first & second &

                        sign(m$log2FC.x) ==

                        sign(m$log2FC.y)
                    ),

                local_discovery_Jaccard =

                    if (union_n > 0) {

                        sum(first & second) /

                            union_n

                    } else NA_real_
            )
        }
    }
}

if (length(agreement)) {

    write_table(

        do.call(rbind, agreement),

        "cross_method_agreement"
    )
}

# ==================================================
# 7. SCIENTIFIC FIGURES
# ==================================================

theme_set(

    theme_classic(base_size = 12) +

    theme(

        plot.title = element_text(face = "bold"),

        legend.position = "bottom",

        strip.text = element_text(face = "bold"),

        plot.caption = element_text(

            hjust = 0,

            size = 9
        )
    )
)

save_plot <- function(

    p,

    name,

    width = 12,

    height = 6
) {

    for (ext in c("png", "pdf")) {

        ggsave(

            file.path(

                out,

                "figures",

                paste0(name, ".", ext)
            ),

            p,

            width = width,

            height = height,

            dpi = 400,

            bg = "white"
        )
    }
}

summary$framework <- ifelse(

    grepl("^edgeR", summary$method),

    "edgeR",

    ifelse(

        grepl("^limma", summary$method),

        "limma",

        "DESeq2"
    )
)

p <- ggplot(

    summary,

    aes(

        factor(threshold),

        local_discoveries,

        fill = framework
    )
) +

    geom_col(

        position = position_dodge(.8),

        width = .7
    ) +

    geom_text(

        aes(label = local_discoveries),

        position = position_dodge(.8),

        vjust = -.45,

        size = 3
    ) +

    facet_wrap(

        ~annotation,

        scales = "free_y"
    ) +

    scale_y_continuous(

        expand = expansion(

            mult = c(0, .25)
        )
    ) +

    labs(

        title = "Valid local minimum-effect inference",

        subtitle = "RA versus PsA biological-sample models",

        x = "Minimum absolute log2 fold change",

        y = "BH FDR discoveries",

        fill = "Framework",

        caption = paste(

            "Only numerically valid tests are shown.",

            "Absent bars are not zero discoveries."
        )
    )

save_plot(

    p,

    "F01_Local_minimum_effect_inference"
)

complete <- summary[

    summary$pooled_status ==
        "COMPLETE_FAMILY",

]

if (nrow(complete)) {

    p <- ggplot(

        complete,

        aes(

            factor(threshold),

            pooled_discoveries,

            fill = framework
        )
    ) +

        geom_col(

            position = position_dodge(.8),

            width = .7
        ) +

        geom_text(

            aes(label = pooled_discoveries),

            position = position_dodge(.8),

            vjust = -.45,

            size = 3
        ) +

        facet_wrap(

            ~annotation,

            scales = "free_y"
        ) +

        scale_y_continuous(

            expand = expansion(

                mult = c(0, .25)
            )
        ) +

        labs(

            title = "Pooled minimum-effect inference",

            subtitle = "Complete three-lineage testing families only",

            x = "Minimum absolute log2 fold change",

            y = "Pooled BH FDR discoveries",

            fill = "Framework",

            caption = paste(

                "Incomplete families excluded.",

                "Separate adjustment for each method and threshold."
            )
        )

    save_plot(

        p,

        "F02_Pooled_minimum_effect_inference"
    )
}

# Explicitly show failed configurations.

audit <- do.call(rbind, status)

audit$configuration <- paste(

    audit$method,

    audit$threshold,

    sep = " | "
)

p <- ggplot(

    audit,

    aes(

        annotation,

        configuration,

        fill = status
    )
) +

    geom_tile(

        colour = "white",

        linewidth = .8
    ) +

    geom_text(

        aes(

            label = ifelse(

                status == "PASS",

                "PASS",

                "FAILED"
            )
        ),

        size = 3
    ) +

    scale_fill_manual(

        values = c(

            PASS = "#B4DCCB",

            REJECTED_NUMERICAL = "#EAA9A5",

            EXECUTION_ERROR = "#E8D6A9",

            FIT_ERROR = "#D0D0D0"
        )
    ) +

    labs(

        title = "Real-data statistical execution audit",

        x = NULL,

        y = NULL,

        fill = "Status",

        caption = "Invalid numerical results are excluded from inference."
    )

save_plot(

    p,

    "F03_Statistical_execution_audit",

    10, 7
)

# ==================================================
# 8. COMPUTATIONAL PROVENANCE
# ==================================================

writeLines(

    capture.output(sessionInfo()),

    file.path(

        out,

        "provenance",

        "R_session_info.txt"
    )
)

cat("\n===== FINAL EXECUTION SUMMARY =====\n")

print(

    with(

        audit,

        table(method, status)
    )
)

cat(

    "\nSuccessful statistical configurations:",

    sum(audit$status == "PASS"),

    "\n"
)

cat(

    "Rejected or failed configurations:",

    sum(audit$status != "PASS"),

    "\n"
)

cat("\nFAULT-ISOLATED ANALYSIS FINISHED\n")
