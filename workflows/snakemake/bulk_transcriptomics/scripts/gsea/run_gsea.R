options(
    stringsAsFactors = FALSE,
    digits = 16,
    bitmapType = "cairo"
)

prefix <- normalizePath(Sys.getenv("PREFIX"))

.libPaths(
    file.path(prefix, "lib/R/library"),
    include.site = FALSE
)

library(fgsea)
library(data.table)
library(BiocParallel)

stopifnot(
    as.character(packageVersion("fgsea")) == "1.36.2",
    startsWith(
        normalizePath(find.package("fgsea")),
        paste0(prefix, "/")
    )
)

run <- Sys.getenv("RUN")
ora <- Sys.getenv("ORA")
out <- file.path(run, "results")
fig <- file.path(run, "figures")

write_tsv <- function(x, name) {
    write.table(
        x, file.path(out, name),
        sep = "\t", quote = FALSE,
        row.names = FALSE, na = "NA"
    )
}

writeLines(
    capture.output(sessionInfo()),
    file.path(run, "sessionInfo.txt")
)

ranks <- fread(
    file.path(run, "rank_inputs.tsv"),
    data.table = FALSE
)

ranks$strict <- tolower(
    as.character(ranks$strict)
) == "true"

members <- fread(
    file.path(ora, "results/pathway_memberships.tsv"),
    data.table = FALSE
)

coverage <- fread(
    file.path(ora, "results/background_coverage.tsv"),
    data.table = FALSE
)

previous <- fread(
    file.path(ora, "results/all_enrichment_results.tsv"),
    data.table = FALSE
)

stopifnot(
    nrow(ranks) == 15773,
    sum(ranks$strict) == 15621,
    !anyDuplicated(ranks$ensembl_gene_id)
)

summaries <- list()

for (method in c("edgeR", "voom")) {

    tiers <- if (method == "edgeR")
        c("strict", "expanded") else "strict"

    for (tier in tiers) {
        for (db in c("GO_BP", "Reactome")) {

            name <- paste(tier, db, method, sep = "_")

            cat("\n===== ANALYSIS:", name, "=====\n")

            genes <- if (tier == "strict")
                ranks[ranks$strict, ] else ranks

            m <- members[members$database == db, ]

            genes <- genes[
                genes$ensembl_gene_id %in% m$ensembl_gene_id,
            ]

            expected <- unique(
                coverage$database_background_N[
                    coverage$tier == tier &
                    coverage$database == db
                ]
            )

            stopifnot(
                length(expected) == 1,
                nrow(genes) == expected
            )

            score <- genes[[paste0(method, "_rank")]]

            stopifnot(all(is.finite(score)))

            i <- order(
                -score,
                genes$ensembl_gene_id,
                method = "radix"
            )

            genes <- genes[i, ]
            score <- score[i]

            stats <- setNames(
                score, genes$ensembl_gene_id
            )

            stopifnot(
                any(stats > 0),
                any(stats < 0),
                !anyDuplicated(names(stats))
            )

            pathways <- lapply(
                split(m$ensembl_gene_id, m$term_id),
                function(x) intersect(unique(x), names(stats))
            )

            sizes <- lengths(pathways)

            pathways <- pathways[
                sizes >= 10 & sizes <= 500
            ]

            stopifnot(length(pathways) > 100)

            cat("Ranked genes:", length(stats), "\n")
            cat("Pathways:", length(pathways), "\n")

            # Obtain the exact weights and ordering used
            # by the installed fgsea implementation.
            prepare <- getFromNamespace(
                "preparePathwaysAndStats", "fgsea"
            )

            prepared <- prepare(
                pathways = pathways,
                stats = stats,
                minSize = 10,
                maxSize = 500,
                gseaParam = 1,
                scoreType = "std"
            )

            internal <- prepared$stats

            stopifnot(
                setequal(names(internal), names(stats)),
                all(is.finite(internal)),
                all(internal >= 0)
            )

            write_tsv(
                data.frame(
                    gene_id = names(internal),
                    statistic = as.numeric(
                        stats[names(internal)]
                    ),
                    fgsea_weight = as.numeric(internal)
                ),
                paste0(name, "_ranks.tsv")
            )

            set.seed(20261216)

            res <- as.data.frame(
                fgseaMultilevel(
                    pathways = pathways,
                    stats = stats,
                    minSize = 10,
                    maxSize = 500,
                    eps = 1e-20,
                    gseaParam = 1,
                    scoreType = "std",
                    nPermSimple = 1000,
                    BPPARAM = SerialParam()
                )
            )

            stopifnot(
                setequal(res$pathway, names(pathways)),
                !anyDuplicated(res$pathway)
            )

            res$tier <- tier
            res$database <- db
            res$method <- method

            res$term_name <- m$term_name[
                match(res$pathway, m$term_id)
            ]

            res$FDR <- p.adjust(
                res$pval, "BH", n = nrow(res)
            )

            res$direction <- ifelse(
                res$NES > 0, "higher", "lower"
            )

            res$significant <-
                !is.na(res$FDR) &
                res$FDR < 0.05 &
                is.finite(res$NES)

            res$leading_edge_count <- lengths(
                res$leadingEdge
            )

            for (j in seq_len(nrow(res))) {
                stopifnot(
                    all(
                        res$leadingEdge[[j]] %in%
                        pathways[[res$pathway[j]]]
                    ),
                    res$size[j] ==
                        length(pathways[[res$pathway[j]]])
                )
            }

            res$leadingEdge <- vapply(
                res$leadingEdge,
                paste,
                collapse = ";",
                FUN.VALUE = character(1)
            )

            old <- previous[
                previous$tier == tier &
                previous$database == db,
            ]

            j <- match(
                paste(res$pathway, res$direction),
                paste(old$term_id, old$direction)
            )

            res$ORA_FDR <- old$FDR[j]

            res$ORA_GSEA_agreement <-
                res$significant &
                !is.na(res$ORA_FDR) &
                res$ORA_FDR < 0.05 &
                old$fold_enrichment[j] > 1

            res$ORA_GSEA_agreement[
                is.na(res$ORA_GSEA_agreement)
            ] <- FALSE

            res <- res[order(res$FDR, res$pathway), ]

            write_tsv(
                res, paste0(name, "_results.tsv")
            )

            write_tsv(
                res[res$significant, ],
                paste0(name, "_significant.tsv")
            )

            summaries[[name]] <- data.frame(
                analysis = name,
                tier = tier,
                database = db,
                method = method,
                ranked_genes = length(stats),
                tied_statistics = sum(duplicated(stats)),
                pathways_tested = nrow(res),
                unavailable_pvalues = sum(is.na(res$pval)),
                significant_higher = sum(
                    res$significant &
                    res$NES > 0, na.rm = TRUE
                ),
                significant_lower = sum(
                    res$significant &
                    res$NES < 0, na.rm = TRUE
                ),
                ORA_GSEA_agreement = sum(
                    res$ORA_GSEA_agreement
                )
            )

            print(summaries[[name]])

            if (method == "edgeR" && tier == "strict") {

                up <- head(
                    res[res$significant & res$NES > 0, ], 10
                )

                down <- head(
                    res[res$significant & res$NES < 0, ], 10
                )

                top <- rbind(up, down)

                write_tsv(
                    top, paste0(db, "_top_directional.tsv")
                )

                draw <- function() {

                    if (!nrow(top)) {
                        plot.new()
                        title("No significant pathways")
                        return(invisible(NULL))
                    }

                    d <- top[order(top$NES), ]

                    par(mar = c(5, 24, 4, 2))

                    barplot(
                        d$NES,
                        names.arg = substr(d$term_name, 1, 65),
                        horiz = TRUE,
                        las = 1,
                        cex.names = 0.65,
                        col = ifelse(
                            d$NES > 0,
                            "#C44E52", "#427AA1"
                        ),
                        xlab = "Normalised enrichment score",
                        main = paste(db, "| Ranked GSEA")
                    )

                    abline(v = 0)
                }

                png(
                    file.path(fig, paste0(db, "_GSEA.png")),
                    width = 2000, height = 1400, res = 150
                )

                draw()
                dev.off()

                pdf(
                    file.path(fig, paste0(db, "_GSEA.pdf")),
                    width = 14, height = 10
                )

                draw()
                dev.off()

                for (direction in c("higher", "lower")) {

                    d <- res[
                        res$significant &
                        res$direction == direction,
                    ]

                    if (!nrow(d)) next

                    term <- d$pathway[1]

                    png(
                        file.path(
                            fig,
                            paste0(
                                db, "_", direction,
                                "_running_score.png"
                            )
                        ),
                        width = 1500,
                        height = 1000,
                        res = 150
                    )

                    print(
                        plotEnrichment(
                            pathways[[term]], stats
                        ) +
                        ggplot2::ggtitle(d$term_name[1])
                    )

                    dev.off()
                }
            }

            write_tsv(
                do.call(rbind, summaries),
                "GSEA_summary.tsv"
            )

            cat("PASS:", name, "\n")

            invisible(gc())
        }
    }
}

stopifnot(length(summaries) == 6)

cat("\nPASS: All six GSEA analyses completed.\n")
