options(stringsAsFactors = FALSE, digits = 16)

root <- Sys.getenv("ROOT")
run <- Sys.getenv("RUN")
primary <- Sys.getenv("PRIMARY")

out <- file.path(run, "results")
fig <- file.path(run, "figures")

setwd(file.path(root, "environments/r"))
source("renv/activate.R")

library(edgeR)

read_tsv <- function(name) {
    read.delim(
        file.path(out, name),
        check.names = FALSE,
        quote = "", comment.char = ""
    )
}

write_tsv <- function(x, name) {
    write.table(
        x, file.path(out, name),
        sep = "\t", quote = FALSE,
        row.names = FALSE, na = "NA"
    )
}

save_figure <- function(name, draw,
                        width = 12, height = 9) {

    png(
        file.path(fig, paste0(name, ".png")),
        width = width, height = height,
        units = "in", res = 300
    )

    draw()
    dev.off()

    pdf(
        file.path(fig, paste0(name, ".pdf")),
        width = width, height = height
    )

    draw()
    dev.off()
}

pathways <- read_tsv("all_pathway_evidence.tsv")
supported <- read_tsv("ORA_GSEA_supported_pathways.tsv")

supported$edgeR_NES <- as.numeric(supported$edgeR_NES)

for (db in c("GO_BP", "Reactome")) {

    d <- pathways[pathways$database == db, ]

    x <- as.numeric(d$edgeR_NES)
    y <- as.numeric(d$voom_NES)

    keep <- is.finite(x) & is.finite(y)

    stopifnot(sum(keep) > 100)

    colour <- ifelse(
        tolower(d$ORA_supported) == "true",
        "#287A70", "#B6BDC5"
    )

    save_figure(
        paste0(db, "_method_concordance"),
        function() {

            par(mar = c(5, 5, 4, 2))

            limits <- range(c(x[keep], y[keep]))

            plot(
                x[keep], y[keep],
                xlim = limits, ylim = limits,
                asp = 1,
                pch = 16, cex = 0.65,
                col = adjustcolor(
                    colour[keep], alpha.f = 0.65
                ),
                xlab = "edgeR normalised enrichment score",
                ylab = "limma-voom normalised enrichment score",
                main = sprintf(
                    "%s: GSEA concordance (r = %.3f)",
                    db, cor(x[keep], y[keep])
                )
            )

            abline(0, 1, lty = 2, col = "#555555")
            abline(h = 0, v = 0, col = "#DDDDDD")

            legend(
                "topleft",
                legend = c(
                    "ORA-supported robust pathway",
                    "Other tested pathway"
                ),
                col = c("#287A70", "#B6BDC5"),
                pch = 16, bty = "n"
            )
        }
    )

    a <- supported[supported$database == db, ]

    up <- a[a$direction == "higher", ]
    down <- a[a$direction == "lower", ]

    up <- head(up[order(up$edgeR_FDR, up$term_id), ], 10)

    down <- head(
        down[order(down$edgeR_FDR, down$term_id), ], 10
    )

    top <- rbind(up, down)
    top <- top[order(top$edgeR_NES), ]

    save_figure(
        paste0(db, "_robust_pathways"),
        function() {

            if (!nrow(top)) {
                plot.new()
                title("No pathways meet all evidence criteria")
                return(invisible(NULL))
            }

            par(mar = c(5, 25, 4, 2))

            labels <- paste0(
                substr(top$term_name, 1, 60),
                " | ", top$term_id
            )

            barplot(
                top$edgeR_NES,
                names.arg = labels,
                horiz = TRUE, las = 1,
                cex.names = 0.65,
                border = NA,
                col = ifelse(
                    top$edgeR_NES > 0,
                    "#C44E52", "#427AA1"
                ),
                xlab = "Normalised enrichment score",
                main = paste(db, "robust pathway evidence")
            )

            abline(v = 0, col = "#555555")
        },
        width = 14, height = 9
    )
}

cat("\n===== 5. CREATE EXPRESSION HEATMAP =====\n")

obj <- readRDS(
    file.path(primary, "results/primary_model_inputs.rds")
)

y <- obj$dge
metadata <- obj$metadata

selected <- read_tsv("heatmap_selected_genes.tsv")

stopifnot(
    identical(dim(y$counts), c(20177L, 165L)),
    identical(colnames(y), metadata$geo_accession),
    !anyDuplicated(selected$feature_id),
    nrow(selected) <= 30,
    all(selected$feature_id %in% rownames(y))
)

effective <- y$samples$lib.size *
    y$samples$norm.factors

stopifnot(
    all(is.finite(effective)),
    all(effective > 0)
)

# Preserve the primary TMM library sizes.
logcpm <- log2(
    sweep(y$counts + 0.5, 2, effective + 1, "/") * 1e6
)

mat <- logcpm[selected$feature_id, , drop = FALSE]

stopifnot(all(is.finite(mat)))

z <- t(scale(t(mat)))

stopifnot(all(is.finite(z)))

stopifnot(
    max(abs(rowMeans(z))) < 1e-10,
    max(abs(apply(z, 1, sd) - 1)) < 1e-10
)

ord <- order(metadata$case, metadata$geo_accession)

z <- z[, ord, drop = FALSE]
groups <- metadata$case[ord]

stopifnot(
    sum(groups == 0) == 25,
    sum(groups == 1) == 140
)

write_tsv(
    data.frame(feature_id = rownames(mat),
               mat, check.names = FALSE),
    "selected_gene_logCPM.tsv"
)

write_tsv(
    data.frame(feature_id = rownames(z),
               z, check.names = FALSE),
    "selected_gene_zscores.tsv"
)

# Display clipping only; underlying values remain unchanged.
display <- z
display[] <- pmax(-2.5, pmin(2.5, z))

stopifnot(
    is.matrix(display),
    identical(dim(display), dim(z)),
    identical(dimnames(display), dimnames(z)),
    all(is.finite(display)),
    all(display >= -2.5 & display <= 2.5),
    nrow(display) == 30L,
    ncol(display) == 165L
)

cat("PASS: Heatmap display matrix dimensions preserved.\\n")
print(dim(display))


palette <- colorRampPalette(
    c("#286090", "#F7F7F7", "#B53643")
)(100)

labels <- paste0(
    selected$gene_name,
    " [", selected$direction, "]"
)

save_figure(
    "leading_edge_expression_heatmap",
    function() {

        layout(
            matrix(c(1, 2, 3), ncol = 1),
            heights = c(1.2, 10, 1.5)
        )

        par(mar = c(0, 12, 3, 2))

        plot.new()

        plot.window(
            xlim = c(0.5, 165.5),
            ylim = c(0, 1),
            xaxs = "i", yaxs = "i"
        )

        rect(
            seq_len(165) - 0.5, 0,
            seq_len(165) + 0.5, 1,
            col = ifelse(
                groups == 0, "#427AA1", "#C44E52"
            ),
            border = NA
        )

        text(13, 0.5, "Healthy (25)", col = "white")
        text(95.5, 0.5, "RA (140)", col = "white")

        title("GSE89408 | Leading-edge expression signature")

        par(mar = c(1, 12, 0.5, 2))

        image(
            seq_len(ncol(display)),
            seq_len(nrow(display)),
            t(display[nrow(display):1, , drop = FALSE]),
            col = palette,
            breaks = seq(-2.5, 2.5, length.out = 101),
            axes = FALSE,
            xlab = "", ylab = "",
            xaxs = "i", yaxs = "i"
        )

        axis(
            2, at = seq_len(nrow(display)),
            labels = rev(labels),
            las = 1, tick = FALSE, cex.axis = 0.65
        )

        abline(v = 25.5, col = "black", lwd = 1.5)

        par(mar = c(3, 12, 0, 2))

        image(
            seq(-2.5, 2.5, length.out = 100),
            c(0, 1),
            matrix(
                rep(seq(-2.5, 2.5,
                        length.out = 100), 2),
                nrow = 100
            ),
            col = palette,
            axes = FALSE,
            xlab = "", ylab = ""
        )

        axis(1, at = c(-2.5, 0, 2.5))
        mtext("Within-gene expression z-score", 1, line = 2)
    },
    width = 14, height = 11
)

writeLines(
    capture.output(sessionInfo()),
    file.path(run, "sessionInfo.txt")
)

cat("PASS: Five PNG and five PDF figures generated.\n")
cat("PASS: Heatmap row scaling independently verified.\n")
cat("PASS: Original sample identities preserved.\n")
