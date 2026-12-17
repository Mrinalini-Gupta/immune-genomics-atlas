options(stringsAsFactors = FALSE, digits = 16)

run <- Sys.getenv("RUN")
out <- file.path(run, "results")
fig <- file.path(run, "figures")

x <- read.delim(
    file.path(out, "enrichment_test_inputs.tsv"),
    check.names = FALSE,
    quote = "", comment.char = ""
)

stopifnot(
    all(x$K >= 10 & x$K <= 500),
    all(x$k >= 0),
    all(x$k <= pmin(x$K, x$n)),
    all(x$K <= x$N),
    all(x$n <= x$N),
    all(x$N - x$K - x$n + x$k >= 0)
)

x$p_value <- phyper(
    x$k - 1,
    x$K,
    x$N - x$K,
    x$n,
    lower.tail = FALSE
)

# Correct jointly across both directions within each
# annotation tier and pathway database.
family <- interaction(x$tier, x$database, drop = TRUE)

x$FDR <- ave(
    x$p_value, family,
    FUN = function(p) p.adjust(p, method = "BH")
)

x$significant <- x$FDR < 0.05 &
    x$fold_enrichment > 1

stopifnot(
    all(is.finite(x$p_value)),
    all(x$p_value >= 0 & x$p_value <= 1),
    all(x$FDR >= 0 & x$FDR <= 1)
)

write_tsv <- function(d, name) {
    write.table(
        d, file.path(out, name),
        sep = "\t", quote = FALSE,
        row.names = FALSE, na = "NA"
    )
}

write_tsv(x, "all_enrichment_results.tsv")

sig <- x[x$significant, ]
write_tsv(sig, "significant_enrichment.tsv")

groups <- split(
    x,
    interaction(x$tier, x$database, x$direction, drop = TRUE)
)

summary <- do.call(rbind, lapply(groups, function(d) {
    data.frame(
        tier = d$tier[1],
        database = d$database[1],
        direction = d$direction[1],
        background = d$N[1],
        selected = d$n[1],
        pathways_tested = nrow(d),
        significant_pathways = sum(d$significant),
        minimum_FDR = min(d$FDR)
    )
}))

write_tsv(summary, "enrichment_summary.tsv")
print(summary)

# Check agreement between annotation tiers.
a <- x[x$tier == "strict", ]
b <- x[x$tier == "expanded", ]

compare <- merge(
    a, b,
    by = c("database", "direction", "term_id"),
    suffixes = c("_strict", "_expanded")
)

compare$significant_in_both <-
    compare$significant_strict &
    compare$significant_expanded

write_tsv(compare, "annotation_sensitivity.tsv")

# Produce a top-20 plot for each primary database/direction.
for (database in c("GO_BP", "Reactome")) {
    for (direction in c("higher", "lower")) {

        d <- subset(
            x, tier == "strict" &
            database == database, drop = FALSE
        )

        d <- x[
            x$tier == "strict" &
            x$database == database &
            x$direction == direction &
            x$significant, ]

        d <- head(d[order(d$FDR, -d$fold_enrichment), ], 20)

        name <- paste(database, direction, sep = "_")

        draw <- function() {

            if (!nrow(d)) {
                plot.new()
                title(paste(database, direction))
                text(0.5, 0.5, "No significant pathways")
                return(invisible(NULL))
            }

            labels <- paste(
                substr(d$term_name, 1, 62),
                d$term_id, sep = " | "
            )

            par(mar = c(5, 24, 4, 2))

            barplot(
                rev(-log10(pmax(d$FDR, 1e-300))),
                names.arg = rev(labels),
                horiz = TRUE, las = 1,
                cex.names = 0.65,
                col = if (direction == "higher")
                    "#C44E52" else "#427AA1",
                xlab = "-log10(BH FDR)",
                main = paste(database, "|", direction, "in RA")
            )
        }

        png(
            file.path(fig, paste0(name, ".png")),
            width = 2000, height = 1300, res = 150
        )
        draw()
        dev.off()

        pdf(
            file.path(fig, paste0(name, ".pdf")),
            width = 14, height = 9
        )
        draw()
        dev.off()

        write_tsv(d, paste0(name, "_top20.tsv"))
    }
}

cat("\nPASS: Hypergeometric testing completed.\n")
cat("PASS: Multiple testing correction completed.\n")
cat("PASS: Annotation sensitivity comparison completed.\n")
