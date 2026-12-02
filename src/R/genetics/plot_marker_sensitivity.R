out <- Sys.getenv("IGA_OUTPUT")

x <- read.delim(
    file.path(out, "king_marker_comparison.tsv")
)

methods <- c(
    "LD_pruned",
    "random_common",
    "all_common"
)

colours <- c(
    "#174A7E",
    "#159D89",
    "#D97706"
)

stopifnot(nrow(x) == 126253)

png(
    file.path(out, "king_marker_distributions.png"),
    width = 2400,
    height = 1500,
    res = 200
)

par(mar = c(5, 5, 4, 2), las = 1)

densities <- lapply(methods, function(m) {
    density(x[[m]], bw = 0.005)
})

ymax <- max(vapply(
    densities,
    function(d) max(d$y),
    numeric(1)
))

xmin <- min(x[, methods])
xmax <- max(x[, methods])

plot(
    densities[[1]],
    xlim = c(xmin, xmax),
    ylim = c(0, ymax * 1.05),
    col = colours[1],
    lwd = 3,
    main = "KING kinship | Marker selection sensitivity",
    xlab = "Estimated kinship coefficient",
    ylab = "Density"
)

for (i in 2:3) {

    lines(
        densities[[i]],
        col = colours[i],
        lwd = 3
    )
}

abline(v = 0, col = "grey40", lty = 2)

abline(v = 0.0884, col = "#B91C1C", lty = 2)

legend(
    "topleft",
    legend = c(
        "LD-pruned: 17,537 SNPs",
        "Random: 17,537 SNPs",
        "All common: 461,074 SNPs",
        "Screening threshold: 0.0884"
    ),
    col = c(colours, "#B91C1C"),
    lwd = c(3, 3, 3, 1),
    lty = c(1, 1, 1, 2),
    bty = "n"
)

dev.off()

h <- read.delim(
    file.path(out, "heterozygosity_comparison.tsv")
)

pops <- c("CEU", "FIN", "GBR", "IBS", "TSI")

matrix_het <- rbind(
    sapply(pops, function(p) {
        h$observed_expected_het_ratio[
            h$population == p &
            h$marker_set == "LD_pruned"
        ]
    }),
    sapply(pops, function(p) {
        h$observed_expected_het_ratio[
            h$population == p &
            h$marker_set == "random_common"
        ]
    })
)

png(
    file.path(out, "heterozygosity_sensitivity.png"),
    width = 2400,
    height = 1500,
    res = 200
)

par(mar = c(5, 5, 4, 2), las = 1)

barplot(
    matrix_het,
    beside = TRUE,
    names.arg = pops,
    col = colours[1:2],
    border = NA,
    ylim = c(0, max(1, matrix_het) * 1.18),
    main = "Observed / expected heterozygosity",
    ylab = "Heterozygosity ratio",
    xlab = "European reference population"
)

abline(h = 1, col = "#B91C1C", lty = 2, lwd = 2)

legend(
    "topleft",
    legend = c("LD-pruned", "Random common"),
    fill = colours[1:2],
    bty = "n"
)

dev.off()

cat("PASS: Both diagnostic figures generated.\n")
