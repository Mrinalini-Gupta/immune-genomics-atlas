# GWAS diagnostic plots using base R.
# All QQ ranks and inflation calculations use the full SNP set.

out <- Sys.getenv("IGA_OUTPUT")

stopifnot(dir.exists(out))

coverage <- read.delim(
    file.path(out, "chromosome_coverage.tsv")
)

points <- read.delim(
    file.path(out, "manhattan_points.tsv")
)

n <- sum(coverage$n)

stopifnot(
    n == 11840928,
    identical(coverage$chromosome, 1:22),
    nrow(points) == sum(coverage$plot_points)
)

con <- file(
    file.path(out, "all_logp.bin"),
    "rb"
)

logp <- readBin(
    con,
    what = "double",
    n = n,
    size = 8,
    endian = "little"
)

close(con)

stopifnot(
    length(logp) == n,
    all(is.finite(logp)),
    all(logp >= 0)
)

cat("PASS: All", n, "SNP statistics loaded.\n")

threshold <- -log10(5e-8)

palette <- rep(
    c("#174A7E", "#3CA6A0"),
    11
)

open_plot <- function(filename) {

    png(
        file.path(out, filename),
        width = 2400,
        height = 1500,
        res = 200,
        bg = "white"
    )

    par(
        mar = c(5, 5, 4, 2),
        las = 1,
        cex.axis = 0.85
    )
}

manhattan <- function(filename, upper, subtitle) {

    open_plot(filename)

    plot(
        points$genome_position,
        points$negative_log10_p,
        col = adjustcolor(
            palette[points$chromosome],
            alpha.f = 0.65
        ),
        pch = 16,
        cex = 0.32,
        xaxt = "n",
        xlab = "Chromosome",
        ylab = expression(-log[10](italic(p))),
        ylim = c(0, upper),
        main = "Rheumatoid arthritis | European GWAS",
        sub = subtitle
    )

    axis(
        1,
        at = coverage$midpoint,
        labels = coverage$chromosome
    )

    abline(
        h = threshold,
        col = "#C0392B",
        lty = 2,
        lwd = 1.5
    )

    legend(
        "topright",
        legend = "Genome-wide reference threshold",
        col = "#C0392B",
        lty = 2,
        bty = "n",
        cex = 0.8
    )

    dev.off()
}

manhattan(
    "manhattan_full.png",
    max(logp) * 1.04,
    "GRCh37 | SNP pilot | All threshold-crossing points + 1% background"
)

manhattan(
    "manhattan_zoom.png",
    30,
    "Zoom: y-axis 0-30; stronger signals may lie outside this view"
)

cat("PASS: Manhattan plots generated.\n")

# Compute the QQ curve using all observations.
# Display selected ranks only to reduce rendering load.

ordered <- sort(
    logp,
    decreasing = TRUE,
    method = "radix"
)

ranks <- sort(unique(as.integer(c(
    1:min(10000, n),
    round(exp(seq(log(1), log(n), length.out = 15000))),
    round(seq(1, n, length.out = 15000)),
    n
))))

expected <- -log10(
    (ranks - 0.5) / n
)

observed <- ordered[ranks]

stopifnot(
    length(expected) == length(observed),
    all(is.finite(observed))
)

# Genomic inflation from the median of the
# implied chi-squared test statistics.
# log.p avoids underflow in extreme tails.

middle <- if (n %% 2 == 0) {
    c(n / 2, n / 2 + 1)
} else {
    (n + 1) / 2
}

median_chisq <- median(
    qchisq(
        -ordered[middle] * log(10),
        df = 1,
        lower.tail = FALSE,
        log.p = TRUE
    )
)

lambda_gc <- median_chisq / qchisq(
    0.5,
    df = 1
)

stopifnot(
    is.finite(lambda_gc),
    lambda_gc > 0
)

qq_plot <- function(filename, upper, subtitle) {

    open_plot(filename)

    plot(
        expected,
        observed,
        pch = 16,
        cex = 0.55,
        col = "#174A7E",
        xlab = expression(Expected~~-log[10](italic(p))),
        ylab = expression(Observed~~-log[10](italic(p))),
        ylim = c(0, upper),
        main = "GWAS quantile-quantile diagnostic",
        sub = subtitle
    )

    abline(
        a = 0,
        b = 1,
        col = "#C0392B",
        lty = 2,
        lwd = 1.5
    )

    legend(
        "topleft",
        legend = sprintf(
            "Genomic inflation factor: %.4f",
            lambda_gc
        ),
        bty = "n"
    )

    dev.off()
}

qq_plot(
    "qq_full.png",
    max(observed) * 1.04,
    "Full SNP distribution | Selected exact-rank display"
)

qq_plot(
    "qq_zoom.png",
    15,
    "Zoom: y-axis 0-15; stronger signals may lie outside this view"
)

cat("PASS: QQ plots generated.\n")

open_plot("chromosome_coverage.png")

barplot(
    coverage$n / 1e6,
    names.arg = coverage$chromosome,
    col = palette,
    border = NA,
    xlab = "Autosome",
    ylab = "Retained SNPs (millions)",
    main = "Genome-wide SNP coverage"
)

dev.off()

cat("PASS: Chromosome coverage plot generated.\n")

summary <- data.frame(
    total_snps = n,
    manhattan_displayed_points = nrow(points),
    qq_displayed_ranks = length(ranks),
    median_chisq = median_chisq,
    lambda_gc = lambda_gc,
    maximum_negative_log10_p = max(logp)
)

write.table(
    summary,
    file.path(out, "diagnostic_statistics.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

write.table(
    data.frame(
        rank = ranks,
        expected_logp = expected,
        observed_logp = observed
    ),
    file.path(out, "qq_coordinates.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

capture.output(
    sessionInfo(),
    file = file.path(out, "R_session_info.txt")
)

print(summary)

cat("\nPASS: GWAS diagnostic visualisation complete.\n")
