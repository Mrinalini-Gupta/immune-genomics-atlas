# Compare genome-wide and MHC-excluded QQ diagnostics.

out <- Sys.getenv("IGA_OUTPUT")
vis <- Sys.getenv("IGA_VIS")

read_logp <- function(path) {

    bytes <- file.info(path)$size

    stopifnot(bytes > 0, bytes %% 8 == 0)

    con <- file(path, "rb")

    on.exit(close(con))

    values <- readBin(
        con,
        what = "double",
        n = bytes / 8,
        size = 8,
        endian = "little"
    )

    stopifnot(
        length(values) == bytes / 8,
        all(is.finite(values)),
        all(values >= 0)
    )

    values
}

prepare_qq <- function(values) {

    n <- length(values)

    ordered <- sort(
        values,
        decreasing = TRUE,
        method = "radix"
    )

    ranks <- sort(unique(as.integer(c(
        1:min(n, 5000),
        round(exp(seq(
            0, log(n),
            length.out = 15000
        ))),
        round(seq(
            1, n,
            length.out = 10000
        )),
        n
    ))))

    middle <- if (n %% 2 == 0) {
        c(n / 2, n / 2 + 1)
    } else {
        (n + 1) / 2
    }

    median_chisq <- median(qchisq(
        -ordered[middle] * log(10),
        df = 1,
        lower.tail = FALSE,
        log.p = TRUE
    ))

    list(
        n = n,
        lambda = median_chisq / qchisq(0.5, 1),
        maximum = max(values),
        coordinates = data.frame(
            expected = -log10((ranks - 0.5) / n),
            observed = ordered[ranks]
        )
    )
}

all_snps <- prepare_qq(read_logp(
    file.path(vis, "all_logp.bin")
))

stopifnot(all_snps$n == 11840928)

non_mhc <- prepare_qq(read_logp(
    file.path(out, "non_mhc_logp.bin")
))

stopifnot(non_mhc$n < all_snps$n)

previous <- read.delim(
    file.path(vis, "diagnostic_statistics.tsv")
)

stopifnot(abs(
    all_snps$lambda - previous$lambda_gc
) < 1e-10)

draw_comparison <- function(filename, upper) {

    png(
        file.path(out, filename),
        width = 2400,
        height = 1600,
        res = 200,
        bg = "white"
    )

    par(
        mar = c(5, 5, 4, 2),
        las = 1
    )

    plot(
        all_snps$coordinates$expected,
        all_snps$coordinates$observed,
        type = "l",
        lwd = 2,
        col = "#174A7E",
        xlab = expression(Expected~~-log[10](italic(p))),
        ylab = expression(Observed~~-log[10](italic(p))),
        ylim = c(0, upper),
        main = "RA GWAS | MHC sensitivity analysis",
        sub = "GRCh37 | MHC exclusion: chr6, 25-35 Mb"
    )

    lines(
        non_mhc$coordinates$expected,
        non_mhc$coordinates$observed,
        col = "#159D89",
        lwd = 2
    )

    abline(
        a = 0, b = 1,
        col = "#C0392B",
        lty = 2
    )

    legend(
        "topleft",
        legend = c(
            sprintf(
                "All SNPs: lambda = %.4f",
                all_snps$lambda
            ),
            sprintf(
                "Without MHC: lambda = %.4f",
                non_mhc$lambda
            ),
            "Null expectation"
        ),
        col = c("#174A7E", "#159D89", "#C0392B"),
        lty = c(1, 1, 2),
        lwd = 2,
        bty = "n",
        cex = 0.85
    )

    dev.off()
}

draw_comparison(
    "qq_mhc_comparison_full.png",
    all_snps$maximum * 1.04
)

draw_comparison(
    "qq_mhc_comparison_zoom.png",
    15
)

summary <- data.frame(
    subset = c("all_snps", "non_mhc"),
    n = c(all_snps$n, non_mhc$n),
    lambda_gc = c(
        all_snps$lambda,
        non_mhc$lambda
    ),
    maximum_negative_log10_p = c(
        all_snps$maximum,
        non_mhc$maximum
    )
)

write.table(
    summary,
    file.path(out, "mhc_sensitivity_statistics.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

print(summary)

capture.output(
    sessionInfo(),
    file = file.path(out, "R_session_info.txt")
)

cat("PASS: MHC sensitivity analysis completed.\n")
