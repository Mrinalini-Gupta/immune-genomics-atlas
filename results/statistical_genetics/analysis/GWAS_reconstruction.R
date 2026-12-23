
options(digits = 17, warn = 1)

.libPaths(
    c(Sys.getenv("IGA_R_LIBRARY"), .Library),
    include.site = FALSE
)

library(ggplot2)

out <- Sys.getenv("OUT")

read_table <- function(path) {

    read.delim(
        path,
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
}

write_table <- function(x, name, local = FALSE) {

    write.table(
        x,
        file.path(
            out,
            if (local) "local" else "tables",
            paste0(name, ".tsv")
        ),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE,
        na = "NA"
    )
}

save_plot <- function(p, name, w = 12, h = 6) {

    for (ext in c("png", "pdf")) {

        ggsave(
            file.path(
                out,
                "figures",
                paste0(name, ".", ext)
            ),
            p,
            width = w,
            height = h,
            dpi = 400,
            bg = "white"
        )
    }
}

theme_set(
    theme_classic(base_size = 12) +
    theme(
        plot.title = element_text(face = "bold"),
        plot.subtitle = element_text(
            size = 10,
            colour = "#555555"
        ),
        plot.caption = element_text(
            hjust = 0,
            size = 9
        ),
        legend.position = "bottom"
    )
)

g <- read_table(
    file.path(
        out,
        "local/GWAS_numeric_input.tsv.gz"
    )
)

stopifnot(
    nrow(g) > 0,
    all(g$chromosome %in% 1:22),
    all(g$position > 0),
    !anyDuplicated(g$source_row)
)

# Stable log-tail calculation.
# Never calculate p first and take its logarithm.

g$wald_neglog10p <- NA_real_

ok <- is.finite(g$wald_Z)

g$wald_neglog10p[ok] <-

    -(log(2) +
      pnorm(
          -abs(g$wald_Z[ok]),
          log.p = TRUE
      )) / log(10)

stopifnot(
    all(
        is.na(g$wald_neglog10p) |
        (
            is.finite(g$wald_neglog10p) &
            g$wald_neglog10p >= 0
        )
    )
)

# Use the reported p-value and beta/SE reconstruction
# as distinct sources of evidence.

g$comparable <-

    is.finite(g$reported_neglog10p) &
    is.finite(g$wald_neglog10p)

g$absolute_logp_difference <- NA_real_

g$absolute_logp_difference[g$comparable] <-

    abs(
        g$reported_neglog10p[g$comparable] -
        g$wald_neglog10p[g$comparable]
    )

safe_max <- function(x) {

    x <- x[is.finite(x)]

    if (length(x)) max(x) else NA_real_
}

safe_median <- function(x) {

    x <- x[is.finite(x)]

    if (length(x)) median(x) else NA_real_
}

representation <- data.frame(

    eligible_autosomal_records = nrow(g),

    reported_logp_available =
        sum(is.finite(g$reported_neglog10p)),

    reconstructed_Wald_available =
        sum(is.finite(g$wald_neglog10p)),

    jointly_comparable = sum(g$comparable),

    maximum_reported_neglog10p =
        safe_max(g$reported_neglog10p),

    maximum_reconstructed_neglog10p =
        safe_max(g$wald_neglog10p),

    median_absolute_logp_difference =
        safe_median(g$absolute_logp_difference),

    maximum_absolute_logp_difference =
        safe_max(g$absolute_logp_difference),

    difference_above_0_1 =
        sum(
            g$absolute_logp_difference > .1,
            na.rm = TRUE
        ),

    difference_above_1 =
        sum(
            g$absolute_logp_difference > 1,
            na.rm = TRUE
        )
)

write_table(
    representation,
    "GWAS_probability_reconstruction_summary"
)

print(representation)

# ==================================================
# 1. GENOMIC INFLATION FROM REPORTED LOG-P
# ==================================================

# qchisq accepts log probabilities and therefore
# does not require underflow-prone raw p-values.

g$reported_chisq <- NA_real_

eligible <- is.finite(
    g$reported_neglog10p
)

g$reported_chisq[eligible] <- qchisq(
    -g$reported_neglog10p[eligible] * log(10),
    df = 1,
    lower.tail = FALSE,
    log.p = TRUE
)

g$wald_chisq <- g$wald_Z^2

lambda <- function(x) {

    x <- x[is.finite(x) & x >= 0]

    if (!length(x)) return(NA_real_)

    median(x) / qchisq(.5, df = 1)
}

subsets <- list(

    "All autosomal records" =
        rep(TRUE, nrow(g)),

    "MHC 25-35 Mb excluded" =
        g$MHC_25_35Mb == 0,

    "MHC 25-34 Mb excluded" =
        g$MHC_25_34Mb == 0
)

summary <- do.call(

    rbind,

    lapply(

        names(subsets),

        function(name) {

            z <- g[subsets[[name]], ]

            data.frame(

                scenario = name,

                coordinate_eligible = nrow(z),

                reported_available = sum(
                    is.finite(z$reported_neglog10p)
                ),

                reported_unavailable = sum(
                    !is.finite(z$reported_neglog10p)
                ),

                Wald_available = sum(
                    is.finite(z$wald_neglog10p)
                ),

                lambda_reported =
                    lambda(z$reported_chisq),

                lambda_Wald =
                    lambda(z$wald_chisq),

                maximum_reported_logp =
                    safe_max(z$reported_neglog10p),

                maximum_Wald_logp =
                    safe_max(z$wald_neglog10p),

                reported_genomewide_significant =
                    sum(
                        z$reported_neglog10p >=
                        -log10(5e-8),
                        na.rm = TRUE
                    ),

                Wald_genomewide_significant =
                    sum(
                        z$wald_neglog10p >=
                        -log10(5e-8),
                        na.rm = TRUE
                    )
            )
        }
    )
)

write_table(
    summary,
    "GWAS_MHC_sensitivity_summary"
)

print(summary)

# ==================================================
# 2. EXTREME ASSOCIATION PROVENANCE
# ==================================================

top_reported <- g[
    order(
        -g$reported_neglog10p,
        na.last = NA
    ),
]

top_wald <- g[
    order(
        -g$wald_neglog10p,
        na.last = NA
    ),
]

top_reported <- head(top_reported, 20)
top_wald <- head(top_wald, 20)

keep <- c(
    "source_row",
    "variant_id",
    "chromosome",
    "position",
    "beta",
    "SE",
    "reported_neglog10p",
    "wald_neglog10p",
    "absolute_logp_difference",
    "MHC_25_35Mb",
    "MHC_25_34Mb"
)

write_table(
    top_reported[, keep],
    "GWAS_top_reported_associations",
    local = TRUE
)

write_table(
    top_wald[, keep],
    "GWAS_top_Wald_associations",
    local = TRUE
)

cat("\n===== STRONGEST ASSOCIATION DIAGNOSTICS =====\n")

print(head(top_reported[, keep], 3))
print(head(top_wald[, keep], 3))

# ==================================================
# 3. CHROMOSOMAL COORDINATE CONSTRUCTION
# ==================================================

chr_lengths <- aggregate(
    position ~ chromosome,
    g,
    max
)

chr_lengths <- chr_lengths[
    order(chr_lengths$chromosome),
]

chr_lengths$offset <- c(
    0,
    head(cumsum(chr_lengths$position), -1)
)

chr_lengths$centre <-
    chr_lengths$offset +
    chr_lengths$position / 2

g$cumulative_position <-

    g$position +

    chr_lengths$offset[
        match(
            g$chromosome,
            chr_lengths$chromosome
        )
    ]

g$chromosome_colour <- factor(
    g$chromosome %% 2
)

# ==================================================
# 4. MANHATTAN PLOTS
# ==================================================

manhattan <- function(
    z,
    statistic,
    title,
    name
) {

    z <- z[
        is.finite(z[[statistic]]),
    ]

    stopifnot(nrow(z) > 0)

    z$plot_logp <- z[[statistic]]

    cutoff <- -log10(5e-8)

    significant <- z$plot_logp >= cutoff

    # Retain every genome-wide significant record.
    # Deterministically sample 1% of background records
    # for rendering only.

    set.seed(20261223)

    background <- which(!significant)

    sampled <- if (length(background)) {

        sample(
            background,
            max(
                1,
                ceiling(length(background) * .01)
            )
        )

    } else integer()

    plotted <- z[
        sort(
            c(which(significant), sampled)
        ),
    ]

    stopifnot(

        sum(plotted$plot_logp >= cutoff) ==
        sum(significant)
    )

    p <- ggplot(
        plotted,
        aes(
            cumulative_position / 1e6,
            plot_logp,
            colour = chromosome_colour
        )
    ) +

        geom_point(
            size = .65,
            alpha = .7
        ) +

        geom_hline(
            yintercept = cutoff,
            linetype = 2,
            colour = "#B2182B"
        ) +

        scale_colour_manual(
            values = c(
                "0" = "#2166AC",
                "1" = "#8097AE"
            ),
            guide = "none"
        ) +

        scale_x_continuous(
            breaks = chr_lengths$centre / 1e6,
            labels = chr_lengths$chromosome
        ) +

        labs(
            title = title,

            subtitle = sprintf(
                "%s eligible records; %s genome-wide significant records",
                scales::comma(nrow(z)),
                scales::comma(sum(significant))
            ),

            x = "Chromosome (GRCh37)",

            y = "-log10(p)",

            caption = paste(
                "All threshold-crossing records retained.",
                "1% background sampling for plotting only.",
                "No artificial probability floor."
            )
        )

    save_plot(p, name, 14, 6)

    data.frame(
        figure = name,
        statistic = statistic,
        eligible = nrow(z),
        plotted = nrow(plotted),
        significant_records = sum(significant),
        background_records_plotted = length(sampled)
    )
}

plot_audit <- rbind(

    manhattan(
        g,
        "reported_neglog10p",
        "GWAS Manhattan plot: reported probabilities",
        "I01_Manhattan_reported_full"
    ),

    manhattan(
        g[g$MHC_25_35Mb == 0, ],
        "reported_neglog10p",
        "GWAS Manhattan plot: reported probabilities, MHC excluded",
        "I02_Manhattan_reported_MHC_excluded"
    ),

    manhattan(
        g,
        "wald_neglog10p",
        "GWAS Manhattan plot: reconstructed Wald probabilities",
        "I03_Manhattan_Wald_full"
    ),

    manhattan(
        g[g$MHC_25_35Mb == 0, ],
        "wald_neglog10p",
        "GWAS Manhattan plot: reconstructed Wald, MHC excluded",
        "I04_Manhattan_Wald_MHC_excluded"
    )
)

write_table(
    plot_audit,
    "GWAS_Manhattan_plot_audit"
)

# ==================================================
# 5. QQ PLOTS
# ==================================================

qq_data <- function(x, scenario, source) {

    observed <- sort(
        x[is.finite(x)],
        decreasing = TRUE
    )

    n <- length(observed)

    stopifnot(n > 0)

    expected <- -log10(
        (seq_len(n) - .5) / n
    )

    # Use full ranks before deterministic plot thinning.

    indices <- unique(
        c(
            seq_len(min(1000, n)),
            round(
                seq(1, n, length.out = min(n, 20000))
            )
        )
    )

    data.frame(
        expected = expected[indices],
        observed = observed[indices],
        scenario = scenario,
        source = source,
        eligible = n
    )
}

q <- rbind(

    qq_data(
        g$reported_neglog10p,
        "All autosomal records",
        "Reported"
    ),

    qq_data(
        g$reported_neglog10p[g$MHC_25_35Mb == 0],
        "MHC excluded",
        "Reported"
    ),

    qq_data(
        g$wald_neglog10p,
        "All autosomal records",
        "Wald reconstruction"
    ),

    qq_data(
        g$wald_neglog10p[g$MHC_25_35Mb == 0],
        "MHC excluded",
        "Wald reconstruction"
    )
)

p <- ggplot(
    q,
    aes(expected, observed)
) +

    geom_point(
        colour = "#2166AC",
        size = .8,
        alpha = .6
    ) +

    geom_abline(
        slope = 1,
        intercept = 0,
        linetype = 2
    ) +

    facet_grid(source ~ scenario) +

    labs(
        title = "GWAS probability quantile diagnostics",
        subtitle = "Reported and reconstructed probabilities",
        x = "Expected -log10(p)",
        y = "Observed -log10(p)",
        caption = paste(
            "Ranks calculated before display thinning.",
            "MHC exclusion: chromosome 6, 25-35 Mb, GRCh37."
        )
    )

save_plot(
    p,
    "I05_GWAS_QQ_full_scale",
    12, 9
)

# Additional central-range view.
# Extreme observations remain in the full-scale figure.

p_zoom <- p +

    coord_cartesian(
        xlim = c(0, 7),
        ylim = c(0, 12)
    ) +

    labs(
        title = "GWAS QQ diagnostics: central-range detail",
        caption = paste(
            "Display restricted to the central range.",
            "Extreme values remain in the full-scale figure."
        )
    )

save_plot(
    p_zoom,
    "I06_GWAS_QQ_central_range",
    12, 9
)

# ==================================================
# 6. PROBABILITY SOURCE AGREEMENT
# ==================================================

z <- g[g$comparable, ]

if (nrow(z)) {

    set.seed(20261223)

    important <-

        z$reported_neglog10p >= -log10(5e-8) |

        z$wald_neglog10p >= -log10(5e-8) |

        z$absolute_logp_difference > 1

    background <- which(!important)

    sampled <- if (length(background)) {

        sample(
            background,
            max(
                1,
                ceiling(length(background) * .01)
            )
        )

    } else integer()

    z <- z[
        sort(
            c(which(important), sampled)
        ),
    ]

    p <- ggplot(
        z,
        aes(
            reported_neglog10p,
            wald_neglog10p,
            colour = factor(MHC_25_35Mb)
        )
    ) +

        geom_point(
            size = .8,
            alpha = .55
        ) +

        geom_abline(
            slope = 1,
            intercept = 0,
            linetype = 2
        ) +

        scale_colour_manual(
            values = c(
                "0" = "#2166AC",
                "1" = "#D55E00"
            ),
            labels = c(
                "0" = "Outside MHC",
                "1" = "Inside MHC"
            )
        ) +

        labs(
            title = "GWAS probability source agreement",
            subtitle = "Published p-values versus beta/SE Wald reconstruction",
            x = "Reported -log10(p)",
            y = "Reconstructed Wald -log10(p)",
            colour = NULL,
            caption = paste(
                "Agreement does not establish identical test definitions.",
                "Significant and discrepant records retained."
            )
        )

    save_plot(
        p,
        "I07_GWAS_probability_agreement",
        9, 8
    )
}

# ==================================================
# 7. GENOMIC INFLATION COMPARISON
# ==================================================

d <- rbind(

    data.frame(
        scenario = summary$scenario,
        source = "Reported",
        lambda = summary$lambda_reported
    ),

    data.frame(
        scenario = summary$scenario,
        source = "Wald reconstruction",
        lambda = summary$lambda_Wald
    )
)

p <- ggplot(
    d,
    aes(
        lambda,
        scenario,
        colour = source
    )
) +

    geom_vline(
        xintercept = 1,
        linetype = 2
    ) +

    geom_point(
        size = 3.5,
        position = position_dodge(width = .5)
    ) +

    geom_text(
        aes(label = sprintf("%.3f", lambda)),
        position = position_dodge(width = .5),
        hjust = -.25,
        size = 3.3
    ) +

    scale_colour_manual(
        values = c(
            "Reported" = "#2166AC",
            "Wald reconstruction" = "#D55E00"
        )
    ) +

    scale_x_continuous(
        labels = scales::label_number(accuracy = .01),
        expand = expansion(mult = c(.15, .3))
    ) +

    labs(
        title = "Genomic inflation and MHC sensitivity",
        x = "Genomic inflation factor",
        y = NULL,
        colour = NULL,
        caption = paste(
            "Inflation may reflect polygenicity,",
            "population structure or other factors.",
            "Not a standalone confounding diagnostic."
        )
    )

save_plot(
    p,
    "I08_GWAS_genomic_inflation",
    11, 6
)

writeLines(
    capture.output(sessionInfo()),
    file.path(
        out,
        "provenance/R_session_info.txt"
    )
)

cat("\nGWAS NUMERICAL RECONSTRUCTION FINISHED\n")
