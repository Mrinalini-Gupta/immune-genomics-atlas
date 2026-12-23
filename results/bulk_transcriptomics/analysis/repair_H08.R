
.libPaths(
    c(Sys.getenv("IGA_R_LIBRARY"), .Library),
    include.site = FALSE
)

library(ggplot2)

out <- Sys.getenv("OUT")

d <- read.delim(
    file.path(
        Sys.getenv("BULK"),
        "tables/DESeq2_unavailable_test_summary.tsv"
    )
)

stopifnot(
    d$retained_features == 20177,
    d$unavailable_original == 289,
    d$restored_without_Cooks_filter == 289,
    d$still_unavailable == 0
)

available <- d$retained_features -
    d$unavailable_original

fraction <- available /
    d$retained_features

segments <- data.frame(
    xmin = c(0, fraction),
    xmax = c(fraction, 1),
    ymin = c(.35, .35),
    ymax = c(.65, .65),
    group = c(
        "Originally available",
        "Cook's-filtered"
    )
)

stopifnot(
    all(segments$xmax > segments$xmin),
    abs(sum(
        segments$xmax - segments$xmin
    ) - 1) < 1e-12
)

p <- ggplot(segments) +

    geom_rect(
        aes(
            xmin = xmin,
            xmax = xmax,
            ymin = ymin,
            ymax = ymax,
            fill = group
        ),
        colour = "white",
        linewidth = .4
    ) +

    annotate(
        "text",
        x = fraction / 2,
        y = .5,
        label = sprintf(
            "%s available (%.2f%%)",
            scales::comma(available),
            100 * fraction
        ),
        colour = "white",
        fontface = "bold",
        size = 4.3
    ) +

    annotate(
        "segment",
        x = (fraction + 1) / 2,
        xend = .83,
        y = .65,
        yend = .85,
        colour = "#D55E00",
        linewidth = .6
    ) +

    annotate(
        "text",
        x = .83,
        y = .92,
        label = "289 filtered (1.43%)",
        colour = "#B34D00",
        fontface = "bold",
        size = 4
    ) +

    scale_fill_manual(
        values = c(
            "Originally available" = "#2166AC",
            "Cook's-filtered" = "#D55E00"
        )
    ) +

    scale_x_continuous(
        breaks = seq(0, 1, .25),
        labels = scales::label_percent(),
        expand = expansion(mult = 0)
    ) +

    coord_cartesian(
        xlim = c(0, 1),
        ylim = c(.2, 1.05),
        clip = "off"
    ) +

    labs(
        title = "DESeq2 probability-test availability",
        subtitle = "20,177 retained transcriptomic features",
        x = "Fraction of retained features",
        y = NULL,
        caption = paste(
            "All 289 missing probabilities were restored",
            "when Cook's filtering was disabled diagnostically.",
            "\nOriginal statistical inference remains unchanged."
        )
    ) +

    theme_classic(base_size = 12) +

    theme(
        plot.title = element_text(face = "bold"),
        plot.caption = element_text(
            hjust = 0,
            size = 9
        ),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.line.y = element_blank(),
        legend.position = "none",
        plot.margin = margin(15, 20, 12, 15)
    )

built <- ggplot_build(p)

stopifnot(
    nrow(built$data[[1]]) == 2,
    all(is.finite(built$data[[1]]$xmin)),
    all(is.finite(built$data[[1]]$xmax))
)

for (ext in c("png", "pdf")) {

    ggsave(
        file.path(
            out,
            "transcriptomics",
            "figures",
            paste0(
                "H08_DESeq2_test_availability.",
                ext
            )
        ),
        p,
        width = 10,
        height = 4.5,
        dpi = 400,
        bg = "white"
    )
}

cat("PASS: H08 rectangle geometry verified\n")
