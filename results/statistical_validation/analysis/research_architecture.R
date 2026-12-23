
.libPaths(
    c(Sys.getenv("IGA_R_LIBRARY"), .Library),
    include.site = FALSE
)

library(ggplot2)

out <- Sys.getenv("OUT")

dir.create(
    file.path(out, "results/overview"),
    recursive = TRUE,
    showWarnings = FALSE
)

nodes <- data.frame(
    x = c(1.5, 5, 8.5, 5, 5, 5, 5),
    y = c(9, 9, 9, 7, 5, 3, 1),
    label = c(
        "Bulk RNA-seq",
        "Single-cell RNA-seq",
        "GWAS",
        "Statistical inference and validation",
        "Functional and regulatory integration",
        "Exploratory candidate prioritisation",
        "Sensitivity analysis and scientific results"
    ),
    width = c(3.1, 3.1, 3.1, 8.5, 8.5, 8.5, 8.5),
    type = c(
        rep("Source", 3),
        rep("Analysis", 3),
        "Results"
    )
)

edges <- data.frame(
    x = c(1.5, 5, 8.5, 5, 5, 5),
    y = c(8.45, 8.45, 8.45, 6.45, 4.45, 2.45),
    xend = rep(5, 6),
    yend = c(7.55, 7.55, 7.55, 5.55, 3.55, 1.55)
)

p <- ggplot() +
    geom_segment(
        data = edges,
        aes(
            x = x,
            y = y,
            xend = xend,
            yend = yend
        ),
        colour = "#708090",
        linewidth = .7,
        arrow = grid::arrow(
            length = grid::unit(.12, "inches")
        )
    ) +
    geom_rect(
        data = nodes,
        aes(
            xmin = x - width / 2,
            xmax = x + width / 2,
            ymin = y - .55,
            ymax = y + .55,
            fill = type
        ),
        colour = "#36556E",
        linewidth = .6
    ) +
    geom_text(
        data = nodes,
        aes(
            x = x,
            y = y,
            label = label
        ),
        size = 4.2,
        colour = "#20394D",
        fontface = "bold"
    ) +
    scale_fill_manual(
        values = c(
            Source = "#E4EEF7",
            Analysis = "#EDF2F5",
            Results = "#C9E7E0"
        ),
        guide = "none"
    ) +
    coord_cartesian(
        xlim = c(-.4, 10.4),
        ylim = c(0, 10),
        expand = FALSE
    ) +
    labs(
        title = "ImmuneGenomics Atlas",
        subtitle =
            "Integrated inflammatory arthritis research architecture",
        caption =
            "Exploratory research; no validated therapeutic targets."
    ) +
    theme_void(base_size = 12) +
    theme(
        plot.title = element_text(
            face = "bold",
            size = 20
        ),
        plot.subtitle = element_text(
            size = 11
        ),
        plot.caption = element_text(
            hjust = 0,
            size = 9
        ),
        plot.margin = margin(15, 20, 15, 20)
    )

for (ext in c("png", "pdf")) {

    ggsave(
        file.path(
            out,
            "results/overview",
            paste0(
                "research_architecture.",
                ext
            )
        ),
        p,
        width = 11,
        height = 8,
        dpi = 350,
        bg = "white"
    )
}
