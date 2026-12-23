
.libPaths(
    c(Sys.getenv("IGA_R_LIBRARY"), .Library),
    include.site = FALSE
)

library(ggplot2)

out <- Sys.getenv("OUT")

folder <- file.path(
    out,
    "results/functional_enrichment"
)

d <- read.delim(
    file.path(
        folder,
        "tables/selected_representative_pathways.tsv"
    ),
    check.names = FALSE,
    stringsAsFactors = FALSE
)

stopifnot(
    nrow(d) > 0,
    all(is.finite(d$NES)),
    all(d$native_FDR < .05),
    setequal(
        unique(d$annotation),
        c(
            "Endothelial",
            "Fibroblast",
            "Myeloid"
        )
    )
)

d$pooled_supported <-
    !is.na(d$pooled_FDR) &
    d$pooled_FDR < .05

limit <- ceiling(max(abs(d$NES)) * 2) / 2

audit <- list()

for (population in sort(unique(d$annotation))) {

    z <- d[d$annotation == population, ]

    z <- z[
        order(
            z$database,
            z$NES,
            z$term_id
        ),
    ]

    stopifnot(
        !anyDuplicated(
            z[, c("database", "term_id")]
        )
    )

    z$key <- paste(
        z$database,
        z$term_id,
        sep = "::"
    )

    z$display <- vapply(
        paste0(
            z$term_name,
            " [",
            z$term_id,
            "]"
        ),
        function(s) {
            paste(
                strwrap(s, width = 52),
                collapse = "\n"
            )
        },
        character(1)
    )

    z$key <- factor(
        z$key,
        levels = z$key
    )

    labels <- setNames(
        z$display,
        as.character(z$key)
    )

    p <- ggplot(
        z,
        aes(
            NES,
            key,
            colour = NES > 0,
            shape = pooled_supported
        )
    ) +
        geom_vline(
            xintercept = 0,
            linetype = 2,
            colour = "grey60"
        ) +
        geom_segment(
            aes(
                x = 0,
                xend = NES,
                yend = key
            ),
            linewidth = .7,
            alpha = .45,
            show.legend = FALSE
        ) +
        geom_point(size = 3.5) +
        facet_grid(
            database ~ .,
            scales = "free_y",
            space = "free_y"
        ) +
        scale_y_discrete(labels = labels) +
        scale_x_continuous(
            limits = c(-limit, limit),
            labels = function(x) {
                sprintf("%.1f", x)
            }
        ) +
        scale_colour_manual(
            values = c(
                "TRUE" = "#D55E00",
                "FALSE" = "#2166AC"
            ),
            labels = c(
                "TRUE" = "Positive NES",
                "FALSE" = "Negative NES"
            )
        ) +
        scale_shape_manual(
            values = c(
                "TRUE" = 16,
                "FALSE" = 1
            ),
            labels = c(
                "TRUE" = "Supported",
                "FALSE" = "Not supported"
            )
        ) +
        labs(
            title = paste(
                population,
                "representative pathway enrichment"
            ),
            subtitle =
                "Synovial RA versus PsA",
            x = "Normalised enrichment score",
            y = NULL,
            colour = NULL,
            shape = "Pooled FDR < 0.05",
            caption = paste(
                "All previously selected terms retained.",
                "\nSelection prioritises pooled support",
                "and native FDR.",
                "\nRepresentatives are not independent discoveries."
            )
        ) +
        theme_classic(base_size = 12) +
        theme(
            plot.title =
                element_text(face = "bold"),
            axis.text.y =
                element_text(size = 10),
            strip.background =
                element_blank(),
            strip.text =
                element_text(face = "bold"),
            plot.caption =
                element_text(hjust = 0, size = 9),
            legend.position = "bottom",
            plot.margin = margin(12, 20, 12, 12)
        )

    name <- paste0(
        "E02_",
        population,
        "_representative_pathways"
    )

    for (ext in c("png", "pdf")) {

        ggsave(
            file.path(
                folder,
                "figures",
                paste0(name, ".", ext)
            ),
            p,
            width = 12,
            height = max(
                7.5,
                nrow(z) * .58 + 2.5
            ),
            dpi = 400,
            bg = "white"
        )
    }

    audit[[population]] <- data.frame(
        population = population,
        displayed_pathways = nrow(z),
        common_NES_minimum = -limit,
        common_NES_maximum = limit
    )
}

audit <- do.call(rbind, audit)

stopifnot(
    sum(audit$displayed_pathways) == nrow(d)
)

write.table(
    audit,
    file.path(
        folder,
        "tables/pathway_figure_display_audit.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

print(audit)

cat("PASS: All selected pathway records preserved\n")
