options(warn = 1, digits = 17)

args <- commandArgs(trailingOnly = TRUE)

stopifnot(length(args) == 2)

input_dir <- normalizePath(
    args[1],
    mustWork = TRUE
)

output_dir <- args[2]

dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
)

lib <- Sys.getenv("IGA_R_LIBRARY", "")

if (nzchar(lib)) {

    stopifnot(dir.exists(lib))

    .libPaths(
        c(lib, .Library),
        include.site = FALSE
    )
}

library(ggplot2)

a <- read.delim(
    file.path(
        input_dir,
        "cohort_annotation_summary.tsv"
    ),
    stringsAsFactors = FALSE
)

required <- c(
    "population",
    "annotation",
    "broad_cluster_profiles",
    "strict_marker_supported_profiles",
    "broad_cluster_fraction",
    "strict_annotation_fraction"
)

stopifnot(
    all(required %in% names(a)),
    nrow(a) == 14,
    !anyDuplicated(
        a[, c("population", "annotation")]
    )
)

a <- a[, required]

for (field in c(
    "broad_cluster_profiles",
    "strict_marker_supported_profiles"
)) {

    stopifnot(
        all(is.finite(a[[field]])),
        all(a[[field]] >= 0),
        all(a[[field]] == floor(a[[field]]))
    )
}

for (field in c(
    "broad_cluster_fraction",
    "strict_annotation_fraction"
)) {

    stopifnot(
        all(
            is.na(a[[field]]) |
            (
                is.finite(a[[field]]) &
                a[[field]] >= 0 &
                a[[field]] <= 1
            )
        )
    )
}

inventory <- aggregate(
    cbind(
        broad_cluster_profiles,
        strict_marker_supported_profiles
    ) ~ population,
    a,
    sum
)

names(inventory)[2:3] <- c(
    "summed_broad_annotation_records",
    "summed_strict_annotation_records"
)

inventory$annotation_categories <- as.integer(
    table(a$population)[inventory$population]
)

inventory$interpretation <-
    "Within-population sums of reported annotation records; not unique cohort totals"

write.table(
    inventory,
    file.path(
        output_dir,
        "atlas_population_annotation_inventory.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

d <- rbind(
    data.frame(
        population = a$population,
        annotation = a$annotation,
        method = "Broad cluster assignment",
        profiles = a$broad_cluster_profiles
    ),
    data.frame(
        population = a$population,
        annotation = a$annotation,
        method = "Strict marker support",
        profiles = a$strict_marker_supported_profiles
    )
)

d$method <- factor(
    d$method,
    levels = c(
        "Broad cluster assignment",
        "Strict marker support"
    )
)

d$annotation <- gsub(
    "_", " ",
    d$annotation,
    fixed = TRUE
)

p <- ggplot(
    d,
    aes(
        profiles,
        annotation,
        fill = method
    )
) +
    geom_col(
        position = position_dodge(.8),
        width = .7
    ) +
    facet_wrap(
        ~population,
        scales = "free_x",
        ncol = 2
    ) +
    scale_fill_manual(
        values = c(
            "Broad cluster assignment" = "#2166AC",
            "Strict marker support" = "#D55E00"
        )
    ) +
    scale_x_continuous(
        labels = scales::label_comma()
    ) +
    labs(
        title = "Synovial cell annotation evidence",
        subtitle =
            "Broad cluster assignments and strict marker-supported profiles",
        x = "Profile records",
        y = NULL,
        fill = NULL,
        caption = paste(
            "Descriptive annotation evidence, not biological-sample inference.",
            "\nAnalytical populations may overlap;",
            "panel-specific count scales are used."
        )
    ) +
    theme_classic(base_size = 12) +
    theme(
        plot.title = element_text(face = "bold"),
        legend.position = "bottom",
        strip.background = element_blank(),
        strip.text = element_text(face = "bold"),
        plot.caption = element_text(
            hjust = 0,
            size = 9
        )
    )

save_figure <- function(plot, name) {

    stopifnot(
        nrow(
            ggplot_build(plot)$data[[1]]
        ) > 0
    )

    for (ext in c("png", "pdf")) {

        ggsave(
            file.path(
                output_dir,
                paste0(name, ".", ext)
            ),
            plot,
            width = 13,
            height = max(
                7,
                ceiling(
                    length(unique(a$population)) / 2
                ) * 5
            ),
            dpi = 400,
            bg = "white"
        )
    }
}

save_figure(
    p,
    "S01_Atlas_annotation_profile_counts"
)

f <- rbind(
    data.frame(
        population = a$population,
        annotation = a$annotation,
        measure = "Broad cluster fraction",
        fraction = a$broad_cluster_fraction
    ),
    data.frame(
        population = a$population,
        annotation = a$annotation,
        measure = "Strict annotation fraction",
        fraction = a$strict_annotation_fraction
    )
)

missing_fractions <- sum(
    is.na(f$fraction)
)

f <- f[is.finite(f$fraction), ]

stopifnot(nrow(f) > 0)

f$annotation <- gsub(
    "_", " ",
    f$annotation,
    fixed = TRUE
)

p <- ggplot(
    f,
    aes(
        fraction,
        annotation,
        colour = measure
    )
) +
    geom_point(
        size = 3,
        position = position_dodge(.55)
    ) +
    facet_wrap(
        ~population,
        ncol = 2
    ) +
    scale_colour_manual(
        values = c(
            "Broad cluster fraction" = "#2166AC",
            "Strict annotation fraction" = "#D55E00"
        )
    ) +
    scale_x_continuous(
        limits = c(0, 1),
        breaks = seq(0, 1, .25),
        labels = scales::label_percent()
    ) +
    labs(
        title = "Reported cell annotation fractions",
        subtitle =
            "Original population-specific annotation measures",
        x = "Reported fraction",
        y = NULL,
        colour = NULL,
        caption = paste(
            "Original source fraction definitions retained.",
            "\nNo assumption of shared denominators.",
            "Unavailable fraction records:",
            missing_fractions
        )
    ) +
    theme_classic(base_size = 12) +
    theme(
        plot.title = element_text(face = "bold"),
        legend.position = "bottom",
        strip.background = element_blank(),
        strip.text = element_text(face = "bold"),
        plot.caption = element_text(
            hjust = 0,
            size = 9
        )
    )

save_figure(
    p,
    "S02_Atlas_annotation_fractions"
)

writeLines(
    capture.output(sessionInfo()),
    file.path(
        output_dir,
        "R_session_info.txt"
    )
)

cat("PASS: Portable atlas reproduction\n")
