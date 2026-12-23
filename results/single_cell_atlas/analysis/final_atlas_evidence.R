
options(warn = 1, digits = 15)

.libPaths(
    c(Sys.getenv("IGA_R_LIBRARY"), .Library),
    include.site = FALSE
)

library(ggplot2)

out <- Sys.getenv("OUT")

folder <- file.path(
    out,
    "results/single_cell_atlas"
)

source <- file.path(
    Sys.getenv("ANNOTATION"),
    "cohort_annotation_summary.tsv"
)

a <- read.delim(
    source,
    check.names = FALSE,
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
    nrow(a) > 0,
    !anyDuplicated(
        a[, c("population", "annotation")]
    )
)

counts <- c(
    "broad_cluster_profiles",
    "strict_marker_supported_profiles"
)

for (field in counts) {

    stopifnot(
        all(is.finite(a[[field]])),
        all(a[[field]] >= 0),
        all(a[[field]] == floor(a[[field]]))
    )
}

fractions <- c(
    "broad_cluster_fraction",
    "strict_annotation_fraction"
)

for (field in fractions) {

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

# Keep only the original aggregate evidence fields.
# Do not collect individual profile IDs or coordinates.

a <- a[, required]

write.table(
    a,
    file.path(
        folder,
        "tables/cohort_annotation_summary.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    na = "NA"
)

print(a)

cat("\nAnnotation populations:\n")
print(unique(a$population))

# Population-specific denominators are retained.
# Do not sum overlapping analytical populations
# into a purported total number of unique cells.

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
        folder,
        "tables/atlas_population_annotation_inventory.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

print(inventory)

# ==================================================
# DESCRIPTIVE ANNOTATION FIGURES
# ==================================================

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
    "_", " ", d$annotation,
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

save_plot <- function(p, name, w, h) {

    built <- ggplot_build(p)

    stopifnot(
        nrow(built$data[[1]]) > 0
    )

    for (ext in c("png", "pdf")) {

        ggsave(
            file.path(
                folder,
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

height <- max(
    7,
    ceiling(
        length(unique(a$population)) / 2
    ) * 5
)

save_plot(
    p,
    "S01_Atlas_annotation_profile_counts",
    13,
    height
)

# Fractions have their original definitions.
# Do not assume the two methods share denominators.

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

f <- f[
    is.finite(f$fraction),
]

stopifnot(nrow(f) > 0)

f$annotation <- gsub(
    "_", " ", f$annotation,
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

save_plot(
    p,
    "S02_Atlas_annotation_fractions",
    13,
    height
)

# ==================================================
# BALANCED EMBEDDING TRAINING INVENTORY
# ==================================================

training <- read.delim(
    file.path(
        Sys.getenv("EMBEDDING"),
        "balanced_training_inventory.tsv"
    ),
    stringsAsFactors = FALSE
)

stopifnot(
    all(
        c(
            "sample_accession",
            "disease_group",
            "available_profiles",
            "training_profiles"
        ) %in% names(training)
    ),
    !anyDuplicated(training$sample_accession),
    all(is.finite(training$available_profiles)),
    all(is.finite(training$training_profiles)),
    all(training$available_profiles >= 0),
    all(training$training_profiles >= 0),
    all(
        training$training_profiles <=
        training$available_profiles
    )
)

# Release disease-group aggregates only.
# Do not copy the original sample-level table.

summary <- do.call(
    rbind,
    lapply(
        split(training, training$disease_group),
        function(z) {

            data.frame(
                disease_group = z$disease_group[1],
                biological_samples =
                    length(unique(z$sample_accession)),
                available_profiles =
                    sum(z$available_profiles),
                training_profiles =
                    sum(z$training_profiles)
            )
        }
    )
)

summary$training_fraction <- ifelse(
    summary$available_profiles > 0,
    summary$training_profiles /
        summary$available_profiles,
    NA_real_
)

write.table(
    summary,
    file.path(
        folder,
        "tables/balanced_embedding_group_summary.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    na = "NA"
)

print(summary)

writeLines(
    capture.output(sessionInfo()),
    file.path(
        out,
        "provenance/atlas_R_session_info.txt"
    )
)

cat("\nPASS: Aggregate atlas evidence assembled\n")
