
options(warn = 1, digits = 15)

.libPaths(
    c(Sys.getenv("IGA_R_LIBRARY"), .Library),
    include.site = FALSE
)

library(ggplot2)

previous <- Sys.getenv("PREVIOUS")
out <- Sys.getenv("OUT")

source <- file.path(
    previous,
    "local/GWAS_numeric_input.tsv.gz"
)

save_table <- function(x, name) {
    write.table(
        x,
        file.path(out, "tables", paste0(name, ".tsv")),
        sep = "\t",
        row.names = FALSE,
        quote = FALSE,
        na = "NA"
    )
}

save_plot <- function(p, name, w = 14, h = 6) {

    for (ext in c("png", "pdf")) {
        ggsave(
            file.path(
                out, "figures",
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
            colour = "#555555",
            size = 10
        ),
        plot.caption = element_text(
            hjust = 0,
            size = 9
        ),
        legend.position = "bottom"
    )
)

cutoff <- -log10(5e-8)

historical <- read.delim(
    file.path(
        previous,
        "tables/GWAS_MHC_sensitivity_summary.tsv"
    ),
    check.names = FALSE
)

stopifnot(
    nrow(historical) == 3,
    !anyDuplicated(historical$scenario)
)

expected_all <- historical[
    historical$scenario == "All autosomal records",
]

expected_nonmhc <- historical[
    historical$scenario == "MHC 25-35 Mb excluded",
]

stopifnot(
    nrow(expected_all) == 1,
    nrow(expected_nonmhc) == 1
)

# Four rendering scenarios.
# All significant records are retained.
# Exactly 1% of background records are selected,
# rounded upward.

scenarios <- data.frame(
    figure = c(
        "I01_Manhattan_reported_full",
        "I02_Manhattan_reported_MHC_excluded",
        "I03_Manhattan_Wald_full",
        "I04_Manhattan_Wald_MHC_excluded"
    ),
    statistic = c(
        "Reported", "Reported",
        "Wald", "Wald"
    ),
    exclude_MHC = c(FALSE, TRUE, FALSE, TRUE),
    expected_eligible = c(
        expected_all$reported_available,
        expected_nonmhc$reported_available,
        expected_all$Wald_available,
        expected_nonmhc$Wald_available
    ),
    expected_significant = c(
        expected_all$reported_genomewide_significant,
        expected_nonmhc$reported_genomewide_significant,
        expected_all$Wald_genomewide_significant,
        expected_nonmhc$Wald_genomewide_significant
    )
)

scenarios$background_total <-
    scenarios$expected_eligible -
    scenarios$expected_significant

scenarios$background_sample <-
    ceiling(scenarios$background_total * .01)

set.seed(20261223)

selected_background <- lapply(
    seq_len(nrow(scenarios)),
    function(i) {
        sort(sample.int(
            scenarios$background_total[i],
            scenarios$background_sample[i]
        ))
    }
)

eligible_seen <- numeric(4)
significant_seen <- numeric(4)
background_seen <- numeric(4)

chromosome_max <- numeric(22)
chromosome_count <- numeric(22)

retained <- vector("list", 4)

for (i in seq_len(4)) {
    retained[[i]] <- list()
}

total <- 0
last_row <- 0

connection <- gzfile(source, open = "rt")

header <- strsplit(
    readLines(connection, n = 1),
    "\t",
    fixed = TRUE
)[[1]]

required <- c(
    "source_row",
    "chromosome",
    "position",
    "reported_neglog10p",
    "wald_Z",
    "MHC_25_35Mb"
)

stopifnot(all(required %in% header))

# Read only necessary columns.

column_classes <- rep("NULL", length(header))

column_classes[
    match(required, header)
] <- "numeric"

chunk_size <- 200000

repeat {

    lines <- readLines(
        connection,
        n = chunk_size
    )

    if (!length(lines)) break

    text_connection <- textConnection(lines)

    z <- read.delim(
        text_connection,
        header = FALSE,
        col.names = header,
        colClasses = column_classes,
        quote = "\"",
        comment.char = "",
        check.names = FALSE
    )

    close(text_connection)
    rm(lines)

    stopifnot(
        all(z$chromosome %in% 1:22),
        all(is.finite(z$position)),
        all(z$position > 0),
        all(is.finite(z$source_row)),
        all(diff(z$source_row) > 0),
        z$source_row[1] > last_row
    )

    last_row <- tail(z$source_row, 1)

    stopifnot(
        all(
            z$MHC_25_35Mb ==
            as.numeric(
                z$chromosome == 6 &
                z$position >= 25000000 &
                z$position <= 35000000
            )
        )
    )

    stopifnot(
        all(is.finite(z$reported_neglog10p)),
        all(z$reported_neglog10p >= 0),
        all(is.finite(z$wald_Z))
    )

    z$wald_neglog10p <-
        -(log(2) +
          pnorm(
              -abs(z$wald_Z),
              log.p = TRUE
          )) / log(10)

    stopifnot(
        all(is.finite(z$wald_neglog10p)),
        all(z$wald_neglog10p >= 0)
    )

    for (chr in unique(z$chromosome)) {

        pos <- z$position[
            z$chromosome == chr
        ]

        chromosome_max[chr] <- max(
            chromosome_max[chr],
            max(pos)
        )

        chromosome_count[chr] <-
            chromosome_count[chr] +
            length(pos)
    }

    for (i in seq_len(4)) {

        eligible <- if (
            scenarios$exclude_MHC[i]
        ) {
            which(z$MHC_25_35Mb == 0)
        } else {
            seq_len(nrow(z))
        }

        score <- if (
            scenarios$statistic[i] == "Reported"
        ) {
            z$reported_neglog10p
        } else {
            z$wald_neglog10p
        }

        eligible <- eligible[
            is.finite(score[eligible])
        ]

        sig <- eligible[
            score[eligible] >= cutoff
        ]

        bg <- eligible[
            score[eligible] < cutoff
        ]

        previous_bg <- background_seen[i]

        final_bg <- previous_bg + length(bg)

        wanted <- selected_background[[i]]

        wanted <- wanted[
            wanted > previous_bg &
            wanted <= final_bg
        ]

        selected_bg <- if (length(wanted)) {
            bg[wanted - previous_bg]
        } else {
            integer()
        }

        indices <- c(sig, selected_bg)

        if (length(indices)) {

            retained[[i]][[
                length(retained[[i]]) + 1
            ]] <- data.frame(
                source_row = z$source_row[indices],
                chromosome = z$chromosome[indices],
                position = z$position[indices],
                neglog10p = score[indices],
                significant =
                    score[indices] >= cutoff
            )
        }

        eligible_seen[i] <-
            eligible_seen[i] + length(eligible)

        significant_seen[i] <-
            significant_seen[i] + length(sig)

        background_seen[i] <- final_bg
    }

    total <- total + nrow(z)

    if (total %% 1000000 == 0) {
        cat(
            "Processed records:",
            total, "\n"
        )
    }

    rm(z)
}

close(connection)

stopifnot(
    total == 13297690,
    all(chromosome_count > 0),
    sum(chromosome_count) == total,
    all(eligible_seen ==
        scenarios$expected_eligible),
    all(significant_seen ==
        scenarios$expected_significant),
    all(background_seen ==
        scenarios$background_total)
)

# ==================================================
# DOUBLE-PRECISION CUMULATIVE GENOME COORDINATES
# ==================================================

chr <- data.frame(
    chromosome = 1:22,
    maximum_position =
        as.numeric(chromosome_max),
    records = chromosome_count
)

chr$offset <- c(
    0,
    head(cumsum(
        as.numeric(chr$maximum_position)
    ), -1)
)

chr$centre <-
    chr$offset +
    chr$maximum_position / 2

stopifnot(
    all(is.finite(chr$offset)),
    all(is.finite(chr$centre)),
    all(diff(chr$offset) > 0),
    sum(chr$maximum_position) > 2147483647
)

save_table(
    chr,
    "GWAS_chromosome_offsets"
)

audit <- list()
coverage <- list()

for (i in seq_len(4)) {

    z <- do.call(rbind, retained[[i]])

    stopifnot(
        !anyDuplicated(z$source_row),
        sum(z$significant) ==
            significant_seen[i],
        sum(!z$significant) ==
            scenarios$background_sample[i]
    )

    z$cumulative_position <-
        as.numeric(z$position) +
        chr$offset[
            match(
                z$chromosome,
                chr$chromosome
            )
        ]

    stopifnot(
        all(is.finite(z$cumulative_position)),
        all(z$cumulative_position > 0),
        all(is.finite(z$neglog10p)),
        setequal(
            unique(z$chromosome),
            1:22
        )
    )

    z$chromosome_colour <-
        factor(z$chromosome %% 2)

    p <- ggplot(
        z,
        aes(
            cumulative_position / 1e6,
            neglog10p,
            colour = chromosome_colour
        )
    ) +
        geom_point(
            size = .7,
            alpha = .65
        ) +
        geom_hline(
            yintercept = cutoff,
            linetype = 2,
            colour = "#B2182B"
        ) +
        scale_colour_manual(
            values = c(
                "0" = "#2166AC",
                "1" = "#819BB5"
            ),
            guide = "none"
        ) +
        scale_x_continuous(
            breaks = chr$centre / 1e6,
            labels = 1:22,
            expand = expansion(
                mult = c(.01, .01)
            )
        ) +
        labs(
            title = paste0(
                "RA GWAS: ",
                scenarios$statistic[i],
                " probabilities",
                if (
                    scenarios$exclude_MHC[i]
                ) {
                    ", MHC excluded"
                } else {
                    ""
                }
            ),
            subtitle = sprintf(
                "%s eligible records; %s genome-wide significant",
                scales::comma(eligible_seen[i]),
                scales::comma(significant_seen[i])
            ),
            x = "Chromosome (GRCh37)",
            y = "-log10(p)",
            caption = paste(
                "All significant records retained;",
                "1% of background sampled for display.",
                "No probability floor or upper truncation."
            )
        )

    built <- ggplot_build(p)

    stopifnot(
        nrow(built$data[[1]]) == nrow(z),
        all(is.finite(built$data[[1]]$x)),
        all(is.finite(built$data[[1]]$y))
    )

    save_plot(
        p,
        scenarios$figure[i]
    )

    # Additional central-range view without
    # modifying any original statistic.

    if (i == 1) {

        p_zoom <- p +
            coord_cartesian(
                ylim = c(0, 50)
            ) +
            labs(
                title =
                    "RA GWAS: reported probabilities, central-range detail",
                caption = paste(
                    "Display zoom only.",
                    "Extreme associations retained",
                    "in the full-scale Manhattan plot."
                )
            )

        save_plot(
            p_zoom,
            "I09_Manhattan_central_range"
        )
    }

    audit[[i]] <- data.frame(
        figure = scenarios$figure[i],
        eligible = eligible_seen[i],
        significant =
            significant_seen[i],
        significant_plotted =
            sum(z$significant),
        background_plotted =
            sum(!z$significant),
        total_plotted = nrow(z),
        chromosomes_plotted =
            length(unique(z$chromosome)),
        missing_coordinates = 0,
        unexpected_removed_records = 0
    )

    coverage[[i]] <- data.frame(
        figure = scenarios$figure[i],
        chromosome = 1:22,
        plotted = tabulate(
            z$chromosome,
            nbins = 22
        ),
        significant = tabulate(
            z$chromosome[z$significant],
            nbins = 22
        )
    )

    cat(
        "PASS:", scenarios$figure[i],
        "| chromosomes:", 22,
        "| significant retained:",
        sum(z$significant),
        "\n"
    )

    rm(z, p, built)
    invisible(gc())
}

audit <- do.call(rbind, audit)
coverage <- do.call(rbind, coverage)

save_table(
    audit,
    "GWAS_Manhattan_plot_audit"
)

save_table(
    coverage,
    "GWAS_Manhattan_chromosome_coverage"
)

save_table(
    data.frame(
        eligible_records = total,
        chromosomes = 22,
        missing_coordinates = 0,
        maximum_possible_cumulative_coordinate =
            sum(chr$maximum_position),
        all_significant_records_retained = TRUE
    ),
    "GWAS_coordinate_validation"
)

# ==================================================
# FIX GENOMIC-INFLATION FIGURE
# ==================================================

d <- rbind(
    data.frame(
        scenario = historical$scenario,
        source = "Reported",
        lambda = historical$lambda_reported
    ),
    data.frame(
        scenario = historical$scenario,
        source = "Wald reconstruction",
        lambda = historical$lambda_Wald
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
        position = position_dodge(.5),
        size = 3.8
    ) +
    geom_text(
        aes(label = sprintf("%.4f", lambda)),
        position = position_dodge(.5),
        hjust = -.2,
        size = 3.4
    ) +
    scale_colour_manual(
        values = c(
            Reported = "#2166AC",
            "Wald reconstruction" = "#D55E00"
        )
    ) +
    scale_x_continuous(
        labels = function(x) sprintf("%.2f", x),
        breaks = seq(1, 1.20, .05),
        limits = c(.98, 1.20)
    ) +
    labs(
        title = "Genomic inflation and MHC sensitivity",
        subtitle = "Reported versus reconstructed association probabilities",
        x = expression(lambda[GC]),
        y = NULL,
        colour = NULL,
        caption = paste(
            "MHC exclusion uses GRCh37 coordinates.",
            "Inflation alone does not identify confounding."
        )
    )

save_plot(
    p,
    "I08_GWAS_genomic_inflation",
    11, 6
)

print(audit)

cat("\nPASS: Complete Manhattan reconstruction\n")
