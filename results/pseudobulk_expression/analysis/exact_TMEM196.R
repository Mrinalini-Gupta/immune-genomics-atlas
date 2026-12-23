
options(digits = 17, warn = 1)

library_override <- Sys.getenv("IGA_R_LIBRARY", "")

if (nzchar(library_override)) {

    stopifnot(dir.exists(library_override))

    .libPaths(
        c(library_override, .Library),
        include.site = FALSE
    )
}

library(ggplot2)

out <- Sys.getenv("OUT")

folder <- file.path(
    out,
    "results/pseudobulk_expression"
)

q <- read.delim(
    file.path(
        folder,
        "tables/TMEM196_controlled_pooled_evidence.tsv"
    )
)

v <- read.delim(
    file.path(
        folder,
        "tables/TMEM196_valid_method_evidence.tsv"
    )
)

stopifnot(
    nrow(q) == 1,
    nrow(v) == 7,
    q$gene_id == "ENSG00000173452",
    all(v$gene_id == "ENSG00000173452"),
    all(v$annotation == "Myeloid"),
    all(v$RA_samples == 3),
    all(v$PsA_samples == 5)
)

ordinary <- data.frame(
    model = c(
        "Historical edgeR",
        "Modern edgeR",
        "Legacy edgeR"
    ),
    threshold = 0,
    log2FC = c(
        q$historical_logFC,
        q$modern_logFC,
        q$legacy_logFC
    ),
    pvalue = c(
        q$historical_pvalue,
        q$modern_pvalue,
        q$legacy_pvalue
    ),
    local_FDR = c(
        q$historical_FDR,
        q$modern_FDR,
        q$legacy_FDR
    ),
    pooled_FDR = c(
        NA_real_,
        q$modern_pooled_FDR,
        q$legacy_pooled_FDR
    )
)

complementary <- v[
    v$method != "edgeR_legacy_QL",
]

labels <- c(
    limma_voom = "limma-voom",
    limma_voom_TREAT = "limma TREAT",
    DESeq2_Wald = "DESeq2 Wald",
    DESeq2_threshold = "DESeq2 threshold"
)

complementary <- data.frame(
    model = unname(
        labels[complementary$method]
    ),
    threshold = complementary$threshold,
    log2FC = complementary$log2FC,
    pvalue = complementary$pvalue,
    local_FDR = complementary$local_FDR,
    pooled_FDR = complementary$pooled_FDR
)

d <- rbind(
    ordinary,
    complementary
)

stopifnot(
    nrow(d) == 9,
    all(d$log2FC < 0),
    sum(is.na(d$pooled_FDR)) == 1,
    all(d$local_FDR >= 0 & d$local_FDR <= 1),
    all(
        is.na(d$pooled_FDR) |
        (
            d$pooled_FDR >= 0 &
            d$pooled_FDR <= 1
        )
    )
)

d$gene_id <- "ENSG00000173452"

d$annotation <- "Myeloid"

d$RA_samples <- 3

d$PsA_samples <- 5

write.table(
    d,
    file.path(
        folder,
        "tables/TMEM196_exact_model_evidence.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    na = "NA"
)

d$label <- ifelse(
    d$threshold == 0,
    d$model,
    paste0(
        d$model,
        " | ",
        d$threshold
    )
)

d$family <- ifelse(
    d$threshold == 0,
    "A. Ordinary expression tests",
    "B. Formal minimum-effect tests"
)

d$label <- factor(
    d$label,
    levels = rev(d$label)
)

plot_data <- rbind(
    data.frame(
        label = d$label,
        family = d$family,
        correction = "Local FDR",
        FDR = d$local_FDR
    ),
    data.frame(
        label = d$label,
        family = d$family,
        correction = "Pooled FDR",
        FDR = d$pooled_FDR
    )
)

plot_data <- plot_data[
    is.finite(plot_data$FDR),
]

plot_data$neglogFDR <- -log10(
    plot_data$FDR
)

stopifnot(
    nrow(plot_data) == 17,
    all(is.finite(plot_data$neglogFDR))
)

p <- ggplot(
    plot_data,
    aes(
        neglogFDR,
        label,
        colour = correction,
        shape = correction
    )
) +
    geom_vline(
        xintercept = -log10(.05),
        colour = "grey50",
        linetype = 2
    ) +
    geom_point(
        position = position_dodge(.45),
        size = 3.6
    ) +
    geom_text(
        aes(
            label = sprintf("%.4f", FDR)
        ),
        position = position_dodge(.45),
        hjust = -.2,
        size = 3.2
    ) +
    facet_grid(
        family ~ .,
        scales = "free_y",
        space = "free_y"
    ) +
    scale_colour_manual(
        values = c(
            "Local FDR" = "#2166AC",
            "Pooled FDR" = "#D55E00"
        )
    ) +
    scale_shape_manual(
        values = c(
            "Local FDR" = 16,
            "Pooled FDR" = 17
        )
    ) +
    scale_x_continuous(
        expand = expansion(
            mult = c(.03, .23)
        )
    ) +
    labs(
        title = "TMEM196 statistical evidence across models",
        subtitle = "Myeloid pseudobulk: 3 RA and 5 PsA samples",
        x = "-log10(BH FDR)",
        y = NULL,
        colour = NULL,
        shape = NULL,
        caption = paste(
            "All values obtained directly from verified source tables.",
            "\nHistorical pooled FDR unavailable in the supplied evidence.",
            "\nDashed line: FDR = 0.05.",
            "Consistent negative effects do not imply independent validation."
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
        ),
        plot.margin = margin(15, 25, 15, 15)
    )

for (ext in c("png", "pdf")) {

    ggsave(
        file.path(
            folder,
            "figures",
            paste0(
                "T02_TMEM196_exact_model_evidence.",
                ext
            )
        ),
        p,
        width = 12,
        height = 9,
        dpi = 400,
        bg = "white"
    )
}

print(d)

cat("\nPASS: Exact TMEM196 evidence reconstructed\n")
