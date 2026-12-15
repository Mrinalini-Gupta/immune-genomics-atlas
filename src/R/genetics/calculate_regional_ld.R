out <- Sys.getenv("IGA_OUTPUT")

lead <- "1:114377568:A:G"
centre <- 114377568

ss <- read.delim(
    file.path(out, "ptpn22_region_matched.tsv"),
    colClasses = "character",
    check.names = FALSE
)

all_ss <- read.delim(
    file.path(out, "ptpn22_region_all.tsv"),
    colClasses = "character",
    check.names = FALSE
)

g <- read.delim(
    file.path(out, "regional_alt_dosages.tsv"),
    check.names = FALSE
)

stopifnot(
    identical(g$variant_key, ss$variant_key),
    ncol(g) == 504L,
    !anyDuplicated(g$variant_key),
    nrow(g) >= 2,
    nrow(g) <= 6000
)

X <- t(as.matrix(g[, -1, drop = FALSE]))

storage.mode(X) <- "double"

colnames(X) <- g$variant_key

stopifnot(
    all(X %in% c(0, 1, 2)),
    all(is.finite(X)),
    !anyNA(X),
    nrow(X) == 503L
)

stopifnot(
    all(colSums(X) ==
        as.numeric(ss$reference_alt_count))
)

Z <- scale(X, center = TRUE, scale = TRUE)

stopifnot(all(is.finite(Z)))

# Signed, unphased genotype correlation.
R <- crossprod(Z) / (nrow(Z) - 1)

dimnames(R) <- list(
    ss$variant_key,
    ss$variant_key
)

stopifnot(
    max(abs(R - t(R))) < 1e-10,
    max(abs(diag(R) - 1)) < 1e-10,
    max(abs(R)) <= 1 + 1e-10
)

# Since R is constructed as a Gram matrix,
# it is positive semidefinite by construction.
# Its rank cannot exceed n_samples - 1.

lead_index <- match(lead, ss$variant_key)

stopifnot(!is.na(lead_index))

r_lead <- R[, lead_index]

r2_lead <- pmin(1, r_lead^2)

stopifnot(
    abs(r_lead[lead_index] - 1) < 1e-10
)

saveRDS(
    R,
    file.path(out, "ld_matrix.rds"),
    compress = FALSE
)

saveRDS(
    X,
    file.path(out, "regional_genotype_matrix.rds"),
    compress = FALSE
)

write.table(
    data.frame(
        matrix_index = seq_len(nrow(ss)),
        variant_key = ss$variant_key,
        effect_allele = ss$effect_allele,
        other_allele = ss$other_allele
    ),
    file.path(out, "ld_matrix_variant_order.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
)

ss$r_with_lead <- r_lead
ss$r2_with_lead <- r2_lead

write.table(
    ss,
    file.path(out, "ptpn22_regional_ld.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
)

pos <- as.numeric(ss$position)
logp <- as.numeric(ss$negative_log10_p)

all_pos <- as.numeric(all_ss$position)
all_logp <- as.numeric(all_ss$negative_log10_p)

stopifnot(
    all(is.finite(logp)),
    all(is.finite(all_logp))
)

palette <- c(
    "#2166AC",
    "#67A9CF",
    "#1B9E77",
    "#F4A340",
    "#C62828"
)

ld_group <- cut(
    r2_lead,
    breaks = c(-1e-10, .2, .4, .6, .8, 1 + 1e-10),
    labels = FALSE
)

png(
    file.path(out, "ptpn22_regional_association.png"),
    width = 2400,
    height = 1600,
    res = 200
)

par(mar = c(5, 5, 4, 2), las = 1)

plot(
    all_pos / 1e6,
    all_logp,
    pch = 16,
    cex = .65,
    col = "grey75",
    xlim = (centre + c(-500000, 500000)) / 1e6,
    ylim = c(0, max(all_logp) * 1.12),
    xlab = "Chromosome 1 position (GRCh37, Mb)",
    ylab = expression(-log[10](italic(P))),
    main = "Rheumatoid arthritis GWAS | PTPN22 region"
)

points(
    pos / 1e6,
    logp,
    pch = 16,
    cex = .85,
    col = palette[ld_group]
)

abline(
    h = -log10(5e-8),
    lty = 2,
    col = "grey40"
)

points(
    pos[lead_index] / 1e6,
    logp[lead_index],
    pch = 23,
    bg = "#7026A8",
    col = "black",
    cex = 1.8
)

text(
    pos[lead_index] / 1e6,
    logp[lead_index],
    labels = "rs2476601",
    pos = 3,
    cex = .9
)

legend(
    "topright",
    legend = c(
        "r2: 0-0.2",
        "r2: 0.2-0.4",
        "r2: 0.4-0.6",
        "r2: 0.6-0.8",
        "r2: 0.8-1",
        "Not included in primary LD"
    ),
    col = c(palette, "grey75"),
    pch = 16,
    bty = "n",
    cex = .8
)

dev.off()

# Display subset selected evenly across genomic order.
# The saved LD matrix contains ALL primary matched SNPs.

ord <- order(pos, ss$variant_key)

idx <- unique(c(
    ord[unique(round(seq(
        1,
        length(ord),
        length.out = min(250, length(ord))
    )))],
    lead_index
))

idx <- idx[order(pos[idx], ss$variant_key[idx])]

heat <- R[idx, idx, drop = FALSE]^2

write.table(
    data.frame(
        display_index = seq_along(idx),
        variant_key = ss$variant_key[idx],
        position = pos[idx]
    ),
    file.path(out, "ld_heatmap_display_variants.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
)

png(
    file.path(out, "ptpn22_ld_heatmap.png"),
    width = 2000,
    height = 2000,
    res = 200
)

par(mar = c(5, 5, 4, 2), las = 1)

image(
    seq_along(idx),
    seq_along(idx),
    heat,
    col = colorRampPalette(
        c("white", "#FDBB84", "#B30000")
    )(100),
    zlim = c(0, 1),
    axes = FALSE,
    xlab = "Variants in genomic order",
    ylab = "Variants in genomic order",
    main = "PTPN22 regional LD (r-squared)"
)

axis(1)
axis(2)
box()

mtext(
    paste(
        length(idx),
        "displayed variants;",
        nrow(ss),
        "variants in full matrix"
    ),
    side = 3,
    line = .2,
    cex = .8
)

dev.off()

stats <- data.frame(
    metric = c(
        "reference_samples",
        "regional_variants",
        "matrix_rows",
        "matrix_columns",
        "maximum_asymmetry",
        "maximum_diagonal_error",
        "maximum_theoretical_rank",
        "lead_r_squared",
        "other_snps_r_squared_ge_0.8",
        "heatmap_displayed_variants"
    ),
    value = c(
        nrow(X),
        ncol(X),
        nrow(R),
        ncol(R),
        max(abs(R - t(R))),
        max(abs(diag(R) - 1)),
        min(nrow(X) - 1, ncol(X)),
        r2_lead[lead_index],
        sum(r2_lead >= .8) - 1,
        length(idx)
    )
)

write.table(
    stats,
    file.path(out, "ld_validation_statistics.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
)

writeLines(
    capture.output(sessionInfo()),
    file.path(out, "R_session_info.txt")
)

print(stats)

cat("PASS: Signed LD matrix validated.\n")
cat("PASS: Regional association plot generated.\n")
cat("PASS: Regional LD heatmap generated.\n")
