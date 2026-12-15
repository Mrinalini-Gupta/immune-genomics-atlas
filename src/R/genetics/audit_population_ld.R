# External LD population-composition sensitivity.
# No causal inference or automatic variant exclusions.

input <- Sys.getenv("IGA_INPUT")
diagnostics <- Sys.getenv("IGA_DIAGNOSTICS")
raw <- Sys.getenv("IGA_RAW")
out <- Sys.getenv("IGA_OUTPUT")

X <- readRDS(
    file.path(input, "regional_genotype_matrix.rds")
)

R <- readRDS(
    file.path(input, "ld_matrix.rds")
)

ss <- read.delim(
    file.path(input, "ptpn22_region_matched.tsv"),
    colClasses = "character",
    check.names = FALSE
)

previous <- read.delim(
    file.path(diagnostics, "variant_consistency.tsv"),
    check.names = FALSE
)

stats <- read.delim(
    file.path(diagnostics, "readiness_statistics.tsv")
)

s_hat <- stats$value[
    stats$metric == "estimated_null_regularisation"
]

header <- strsplit(
    readLines(
        file.path(input, "regional_alt_dosages.tsv"),
        n = 1
    ),
    "\t",
    fixed = TRUE
)[[1]]

samples <- header[-1]

panel <- read.delim(
    file.path(
        raw,
        "integrated_call_samples_v3.20130502.ALL.panel"
    ),
    check.names = FALSE
)

sample_index <- match(samples, panel$sample)

stopifnot(
    !anyNA(sample_index),
    length(samples) == 503,
    !anyDuplicated(samples),
    identical(dim(X), c(503L, 2197L)),
    identical(colnames(X), ss$variant_key),
    identical(previous$variant_key, ss$variant_key),
    all(panel$super_pop[sample_index] == "EUR"),
    all(ss$effect_allele == ss$alternate_allele),
    all(X %in% c(0, 1, 2)),
    all(is.finite(X))
)

if (!is.null(rownames(X))) {
    stopifnot(identical(rownames(X), samples))
}

pop <- panel$pop[sample_index]

expected <- c(
    CEU = 99,
    FIN = 99,
    GBR = 91,
    IBS = 107,
    TSI = 107
)

observed <- table(pop)

stopifnot(
    identical(
        as.integer(observed[names(expected)]),
        as.integer(expected)
    )
)

print(observed)

z <- as.numeric(ss$beta) /
     as.numeric(ss$standard_error)

lead <- match(
    "1:114377568:A:G",
    ss$variant_key
)

stopifnot(!is.na(lead))

# Woodbury identity:
#
# C = sI + (1-s)R
# R = crossprod(Z)/(n-1)
#
# B = sqrt((1-s)/(s*(n-1))) * Z
#
# inverse(C) =
# (I - B' inverse(I + BB') B) / s
#
# This reduces the main matrix factorisation
# to the number of reference individuals.

conditional <- function(G, z, s) {

    stopifnot(
        s > 0,
        s < 1,
        ncol(G) == length(z)
    )

    Z <- scale(G)

    stopifnot(all(is.finite(Z)))

    B <- Z * sqrt(
        (1-s) / (s * (nrow(G)-1))
    )

    A <- diag(nrow(B)) + tcrossprod(B)

    U <- chol(A)

    W <- forwardsolve(t(U), B)

    qdiag <- (
        1 - colSums(W^2)
    ) / s

    qz <- as.numeric(
        (
            z - crossprod(
                W,
                W %*% z
            )
        ) / s
    )

    stopifnot(all(qdiag > 0))

    list(
        predicted = z - qz/qdiag,
        residual = qz/sqrt(qdiag),
        conditional_sd = sqrt(1/qdiag)
    )
}

cat("\n===== INDEPENDENT NUMERICAL VALIDATION =====\n")

fixture <- matrix(
    c(
        0, 1, 2,
        1, 0, 1,
        2, 1, 0,
        0, 2, 1,
        1, 1, 2
    ),
    ncol = 3,
    byrow = TRUE
)

fixture_z <- c(1, -2, 0.5)

fixture_s <- 0.1

C <- (
    (1-fixture_s)*cor(fixture) +
    fixture_s*diag(3)
)

Q <- solve(C)

direct <- as.numeric(
    Q %*% fixture_z
) / sqrt(diag(Q))

test <- conditional(
    fixture,
    fixture_z,
    fixture_s
)

stopifnot(
    max(abs(test$residual-direct)) < 1e-10
)

full <- conditional(X, z, s_hat)

full_error <- max(
    abs(
        full$residual -
        previous$standardized_residual
    )
)

stopifnot(full_error < 1e-7)

cat("PASS: Synthetic direct-inverse comparison.\n")
cat("PASS: Previous full-panel residuals reproduced.\n")
cat("Maximum difference:", full_error, "\n")

cat("\n===== DEFINE POPULATION SUBSETS =====\n")

panels <- list(
    EUR_full = seq_len(nrow(X))
)

for (p in names(expected)) {

    panels[[paste0("without_", p)]] <-
        which(pop != p)
}

# Use the same polymorphic SNP subset in every
# population comparison.
# Variants becoming monomorphic are documented,
# not removed from the original regional matrix.

polymorphic <- vapply(
    panels,
    function(i) {

        G <- X[i, , drop = FALSE]

        colSums(G) > 0 &
        colSums(G) < 2*nrow(G)
    },
    logical(ncol(X))
)

keep <- apply(polymorphic, 1, all)

stopifnot(keep[lead])

keys <- ss$variant_key[keep]

excluded <- data.frame(
    variant_key = ss$variant_key[!keep],
    polymorphic[!keep, , drop = FALSE],
    check.names = FALSE
)

write.table(
    excluded,
    file.path(out, "monomorphic_subset_variants.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

G <- X[, keep, drop = FALSE]

z_sub <- z[keep]

lead_sub <- match(
    ss$variant_key[lead],
    keys
)

cat("Original variants:", ncol(X), "\n")
cat("Comparable variants:", ncol(G), "\n")
cat("Subset-specific monomorphic variants:",
    sum(!keep), "\n")

cat("\n===== RUN POPULATION SENSITIVITY =====\n")

results <- list()
residuals <- list()
lead_correlations <- list()

for (name in names(panels)) {

    i <- panels[[name]]

    P <- G[i, , drop = FALSE]

    fit <- conditional(P, z_sub, s_hat)

    fixed <- conditional(P, z_sub, 0.05)

    r <- as.numeric(
        cor(P, P[, lead_sub])
    )

    residuals[[name]] <- fit$residual

    lead_correlations[[name]] <- r

    results[[name]] <- data.frame(
        panel = name,
        samples = nrow(P),
        variants = ncol(P),
        regularisation = s_hat,
        residual_rms = sqrt(
            mean(fit$residual^2)
        ),
        flagged_at_fitted_s = sum(
            abs(fit$residual) > 4
        ),
        flagged_at_fixed_s_005 = sum(
            abs(fixed$residual) > 4
        ),
        maximum_absolute_residual = max(
            abs(fit$residual)
        ),
        lead_residual =
            fit$residual[lead_sub],
        variants_r2_ge_08 =
            sum(r^2 >= 0.8) - 1,
        lead_correlation_change_rms = sqrt(
            mean(
                (
                    r -
                    lead_correlations[["EUR_full"]]
                )^2
            )
        )
    )

    cat("PASS:", name, "\n")
}

summary <- do.call(rbind, results)

rownames(summary) <- NULL

print(summary)

write.table(
    summary,
    file.path(out, "population_sensitivity.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

residual_matrix <- do.call(
    cbind,
    residuals
)

r_matrix <- do.call(
    cbind,
    lead_correlations
)

flag_matrix <- abs(residual_matrix) > 4

baseline <- flag_matrix[, "EUR_full"]

persistent <- rowSums(flag_matrix) ==
              ncol(flag_matrix)

ever_flagged <- rowSums(flag_matrix) > 0

result <- data.frame(
    variant_key = keys,
    rsid = ss$rsid[keep],
    position = as.numeric(ss$position[keep]),
    observed_z = z_sub,
    reference_maf =
        as.numeric(ss$reference_maf[keep]),
    panels_flagged = rowSums(flag_matrix),
    consistently_flagged = persistent,
    original_full_matrix_flagged =
        abs(previous$standardized_residual[keep]) > 4,
    residual_matrix,
    check.names = FALSE
)

write.table(
    result,
    file.path(out, "variant_population_sensitivity.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

write.table(
    result[ever_flagged, ],
    file.path(out, "population_sensitive_outliers.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

write.table(
    result[persistent, ],
    file.path(out, "persistent_outliers.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

cat("\n===== LEAD SNP LD STABILITY =====\n")

ld_summary <- data.frame(
    variant_key = keys,
    position = result$position,
    rsid = result$rsid,
    minimum_r = apply(r_matrix, 1, min),
    maximum_r = apply(r_matrix, 1, max),
    minimum_r2 = apply(r_matrix^2, 1, min),
    maximum_r2 = apply(r_matrix^2, 1, max),
    r_matrix,
    check.names = FALSE
)

write.table(
    ld_summary,
    file.path(out, "lead_ld_population_sensitivity.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

print(
    ld_summary[
        ld_summary$EUR_full^2 >= .8,
        c(
            "variant_key",
            "rsid",
            "minimum_r2",
            "maximum_r2"
        )
    ]
)

cat("\n===== GENERATE FIGURES =====\n")

png(
    file.path(out, "population_outlier_counts.png"),
    width = 2200,
    height = 1500,
    res = 180
)

par(mar = c(8, 5, 4, 2), las = 2)

barplot(
    t(as.matrix(summary[, c(
        "flagged_at_fitted_s",
        "flagged_at_fixed_s_005"
    )])),
    beside = TRUE,
    names.arg = summary$panel,
    col = c("#174A7E", "#159D89"),
    border = NA,
    ylim = c(
        0,
        1.3*max(
            summary$flagged_at_fixed_s_005,
            summary$flagged_at_fitted_s
        )
    ),
    main = "Reference population sensitivity",
    ylab = "Variants with |residual| > 4"
)

legend(
    "topright",
    legend = c(
        "Fitted regularisation",
        "Fixed s = 0.05"
    ),
    fill = c("#174A7E", "#159D89"),
    bty = "n"
)

dev.off()

png(
    file.path(out, "lead_ld_stability.png"),
    width = 2400,
    height = 1600,
    res = 200
)

par(mar = c(5, 5, 4, 2))

plot(
    result$position/1e6,
    r_matrix[, "EUR_full"]^2,
    pch = 16,
    cex = .65,
    col = "#174A7E",
    ylim = c(0, 1.05),
    xlab = "Chromosome 1 position (GRCh37, Mb)",
    ylab = expression(r^2),
    main = "PTPN22 | Lead-SNP LD across population subsets"
)

segments(
    result$position/1e6,
    ld_summary$minimum_r2,
    result$position/1e6,
    ld_summary$maximum_r2,
    col = adjustcolor("#D97706", alpha.f = .5)
)

points(
    result$position/1e6,
    r_matrix[, "EUR_full"]^2,
    pch = 16,
    cex = .55,
    col = "#174A7E"
)

legend(
    "topright",
    legend = c(
        "Full EUR",
        "Range across reference subsets"
    ),
    col = c("#174A7E", "#D97706"),
    pch = c(16, NA),
    lty = c(NA, 1),
    bty = "n"
)

dev.off()

final <- data.frame(
    metric = c(
        "original_variants",
        "comparable_variants",
        "subset_monomorphic_variants",
        "panels_compared",
        "baseline_flagged",
        "flagged_in_any_panel",
        "flagged_in_every_panel",
        "original_residual_reproduction_error",
        "individuals_permanently_removed",
        "variants_permanently_removed"
    ),
    value = c(
        ncol(X),
        ncol(G),
        sum(!keep),
        length(panels),
        sum(baseline),
        sum(ever_flagged),
        sum(persistent),
        full_error,
        0,
        0
    )
)

print(final)

write.table(
    final,
    file.path(out, "sensitivity_statistics.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

writeLines(
    capture.output(sessionInfo()),
    file.path(out, "R_session_info.txt")
)

cat("PASS: Population sensitivity completed.\n")
