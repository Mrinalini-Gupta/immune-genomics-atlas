# Dataset-specific external LD compatibility diagnostics.
# No causal inference or posterior probabilities.

input <- Sys.getenv("IGA_INPUT")
out <- Sys.getenv("IGA_OUTPUT")

lead <- "1:114377568:A:G"

R <- readRDS(file.path(input, "ld_matrix.rds"))

X <- readRDS(
    file.path(input, "regional_genotype_matrix.rds")
)

ss <- read.delim(
    file.path(input, "ptpn22_region_matched.tsv"),
    colClasses = "character",
    check.names = FALSE
)

stopifnot(
    identical(dim(R), c(2197L, 2197L)),
    identical(dim(X), c(503L, 2197L)),
    identical(rownames(R), ss$variant_key),
    identical(colnames(R), ss$variant_key),
    identical(colnames(X), ss$variant_key),
    !anyDuplicated(ss$variant_key),
    all(ss$effect_allele == ss$alternate_allele),
    all(ss$other_allele == ss$reference_allele),
    all(is.finite(R)),
    max(abs(R - t(R))) < 1e-10,
    max(abs(diag(R) - 1)) < 1e-10
)

beta <- as.numeric(ss$beta)
se <- as.numeric(ss$standard_error)
z <- beta / se
pos <- as.numeric(ss$position)

stopifnot(
    all(is.finite(z)),
    all(se > 0),
    max(abs(z - as.numeric(ss$z_score))) < 1e-10
)

lead_index <- match(lead, ss$variant_key)

stopifnot(!is.na(lead_index))

cat("PASS: Variant order and effect alleles verified.\n")

cat("\n===== LD EIGENVALUE DECOMPOSITION =====\n")

E <- eigen(R, symmetric = TRUE)

raw_eigenvalues <- E$values

U <- E$vectors

stopifnot(min(raw_eigenvalues) > -1e-8)

# Clip only negligible floating-point negative eigenvalues.
d <- pmax(raw_eigenvalues, 0)

rank_tol <- 1e-8

keep <- d > rank_tol

numerical_rank <- sum(keep)

stopifnot(
    numerical_rank <= 502,
    numerical_rank > 0
)

condition_nonzero <- (
    max(d) / min(d[keep])
)

effective_rank <- (
    sum(d)^2 / sum(d^2)
)

z_projection <- as.numeric(
    crossprod(U, z)
)

null_fraction <- (
    sum(z_projection[!keep]^2) /
    sum(z_projection^2)
)

stopifnot(
    null_fraction >= 0,
    null_fraction <= 1 + 1e-10
)

cat("Numerical rank:", numerical_rank, "\n")
cat("Null-space dimensions:", sum(!keep), "\n")
cat("Minimum raw eigenvalue:", min(raw_eigenvalues), "\n")
cat("Effective rank:", effective_rank, "\n")
cat("Null-space Z-score energy fraction:", null_fraction, "\n")

write.table(
    data.frame(
        index = seq_along(d),
        eigenvalue = raw_eigenvalues,
        retained_numerical_dimension = keep
    ),
    file.path(out, "ld_eigenvalues.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

cat("\n===== REGULARISED NULL MODEL =====\n")

# Model:
# z ~ N(0, C_s)
# C_s = (1-s)*R + s*I
#
# This is a diagnostic null model, not a model of
# the true association architecture of this region.

objective <- function(s) {

    stopifnot(s > 0, s <= 1)

    variances <- (1-s)*d + s

    0.5 * sum(
        log(variances) +
        z_projection^2 / variances
    )
}

opt <- optimize(
    objective,
    interval = c(1e-6, 1)
)

candidates <- c(1e-6, opt$minimum, 1)

s_hat <- candidates[
    which.min(vapply(
        candidates,
        objective,
        numeric(1)
    ))
]

cat("Estimated null-model regularisation:", s_hat, "\n")

# Conditional predictions using the precision matrix.
#
# Q = inverse(C_s)
# E(z_j | z_-j) = z_j - (Qz)_j / Q_jj
# Var(z_j | z_-j) = 1 / Q_jj

conditional_predictions <- function(
    values,
    vectors,
    observed,
    s
) {

    variances <- (1-s)*values + s

    stopifnot(all(variances > 0))

    projection <- as.numeric(
        crossprod(vectors, observed)
    )

    qz <- as.numeric(
        vectors %*% (projection / variances)
    )

    qdiag <- as.numeric(
        (vectors^2) %*% (1 / variances)
    )

    stopifnot(all(qdiag > 0))

    predicted <- observed - qz / qdiag

    conditional_sd <- sqrt(1 / qdiag)

    standardized <- qz / sqrt(qdiag)

    data.frame(
        observed_z = observed,
        predicted_z = predicted,
        conditional_sd = conditional_sd,
        standardized_residual = standardized
    )
}

cat("\n===== INDEPENDENT SYNTHETIC VALIDATION =====\n")

fixture <- matrix(
    c(
        1, .6, .2,
        .6, 1, .3,
        .2, .3, 1
    ),
    nrow = 3,
    byrow = TRUE
)

fixture_z <- c(1.2, -.8, 2)

fixture_s <- .1

fixture_e <- eigen(
    fixture,
    symmetric = TRUE
)

calculated <- conditional_predictions(
    fixture_e$values,
    fixture_e$vectors,
    fixture_z,
    fixture_s
)

fixture_cov <- (
    (1-fixture_s)*fixture +
    fixture_s*diag(3)
)

for (j in 1:3) {

    others <- setdiff(1:3, j)

    direct_prediction <- as.numeric(
        fixture_cov[j, others] %*%
        solve(
            fixture_cov[others, others],
            fixture_z[others]
        )
    )

    direct_variance <- as.numeric(
        fixture_cov[j, j] -
        fixture_cov[j, others] %*%
        solve(
            fixture_cov[others, others],
            fixture_cov[others, j]
        )
    )

    stopifnot(
        abs(
            direct_prediction -
            calculated$predicted_z[j]
        ) < 1e-10,
        abs(
            direct_variance -
            calculated$conditional_sd[j]^2
        ) < 1e-10
    )
}

cat("PASS: Conditional predictions independently validated.\n")

cat("\n===== REGULARISATION SENSITIVITY =====\n")

grid <- sort(unique(c(
    .001, .005, .01, .025,
    .05, .1, .2, .5, 1,
    s_hat
)))

sensitivity <- do.call(
    rbind,
    lapply(grid, function(s) {

        result <- conditional_predictions(
            d, U, z, s
        )

        data.frame(
            regularisation = s,
            null_objective = objective(s),
            residual_rms = sqrt(mean(
                result$standardized_residual^2
            )),
            max_absolute_residual = max(abs(
                result$standardized_residual
            )),
            abs_residual_gt_4 = sum(
                abs(result$standardized_residual) > 4
            ),
            prediction_correlation = if (
                sd(result$predicted_z) > 1e-10
            ) {
                cor(z, result$predicted_z)
            } else {
                NA_real_
            }
        )
    })
)

write.table(
    sensitivity,
    file.path(out, "regularisation_sensitivity.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

print(sensitivity)

# Evaluate conditional predictions at both the fitted
# regularisation and a fixed 0.05 sensitivity setting.

fitted <- conditional_predictions(
    d, U, z, s_hat
)

fixed <- conditional_predictions(
    d, U, z, .05
)

r_lead <- R[, lead_index]

# Descriptive single-signal approximation.
# Not a formal conditional association analysis.

single_signal <- r_lead * z[lead_index]

result <- data.frame(
    variant_key = ss$variant_key,
    rsid = ss$rsid,
    position = pos,
    beta = beta,
    standard_error = se,
    observed_z = z,
    r_with_lead = r_lead,
    r2_with_lead = r_lead^2,
    single_signal_predicted_z = single_signal,
    single_signal_residual = z - single_signal,
    conditional_predicted_z = fitted$predicted_z,
    conditional_sd = fitted$conditional_sd,
    standardized_residual =
        fitted$standardized_residual,
    residual_fixed_s_005 =
        fixed$standardized_residual
)

stopifnot(
    all(is.finite(
        result$standardized_residual
    ))
)

write.table(
    result,
    file.path(out, "variant_consistency.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

ord <- order(
    abs(result$standardized_residual),
    decreasing = TRUE
)

write.table(
    head(result[ord, ], 30),
    file.path(out, "top_30_inconsistent_variants.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

cat("\n===== TOP DIAGNOSTIC OUTLIERS =====\n")

print(
    head(
        result[ord, c(
            "variant_key",
            "rsid",
            "observed_z",
            "conditional_predicted_z",
            "standardized_residual"
        )],
        10
    )
)

cat("\n===== GENERATE DIAGNOSTIC FIGURES =====\n")

png(
    file.path(out, "ld_eigenvalue_spectrum.png"),
    width = 2400,
    height = 1600,
    res = 200
)

par(mar = c(5, 5, 4, 2), las = 1)

plot(
    seq_along(d),
    log10(pmax(d, 1e-14)),
    type = "l",
    lwd = 2,
    col = "#174A7E",
    xlab = "Ordered eigenvalue index",
    ylab = "log10 eigenvalue (floor at 1e-14)",
    main = "PTPN22 | LD eigenvalue spectrum"
)

abline(
    v = numerical_rank,
    col = "#B91C1C",
    lty = 2
)

abline(
    h = log10(rank_tol),
    col = "grey50",
    lty = 3
)

legend(
    "topright",
    legend = paste("Numerical rank:", numerical_rank),
    lty = 2,
    col = "#B91C1C",
    bty = "n"
)

dev.off()

png(
    file.path(out, "observed_expected_z.png"),
    width = 2400,
    height = 1800,
    res = 200
)

par(mfrow = c(1, 2), mar = c(5, 5, 4, 2))

for (setting in list(
    list(
        prediction = fitted,
        label = paste("Estimated s =", signif(s_hat, 3))
    ),
    list(
        prediction = fixed,
        label = "Fixed s = 0.05"
    )
)) {

    pred <- setting$prediction

    flagged <- abs(pred$standardized_residual) > 4

    limits <- range(
        c(z, pred$predicted_z)
    )

    plot(
        pred$predicted_z,
        z,
        xlim = limits,
        ylim = limits,
        asp = 1,
        pch = 16,
        cex = .6,
        col = ifelse(
            flagged,
            "#B91C1C",
            "#2166AC"
        ),
        xlab = "Conditionally predicted Z",
        ylab = "Observed GWAS Z",
        main = setting$label
    )

    abline(
        a = 0, b = 1,
        lty = 2,
        col = "grey40"
    )

    points(
        pred$predicted_z[lead_index],
        z[lead_index],
        pch = 23,
        bg = "#7026A8",
        cex = 1.5
    )
}

dev.off()

png(
    file.path(out, "regional_z_consistency.png"),
    width = 2400,
    height = 1800,
    res = 200
)

par(mfrow = c(2, 1), mar = c(4, 5, 3, 2))

plot(
    pos / 1e6,
    z,
    pch = 16,
    cex = .6,
    col = "#174A7E",
    xlab = "GRCh37 position (Mb)",
    ylab = "Z-score",
    main = "Observed versus lead-only predicted signal"
)

points(
    pos / 1e6,
    single_signal,
    pch = 1,
    cex = .6,
    col = "#D97706"
)

legend(
    "topright",
    legend = c(
        "Observed",
        "Lead-only approximation"
    ),
    pch = c(16, 1),
    col = c("#174A7E", "#D97706"),
    bty = "n"
)

plot(
    pos / 1e6,
    fitted$standardized_residual,
    pch = 16,
    cex = .6,
    col = ifelse(
        abs(fitted$standardized_residual) > 4,
        "#B91C1C",
        "#2166AC"
    ),
    xlab = "GRCh37 position (Mb)",
    ylab = "Standardized residual",
    main = "Conditional Z-score consistency"
)

abline(h = 0, col = "grey50")
abline(h = c(-4, 4), lty = 2, col = "#B91C1C")

dev.off()

cat("\n===== FINE-MAPPING READINESS SUMMARY =====\n")

stats <- data.frame(
    metric = c(
        "reference_samples",
        "variants",
        "numerical_rank",
        "null_space_dimensions",
        "effective_rank",
        "nonzero_condition_number",
        "minimum_raw_eigenvalue",
        "null_space_z_energy_fraction",
        "estimated_null_regularisation",
        "lead_z_score",
        "absolute_residual_gt_4",
        "absolute_residual_gt_4_fixed_s_005",
        "maximum_absolute_residual",
        "lead_standardized_residual",
        "other_variants_r2_ge_0.8"
    ),
    value = c(
        nrow(X),
        ncol(X),
        numerical_rank,
        sum(!keep),
        effective_rank,
        condition_nonzero,
        min(raw_eigenvalues),
        null_fraction,
        s_hat,
        z[lead_index],
        sum(abs(fitted$standardized_residual) > 4),
        sum(abs(fixed$standardized_residual) > 4),
        max(abs(fitted$standardized_residual)),
        fitted$standardized_residual[lead_index],
        sum(r_lead^2 >= .8) - 1
    )
)

print(stats)

write.table(
    stats,
    file.path(out, "readiness_statistics.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

writeLines(
    capture.output(sessionInfo()),
    file.path(out, "R_session_info.txt")
)

susie_available <- requireNamespace(
    "susieR",
    quietly = TRUE
)

writeLines(
    if (susie_available) {
        as.character(packageVersion("susieR"))
    } else {
        "not_installed"
    },
    file.path(out, "susieR_availability.txt")
)

cat("SuSiE-R package available:", susie_available, "\n")

cat("PASS: All diagnostic computations completed.\n")
cat("Scientific compatibility review: PENDING\n")
cat("Fine-mapping: NOT STARTED\n")
