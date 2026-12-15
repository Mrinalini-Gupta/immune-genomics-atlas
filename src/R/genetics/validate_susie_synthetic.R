# Synthetic SuSiE-RSS smoke test.
# No human genotypes or real GWAS statistics used.

out <- Sys.getenv("IGA_OUTPUT")

library(susieR)

set.seed(20261215)

n <- 1500L
n_ref <- 503L
p <- 80L

causal <- c(18L, 63L)

keys <- sprintf("SNP_%03d", seq_len(p))

# Four independent blocks of correlated
# Gaussian predictors.

Sigma <- matrix(0, p, p)

for (block in 0:3) {

    i <- block * 20 + seq_len(20)

    Sigma[i, i] <- outer(
        seq_len(20),
        seq_len(20),
        function(a, b) 0.7^abs(a-b)
    )
}

stopifnot(
    min(eigen(
        Sigma,
        symmetric = TRUE,
        only.values = TRUE
    )$values) > 0
)

simulate_X <- function(n) {

    Z <- matrix(
        rnorm(n*p),
        nrow = n,
        ncol = p
    )

    X <- scale(Z %*% chol(Sigma))

    colnames(X) <- keys

    X
}

X <- simulate_X(n)

Xref <- simulate_X(n_ref)

beta_true <- numeric(p)

beta_true[causal] <- c(.32, -.30)

y <- as.numeric(
    scale(
        X %*% beta_true + rnorm(n)
    )
)

# Marginal univariate regression statistics.

bhat <- as.numeric(
    crossprod(X, y)/(n-1)
)

residual_ss <- sum(y^2) -
               (n-1)*bhat^2

shat <- sqrt(
    residual_ss / ((n-2)*(n-1))
)

z <- bhat/shat

R <- cor(X)
Rref <- cor(Xref)

stopifnot(
    all(is.finite(z)),
    all(shat > 0),
    identical(colnames(R), keys),
    identical(colnames(Rref), keys)
)

# Independently verify marginal regression statistics.

for (j in causal) {

    fit <- summary(lm(y ~ X[, j]))

    stopifnot(
        abs(fit$coefficients[2, 1] - bhat[j]) < 1e-10,
        abs(fit$coefficients[2, 2] - shat[j]) < 1e-10
    )
}

cat("PASS: Marginal regression statistics verified.\n")

write.table(
    data.frame(
        variant = keys,
        true_coefficient = beta_true,
        causal = seq_len(p) %in% causal,
        marginal_beta = bhat,
        marginal_se = shat,
        z_score = z
    ),
    file.path(out, "synthetic_summary_statistics.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

saveRDS(
    list(
        X = X,
        Xref = Xref,
        y = y,
        beta_true = beta_true,
        causal = causal,
        R = R,
        Rref = Rref
    ),
    file.path(out, "synthetic_inputs.rds")
)

cat("\n===== INDIVIDUAL-LEVEL SUSIE =====\n")

individual <- susie(
    X,
    y,
    L = 2,
    estimate_residual_variance = TRUE,
    max_iter = 1000,
    tol = 1e-8
)

cat("\n===== IN-SAMPLE SUSIE-RSS =====\n")

rss_in <- susie_rss(
    bhat = bhat,
    shat = shat,
    var_y = var(y),
    R = R,
    n = n,
    L = 2,
    estimate_residual_variance = TRUE,
    max_iter = 1000,
    tol = 1e-8
)

cat("\n===== EXTERNAL LD SUSIE-RSS =====\n")

fit_external <- function(s) {

    R_use <- (1-s)*Rref + s*diag(p)

    dimnames(R_use) <- list(keys, keys)

    susie_rss(
        z = z,
        R = R_use,
        n = n,
        L = 2,
        estimate_residual_variance = FALSE,
        max_iter = 1000,
        tol = 1e-8
    )
}

external_raw <- fit_external(0)
external_005 <- fit_external(.05)
external_011 <- fit_external(.1122)

fits <- list(
    individual = individual,
    rss_in_sample = rss_in,
    external_unregularised = external_raw,
    external_s_005 = external_005,
    external_s_01122 = external_011
)

cat("\n===== VALIDATE MODEL OUTPUTS =====\n")

for (name in names(fits)) {

    fit <- fits[[name]]

    stopifnot(
        length(fit$pip) == p,
        all(is.finite(fit$pip)),
        all(fit$pip >= 0),
        all(fit$pip <= 1 + 1e-10)
    )

    cat(
        name,
        "| converged:", fit$converged,
        "\n"
    )
}

stopifnot(
    isTRUE(individual$converged),
    isTRUE(rss_in$converged)
)

pip_difference <- max(
    abs(individual$pip - rss_in$pip)
)

cat(
    "Maximum individual versus in-sample RSS PIP difference:",
    pip_difference,
    "\n"
)

stopifnot(pip_difference < 1e-4)

cat("PASS: Individual-level and in-sample RSS agreement.\n")

summarise <- function(name, fit) {

    cs <- fit$sets$cs

    if (is.null(cs)) {
        cs <- list()
    }

    included <- unique(unlist(cs))

    top_two <- head(
        order(fit$pip, decreasing = TRUE),
        2
    )

    data.frame(
        method = name,
        converged = isTRUE(fit$converged),
        credible_sets = length(cs),
        causal_variants_in_credible_sets =
            sum(causal %in% included),
        causal_variants_in_top_two =
            sum(causal %in% top_two),
        causal_1_pip = fit$pip[causal[1]],
        causal_2_pip = fit$pip[causal[2]],
        highest_noncausal_pip =
            max(fit$pip[-causal])
    )
}

summary <- do.call(
    rbind,
    lapply(
        names(fits),
        function(name) {
            summarise(name, fits[[name]])
        }
    )
)

rownames(summary) <- NULL

print(summary)

stopifnot(
    summary$causal_variants_in_top_two[1] == 2,
    summary$causal_variants_in_top_two[2] == 2
)

write.table(
    summary,
    file.path(out, "model_comparison.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

pip_table <- data.frame(
    variant = keys,
    causal = seq_len(p) %in% causal
)

for (name in names(fits)) {

    pip_table[[name]] <- fits[[name]]$pip
}

write.table(
    pip_table,
    file.path(out, "synthetic_pip_comparison.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

cs_rows <- list()

for (name in names(fits)) {

    cs <- fits[[name]]$sets$cs

    if (length(cs)) {

        for (j in seq_along(cs)) {

            idx <- cs[[j]]

            cs_rows[[length(cs_rows)+1]] <-
                data.frame(
                    method = name,
                    credible_set = j,
                    variant = keys[idx],
                    causal = idx %in% causal
                )
        }
    }
}

stopifnot(length(cs_rows) > 0)

write.table(
    do.call(rbind, cs_rows),
    file.path(out, "credible_set_membership.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

saveRDS(
    fits,
    file.path(out, "synthetic_susie_fits.rds")
)

cat("\n===== GENERATE SYNTHETIC PIP FIGURE =====\n")

png(
    file.path(out, "synthetic_pip_validation.png"),
    width = 2400,
    height = 2400,
    res = 200
)

par(
    mfrow = c(5, 1),
    mar = c(3, 4, 2.5, 1),
    oma = c(1, 0, 2, 0)
)

for (name in names(fits)) {

    fit <- fits[[name]]

    plot(
        seq_len(p),
        fit$pip,
        type = "h",
        lwd = 2,
        ylim = c(0, 1.05),
        col = "#174A7E",
        xlab = "Synthetic variant index",
        ylab = "PIP",
        main = name
    )

    abline(
        v = causal,
        col = "#B91C1C",
        lty = 2
    )

    points(
        causal,
        fit$pip[causal],
        pch = 19,
        col = "#B91C1C"
    )
}

mtext(
    "Synthetic fine-mapping | Known causal predictors",
    outer = TRUE,
    side = 3,
    font = 2
)

dev.off()

write.table(
    data.frame(
        metric = c(
            "simulation_seed",
            "gwas_sample_size",
            "reference_sample_size",
            "variants",
            "true_causal_variants",
            "maximum_in_sample_pip_difference"
        ),
        value = c(
            20261215,
            n,
            n_ref,
            p,
            length(causal),
            pip_difference
        )
    ),
    file.path(out, "synthetic_validation_statistics.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

writeLines(
    capture.output(sessionInfo()),
    file.path(out, "R_session_info.txt")
)

cat("PASS: Synthetic fine-mapping smoke test completed.\n")
cat("Real-data fine-mapping remains on hold.\n")
