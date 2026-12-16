out <- Sys.getenv("IGA_OUT")
syn <- Sys.getenv("IGA_SYN")
root <- Sys.getenv("IGA_ROOT")

lib <- Sys.getenv("IGA_COLOC_LIBRARY")

.libPaths(c(lib, .Library), include.site = FALSE)

pinned <- renv::lockfile_read(
    file.path(root, "environments/r-coloc/renv.lock")
)

stopifnot(
    getRversion() == package_version(pinned$R$Version),
    length(pinned$Packages) == 41
)

for (name in names(pinned$Packages)) {

    expected <- file.path(lib, name)

    stopifnot(
        file.exists(file.path(expected, "DESCRIPTION")),
        packageVersion(name, lib.loc = lib) ==
            package_version(pinned$Packages[[name]]$Version),
        normalizePath(find.package(name)) ==
            normalizePath(expected)
    )
}

cat("PASS: All 41 locked packages verified.\n")


library(coloc)

stopifnot(
    packageVersion("coloc") == package_version("5.2.3")
)

options(digits = 17)

inputs <- read.delim(
    file.path(syn, "run1/synthetic_summary_statistics.tsv")
)

expected <- read.delim(
    file.path(syn, "run1/prior_sensitivity.tsv")
)

conditional <- read.delim(
    file.path(out, "python_conditional_h4.tsv")
)

hypotheses <- paste0("H", 0:4)
official_names <- paste0("PP.H", 0:4, ".abf")

stopifnot(
    nrow(inputs) == 480,
    nrow(expected) == 42,
    nrow(conditional) == 480
)

results <- vector("list", nrow(expected))
variant_results <- vector("list", nrow(expected))
warnings_seen <- character()

for (i in seq_len(nrow(expected))) {

    reference <- expected[i, ]

    data <- inputs[
        inputs$scenario == reference$scenario,
    ]

    stopifnot(
        nrow(data) == 80,
        !anyDuplicated(data$variant)
    )

    d1 <- list(
        beta = data$beta1,
        varbeta = data$se1^2,
        snp = data$variant,
        type = "quant",
        sdY = 1
    )

    d2 <- list(
        beta = data$beta2,
        varbeta = data$se2^2,
        snp = data$variant,
        type = "quant",
        sdY = 1
    )

    fit <- withCallingHandlers(

        coloc::coloc.abf(
            dataset1 = d1,
            dataset2 = d2,
            p1 = reference$p1,
            p2 = reference$p2,
            p12 = reference$p12
        ),

        warning = function(w) {

            warnings_seen <<- c(
                warnings_seen,
                paste(
                    reference$scenario,
                    reference$p12,
                    conditionMessage(w)
                )
            )

            invokeRestart("muffleWarning")
        }
    )

    stopifnot(
        fit$summary[["nsnps"]] == 80
    )

    observed <- as.numeric(
        fit$summary[official_names]
    )

    target <- as.numeric(
        unlist(reference[hypotheses])
    )

    error <- max(abs(observed - target))

    stopifnot(
        all(is.finite(observed)),
        abs(sum(observed) - 1) < 1e-10,
        error < 1e-8
    )

    python_snp <- conditional[
        conditional$scenario == reference$scenario,
    ]

    official_snp <- fit$results

    stopifnot(
        !anyDuplicated(official_snp$snp),
        setequal(official_snp$snp, python_snp$variant)
    )

    ordering <- match(
        official_snp$snp,
        python_snp$variant
    )

    snp_error <- max(abs(
        official_snp$SNP.PP.H4 -
        python_snp$conditional_h4[ordering]
    ))

    stopifnot(
        is.finite(snp_error),
        snp_error < 1e-8,
        abs(sum(official_snp$SNP.PP.H4) - 1) < 1e-10
    )

    results[[i]] <- data.frame(
        scenario = reference$scenario,
        p1 = reference$p1,
        p2 = reference$p2,
        p12 = reference$p12,
        H0 = observed[1],
        H1 = observed[2],
        H2 = observed[3],
        H3 = observed[4],
        H4 = observed[5],
        hypothesis_error = error,
        conditional_snp_error = snp_error
    )

    variant_results[[i]] <- data.frame(
        scenario = reference$scenario,
        p12 = reference$p12,
        variant = official_snp$snp,
        python_conditional_h4 =
            python_snp$conditional_h4[ordering],
        official_conditional_h4 =
            official_snp$SNP.PP.H4
    )

    cat(
        "PASS:", reference$scenario,
        "| p12:", reference$p12,
        "| hypothesis error:", error,
        "| SNP error:", snp_error, "\n"
    )
}

comparison <- do.call(rbind, results)
snp_comparison <- do.call(rbind, variant_results)

stopifnot(
    nrow(comparison) == 42,
    nrow(snp_comparison) == 3360
)

write.table(
    comparison,
    file.path(out, "official_posterior_comparison.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

write.table(
    snp_comparison,
    file.path(out, "official_snp_comparison.tsv"),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

writeLines(
    unique(warnings_seen),
    file.path(out, "coloc_warnings.txt")
)

# Preserve the original dependency records.

lock <- renv::lockfile_read(
    file.path(root, "environments/r-susie/renv.lock")
)

base_packages <- rownames(
    installed.packages(
        lib.loc = .Library,
        priority = "base"
    )
)

package_dirs <- list.dirs(
    lib,
    recursive = FALSE,
    full.names = TRUE
)

for (path in package_dirs) {

    desc <- file.path(path, "DESCRIPTION")
    stopifnot(file.exists(desc))

    metadata <- read.dcf(desc)
    name <- metadata[1, "Package"]
    version <- metadata[1, "Version"]

    if (name %in% names(lock$Packages)) {

        stopifnot(
            package_version(version) ==
            package_version(lock$Packages[[name]]$Version)
        )

    } else {

        record <- renv::snapshot(description = desc)

        stopifnot(record$Package == name)

        lock$Packages[[name]] <- record

        cat("NEW LOCK RECORD:", name, version, "\n")
    }
}

# Verify that every observed non-base namespace is
# physically located in the new coloc library.

for (name in setdiff(loadedNamespaces(), base_packages)) {

    if (name == "base") next

    stopifnot(name %in% names(lock$Packages))

    actual <- getNamespaceInfo(
        asNamespace(name), "path"
    )

    stopifnot(
        normalizePath(actual) ==
        normalizePath(file.path(lib, name))
    )
}

lock$Packages <- lock$Packages[
    sort(names(lock$Packages))
]

renv::lockfile_write(
    lock,
    file = file.path(out, "renv.lock")
)

writeLines(
    capture.output(sessionInfo()),
    file.path(out, "R_session_info.txt")
)

cat("\n===== FINAL COMPARISON =====\n")

cat("Configurations:", nrow(comparison), "\n")

cat("Variant-level comparisons:",
    nrow(snp_comparison), "\n")

cat("Maximum hypothesis difference:",
    max(comparison$hypothesis_error), "\n")

cat("Maximum conditional SNP difference:",
    max(comparison$conditional_snp_error), "\n")

cat("Locked packages:", length(lock$Packages), "\n")

cat("PASS: Official coloc comparison.\n")
cat("PASS: Runtime namespace isolation.\n")
