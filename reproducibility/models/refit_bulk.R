options(warn = 1, digits = 17)

args <- commandArgs(trailingOnly = TRUE)

stopifnot(length(args) == 2)

input_root <- normalizePath(
    args[1],
    mustWork = TRUE
)

output <- args[2]

stopifnot(!file.exists(output))

dir.create(output, recursive = TRUE)
dir.create(file.path(output, "local"))

lib <- Sys.getenv("IGA_R_LIBRARY", "")

if (nzchar(lib)) {

    stopifnot(dir.exists(lib))

    .libPaths(
        c(lib, .Library),
        include.site = FALSE
    )
}

suppressPackageStartupMessages({
    library(edgeR)
    library(limma)
    library(DESeq2)
})

expected_versions <- c(
    edgeR = "5.0.0",
    limma = "4.0.0",
    DESeq2 = "1.54.0"
)

for (p in names(expected_versions)) {

    observed <- as.character(
        packageVersion(p)
    )

    stopifnot(
        observed == expected_versions[[p]]
    )

    cat(p, observed, "\n")
}

locate <- function(name) {

    p <- file.path(input_root, name)

    stopifnot(file.exists(p))

    p
}

save_table <- function(x, name) {

    write.table(
        x,
        file.path(output, name),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE,
        na = "NA"
    )
}

input <- readRDS(
    locate("primary_model_inputs.rds")
)

dge <- input$dge
model_design <- input$design

genes <- rownames(dge$counts)

stopifnot(
    identical(
        dim(dge$counts),
        c(20177L, 165L)
    ),
    all(is.finite(dge$counts)),
    all(dge$counts >= 0),
    !anyDuplicated(genes),
    !anyDuplicated(colnames(dge$counts)),
    identical(
        rownames(model_design),
        colnames(dge$counts)
    ),
    qr(model_design)$rank == 4,
    identical(
        colnames(model_design),
        c(
            "(Intercept)",
            "age10",
            "sexM",
            "case"
        )
    )
)

checks <- list()

compare <- function(
    fresh,
    reference,
    method,
    threshold,
    expected_discoveries
) {

    stopifnot(
        !anyDuplicated(fresh$gene_id),
        !anyDuplicated(reference$gene_id),
        setequal(
            fresh$gene_id,
            reference$gene_id
        ),
        nrow(fresh) == 20177
    )

    reference <- reference[
        match(
            fresh$gene_id,
            reference$gene_id
        ),
    ]

    stopifnot(
        identical(
            fresh$gene_id,
            reference$gene_id
        )
    )

    numeric_fields <- c(
        "log2FC",
        "pvalue",
        "FDR"
    )

    differences <- numeric(3)

    for (i in seq_along(numeric_fields)) {

        field <- numeric_fields[i]

        x <- fresh[[field]]
        y <- reference[[field]]

        stopifnot(
            identical(
                is.na(x),
                is.na(y)
            ),
            all(is.finite(x[!is.na(x)])),
            all(is.finite(y[!is.na(y)]))
        )

        available <- !is.na(x)

        stopifnot(any(available))

        differences[i] <- max(
            abs(
                x[available] -
                y[available]
            )
        )
    }

    stopifnot(
        all(
            fresh$pvalue[!is.na(fresh$pvalue)] >= 0
        ),
        all(
            fresh$pvalue[!is.na(fresh$pvalue)] <= 1
        ),
        all(
            fresh$FDR[!is.na(fresh$FDR)] >= 0
        ),
        all(
            fresh$FDR[!is.na(fresh$FDR)] <= 1
        )
    )

    fresh_set <- fresh$gene_id[
        !is.na(fresh$FDR) &
        fresh$FDR < .05
    ]

    reference_set <- reference$gene_id[
        !is.na(reference$FDR) &
        reference$FDR < .05
    ]

    same <- setequal(
        fresh_set,
        reference_set
    )

    passed <- (
        same &&
        length(fresh_set) ==
            expected_discoveries &&
        length(reference_set) ==
            expected_discoveries &&
        differences[1] <= 1e-7 &&
        differences[2] <= 1e-8 &&
        differences[3] <= 1e-8
    )

    result <- data.frame(
        method = method,
        minimum_log2FC = threshold,
        tested_features = nrow(fresh),
        available_pvalues = sum(
            !is.na(fresh$pvalue)
        ),
        unavailable_pvalues = sum(
            is.na(fresh$pvalue)
        ),
        historical_discoveries =
            length(reference_set),
        fresh_discoveries =
            length(fresh_set),
        identical_discovery_set = same,
        maximum_log2FC_difference =
            differences[1],
        maximum_pvalue_difference =
            differences[2],
        maximum_FDR_difference =
            differences[3],
        status = if(passed) "PASS" else "FAIL"
    )

    checks[[length(checks)+1]] <<-
        result

    save_table(
        do.call(rbind, checks),
        "bulk_model_equivalence.tsv"
    )

    print(result)

    stopifnot(passed)
}

cat("\n===== HISTORICAL MODERN EDGE R FIT =====\n")

historical <- read.delim(
    locate("M01_primary_results.tsv"),
    stringsAsFactors = FALSE
)

reference <- data.frame(
    gene_id = historical$feature_id,
    log2FC = historical$logFC,
    pvalue = historical$PValue,
    FDR = historical$FDR
)

# Original historical fitting sequence.
# No additional estimateDisp call.
# No integer rounding.

fit <- glmQLFit(
    dge,
    design = model_design,
    robust = TRUE,
    legacy = FALSE
)

stopifnot(
    isTRUE(
        all.equal(
            as.numeric(fit$prior.count),
            0.125
        )
    )
)

test <- glmQLFTest(
    fit,
    coef = which(
        colnames(model_design) == "case"
    )
)

z <- topTags(
    test,
    n = Inf,
    adjust.method = "BH",
    sort.by = "none"
)$table

fresh <- data.frame(
    gene_id = rownames(z),
    log2FC = z$logFC,
    pvalue = z$PValue,
    FDR = z$FDR
)

compare(
    fresh,
    reference,
    "edgeR_modern_QL",
    0,
    14885
)

rm(fit, test, z, fresh, reference, historical)
invisible(gc())

cat("\n===== FRESH LIMMA-VOOM MODEL =====\n")

saved_limma <- readRDS(
    locate("limma_voom_fit.rds")
)

stopifnot(
    isTRUE(
        all.equal(
            unname(saved_limma$design),
            unname(model_design),
            tolerance = 1e-12
        )
    )
)

limma_table <- function(fit, threshold) {

    if (threshold == 0) {

        moderated <- eBayes(fit)

        z <- topTable(
            moderated,
            coef = "case",
            number = Inf,
            sort.by = "none"
        )

    } else {

        moderated <- treat(
            fit,
            lfc = threshold
        )

        z <- topTreat(
            moderated,
            coef = "case",
            number = Inf,
            sort.by = "none"
        )
    }

    data.frame(
        gene_id = rownames(z),
        log2FC = z$logFC,
        pvalue = z$P.Value,
        FDR = z$adj.P.Val
    )
}

v <- voom(
    dge,
    design = model_design,
    normalize.method = "none",
    plot = FALSE
)

fit <- lmFit(
    v,
    model_design
)

thresholds <- c(0, .5, 1)

expected_limma <- c(
    14177,
    7380,
    2023
)

for (i in seq_along(thresholds)) {

    threshold <- thresholds[i]

    compare(
        limma_table(fit, threshold),
        limma_table(saved_limma$fit, threshold),
        "limma_voom",
        threshold,
        expected_limma[i]
    )
}

rm(v, fit, saved_limma)
invisible(gc())

cat("\n===== FRESH DESEQ2 MODEL =====\n")

saved_dds <- readRDS(
    locate("deseq2_fit.rds")
)

original_integer_counts <- counts(
    saved_dds,
    normalized = FALSE
)

stopifnot(
    setequal(
        rownames(original_integer_counts),
        genes
    ),
    setequal(
        colnames(original_integer_counts),
        colnames(dge$counts)
    )
)

rounded_counts <- round(
    dge$counts[
        rownames(original_integer_counts),
        colnames(original_integer_counts),
        drop = FALSE
    ]
)

stopifnot(
    all(
        rounded_counts ==
        original_integer_counts
    )
)

cat(
    "PASS: All rounded input counts match",
    "the historical DESeq2 matrix.\n"
)

stopifnot(
    identical(
        rownames(as.data.frame(colData(saved_dds))),
        colnames(rounded_counts)
    )
)

dds <- DESeqDataSetFromMatrix(
    countData = rounded_counts,
    colData = as.data.frame(
        colData(saved_dds)
    ),
    design = design(saved_dds)
)

dds <- DESeq(
    dds,
    test = "Wald",
    fitType = "parametric",
    betaPrior = FALSE,
    parallel = FALSE,
    quiet = TRUE
)

coefficient <- "condition_RA_vs_healthy"

stopifnot(
    coefficient %in% resultsNames(dds)
)

deseq_table <- function(dds, threshold) {

    z <- results(
        dds,
        name = coefficient,
        lfcThreshold = threshold,
        altHypothesis = "greaterAbs",
        independentFiltering = FALSE
    )

    data.frame(
        gene_id = rownames(z),
        log2FC = z$log2FoldChange,
        pvalue = z$pvalue,
        FDR = p.adjust(
            z$pvalue,
            method = "BH",
            n = nrow(z)
        )
    )
}

expected_deseq <- c(
    14626,
    7910,
    3257
)

for (i in seq_along(thresholds)) {

    threshold <- thresholds[i]

    compare(
        deseq_table(dds, threshold),
        deseq_table(saved_dds, threshold),
        "DESeq2",
        threshold,
        expected_deseq[i]
    )
}

final <- do.call(rbind, checks)

stopifnot(
    nrow(final) == 7,
    all(final$status == "PASS")
)

writeLines(
    capture.output(sessionInfo()),
    file.path(output, "R_session_info.txt")
)

cat(
    "\nPASS: All seven canonical bulk model benchmarks\n"
)
