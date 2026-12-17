options(stringsAsFactors = FALSE)
options(digits = 16)

run <- Sys.getenv("IGA_RUN")
quant <- Sys.getenv("IGA_QUANT")
sens <- Sys.getenv("IGA_SENS")
ref <- Sys.getenv("IGA_REF")

.libPaths(
    c(file.path(run, "library"), .Library),
    include.site = FALSE
)

library(tximport)

out <- file.path(run, "results")

samples <- c("SRR4785836", "SRR4785924")
groups <- c("healthy", "early_RA")

files <- file.path(
    quant, "results", samples, "quant.sf"
)

names(files) <- samples

stopifnot(all(file.exists(files)))

tx2gene <- read.delim(
    file.path(ref, "tx2gene.tsv"),
    check.names = FALSE
)

stopifnot(
    nrow(tx2gene) == 385659,
    !anyDuplicated(tx2gene$transcript_id)
)

affected <- unique(readLines(
    file.path(sens, "affected_genes.txt")
))

stopifnot(length(affected) == 1043)

cat("Importing Salmon transcript abundances...\n")

txi <- tximport(
    files,
    type = "salmon",
    tx2gene = tx2gene,
    countsFromAbundance = "no",
    ignoreTxVersion = FALSE,
    ignoreAfterBar = FALSE,
    importer = function(x) {
        read.delim(x, check.names = FALSE)
    }
)

stopifnot(
    identical(dim(txi$counts), c(78277L, 2L)),
    identical(colnames(txi$counts), samples),
    identical(rownames(txi$counts), rownames(txi$abundance)),
    identical(rownames(txi$counts), rownames(txi$length)),
    all(is.finite(txi$counts)),
    all(is.finite(txi$abundance)),
    all(is.finite(txi$length)),
    all(txi$counts >= 0),
    all(txi$abundance >= 0),
    all(txi$length >= 0)
)

cat("PASS: Gene-level matrix structure.\n")

cat("\n===== INDEPENDENT BASE-R VALIDATION =====\n")

for (sample in samples) {

    x <- read.delim(
        files[[sample]],
        check.names = FALSE
    )

    stopifnot(
        nrow(x) == 384354,
        !anyDuplicated(x$Name)
    )

    gene <- tx2gene$gene_id[
        match(x$Name, tx2gene$transcript_id)
    ]

    stopifnot(!anyNA(gene))

    independent <- rowsum(
        cbind(x$NumReads, x$TPM),
        group = gene,
        reorder = FALSE
    )

    independent <- independent[
        rownames(txi$counts), ,
        drop = FALSE
    ]

    count_diff <- max(abs(
        independent[, 1] - txi$counts[, sample]
    ))

    tpm_diff <- max(abs(
        independent[, 2] - txi$abundance[, sample]
    ))

    stopifnot(
        count_diff < 1e-6,
        tpm_diff < 1e-6,
        abs(sum(x$NumReads) -
            sum(txi$counts[, sample])) < 1e-3,
        abs(sum(txi$abundance[, sample]) -
            1e6) < 5
    )

    cat(
        "PASS:", sample,
        "| Maximum count difference:", count_diff,
        "| Maximum TPM difference:", tpm_diff, "\n"
    )
}

cat("\n===== DUPLICATE-AWARE SENSITIVITY MATRIX =====\n")

genes <- rownames(txi$counts)
ambiguous <- genes %in% affected
keep <- !ambiguous

stopifnot(sum(keep) > 0)

conservative <- txi

for (element in c("counts", "abundance", "length")) {

    conservative[[element]] <- txi[[element]][
        keep, , drop = FALSE
    ]
}

write_matrix <- function(x, filename) {

    write.table(
        data.frame(
            gene_id = rownames(x),
            x,
            check.names = FALSE
        ),
        file.path(out, filename),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )
}

write_matrix(txi$counts, "gene_counts.tsv")
write_matrix(txi$abundance, "gene_tpm.tsv")
write_matrix(txi$length, "gene_effective_length.tsv")

write_matrix(
    conservative$counts,
    "gene_counts_conservative.tsv"
)

write_matrix(
    conservative$abundance,
    "gene_tpm_conservative.tsv"
)

write_matrix(
    conservative$length,
    "gene_effective_length_conservative.tsv"
)

saveRDS(
    txi,
    file.path(out, "tximport_full.rds")
)

saveRDS(
    conservative,
    file.path(out, "tximport_conservative.rds")
)

write.table(
    data.frame(
        gene_id = genes,
        cross_gene_duplicate_affected = ambiguous
    ),
    file.path(out, "gene_ambiguity_flags.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

write.table(
    data.frame(
        sample = samples,
        group = groups,
        analysis_scope = "technical_pilot_only"
    ),
    file.path(out, "sample_metadata.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

reference_genes <- unique(tx2gene$gene_id)

writeLines(
    sort(setdiff(reference_genes, genes)),
    file.path(out, "genes_absent_from_quantification.txt")
)

summary <- data.frame(
    sample = samples,
    group = groups,
    full_genes = nrow(txi$counts),
    conservative_genes = nrow(conservative$counts),
    excluded_represented_genes = sum(ambiguous),
    positive_count_genes = colSums(txi$counts > 0),
    total_estimated_fragments = colSums(txi$counts),
    conservative_estimated_fragments =
        colSums(conservative$counts),
    full_TPM_sum = colSums(txi$abundance),
    conservative_TPM_sum =
        colSums(conservative$abundance),
    retained_fragment_percent =
        100 * colSums(conservative$counts) /
        colSums(txi$counts)
)

write.table(
    summary,
    file.path(out, "gene_expression_summary.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

print(summary)

cat("\nPASS: Full expression matrices.\n")
cat("PASS: Conservative expression matrices.\n")
cat("PASS: Independent transcript aggregation.\n")
cat("PASS: Original TPM scale preserved.\n")
