args <- commandArgs(trailingOnly = TRUE)

stopifnot(length(args) == 6L)

counts_file <- args[1]
metadata_file <- args[2]
retained_file <- args[3]
membership_file <- args[4]
output_file <- args[5]
qc_file <- args[6]

.libPaths(c(Sys.getenv("IGA_R_LIB"), .libPaths()))

options(
    stringsAsFactors = FALSE,
    digits = 16,
    warn = 1
)

suppressPackageStartupMessages({
    library(edgeR)
    library(limma)
})

check <- function(condition, message) {
    if (!isTRUE(condition)) stop(message, call. = FALSE)
}

check(
    as.character(packageVersion("edgeR")) == "5.0.0" &&
    as.character(packageVersion("limma")) == "4.0.0",
    "Unexpected CAMERA package versions"
)

counts <- read.delim(
    counts_file,
    check.names = FALSE
)

meta <- read.delim(
    metadata_file,
    check.names = FALSE
)

retained <- read.delim(
    retained_file,
    check.names = FALSE
)

membership <- read.delim(
    membership_file,
    check.names = FALSE,
    quote = "",
    comment.char = ""
)

check(
    nrow(counts) == 33538L &&
    !anyDuplicated(counts$gene_id) &&
    !anyDuplicated(retained$gene_id) &&
    identical(
        names(counts)[-1],
        meta$sample_accession
    ),
    "Invalid CAMERA input identity"
)

raw <- as.matrix(counts[, -1, drop = FALSE])
rownames(raw) <- counts$gene_id

check(
    all(is.finite(raw)) &&
    all(raw >= 0) &&
    all(raw == floor(raw)) &&
    all(colSums(raw) == meta$library_size),
    "Invalid CAMERA raw counts"
)

check(
    all(retained$gene_id %in% rownames(raw)),
    "Unknown retained gene"
)

meta$disease_group <- factor(
    meta$disease_group,
    levels = c("PsA", "RA")
)

rownames(meta) <- meta$sample_accession

design <- model.matrix(
    ~ disease_group,
    data = meta
)

check(
    qr(design)$rank == 2L &&
    all(table(meta$disease_group) >= 3L),
    "Invalid CAMERA design"
)

keep <- filterByExpr(
    DGEList(
        counts = raw,
        group = meta$disease_group
    ),
    design = design
)

check(
    setequal(
        rownames(raw)[keep],
        retained$gene_id
    ),
    "Recomputed common gene filter differs from 18O"
)

filtered <- raw[
    retained$gene_id,
    ,
    drop = FALSE
]

y <- DGEList(
    counts = filtered,
    group = meta$disease_group
)

y <- normLibSizes(
    y,
    method = "TMM"
)

# Retain the previously used voom strategy for
# comparability with Code 18O.

v <- voom(
    y,
    design = design,
    plot = FALSE,
    normalize.method = "none"
)

check(
    identical(rownames(v$E), retained$gene_id) &&
    all(is.finite(v$E)) &&
    all(is.finite(v$weights)) &&
    all(v$weights > 0),
    "Invalid CAMERA voom expression matrix"
)

results <- list()

for (database in c("GO_BP", "Reactome")) {

    cat("\nCAMERA database:", database, "\n")

    ref <- membership[
        membership$database == database,
        ,
        drop = FALSE
    ]

    genes <- intersect(
        rownames(v$E),
        ref$ensembl_gene_id
    )

    check(
        length(genes) >= 100L,
        "Insufficient CAMERA reference coverage"
    )

    pathways <- split(
        ref$ensembl_gene_id,
        ref$term_id
    )

    index <- lapply(
        pathways,
        function(x) {
            which(genes %in% unique(x))
        }
    )

    sizes <- lengths(index)

    index <- index[
        sizes >= 10L &
        sizes <= 500L &
        sizes < length(genes)
    ]

    check(
        length(index) > 0L,
        "No eligible CAMERA pathways"
    )

    selected <- match(
        genes,
        rownames(v$E)
    )

    test <- camera(
        y = v$E[selected, , drop = FALSE],
        index = index,
        design = design,
        contrast = 2L,
        weights = v$weights[selected, , drop = FALSE],
        use.ranks = FALSE,
        inter.gene.cor = 0.01,
        allow.neg.cor = FALSE,
        sort = FALSE
    )

    check(
        setequal(rownames(test), names(index)),
        "CAMERA pathway inventory differs"
    )

    results[[database]] <- data.frame(
        database = database,
        term_id = rownames(test),
        effective_size = test$NGenes,
        universe_genes = length(genes),
        direction = ifelse(
            test$Direction == "Up",
            "RA",
            "PsA"
        ),
        pvalue = test$PValue,
        original_camera_FDR = test$FDR,
        inter_gene_correlation = 0.01
    )

    cat("CAMERA pathways:", nrow(test), "\n")
}

write.table(
    do.call(rbind, results),
    output_file,
    sep = "\t",
    row.names = FALSE,
    quote = FALSE,
    na = "NA"
)

write.table(
    data.frame(
        sample_accession = meta$sample_accession,
        TMM_factor = y$samples$norm.factors,
        filtered_library_size = y$samples$lib.size,
        effective_library_size =
            y$samples$lib.size *
            y$samples$norm.factors
    ),
    qc_file,
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

cat("\nPASS: CAMERA completed.\n")
