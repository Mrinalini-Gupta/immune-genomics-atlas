args <- commandArgs(trailingOnly = TRUE)

stopifnot(length(args) == 4L)

rank_file <- args[1]
membership_file <- args[2]
output_file <- args[3]
seed <- as.integer(args[4])

options(
    stringsAsFactors = FALSE,
    digits = 16,
    warn = 1
)

suppressPackageStartupMessages({
    library(fgsea)
    library(BiocParallel)
})

check <- function(condition, message) {
    if (!isTRUE(condition)) stop(message, call. = FALSE)
}

check(
    as.character(packageVersion("fgsea")) == "1.36.2",
    "Unexpected fgsea version"
)

ranks <- read.delim(
    rank_file,
    check.names = FALSE,
    quote = "",
    comment.char = ""
)

membership <- read.delim(
    membership_file,
    check.names = FALSE,
    quote = "",
    comment.char = ""
)

check(
    all(c("gene_id", "statistic") %in% names(ranks)) &&
    !anyDuplicated(ranks$gene_id) &&
    all(is.finite(ranks$statistic)),
    "Invalid ranking input"
)

check(
    all(
        c("database", "term_id", "term_name",
          "ensembl_gene_id") %in% names(membership)
    ),
    "Invalid membership inventory"
)

databases <- c("GO_BP", "Reactome")
outputs <- list()

for (j in seq_along(databases)) {

    database <- databases[j]

    cat("\nDatabase:", database, "\n")

    ref <- membership[
        membership$database == database,
        ,
        drop = FALSE
    ]

    check(
        nrow(ref) > 0L,
        "Empty reference database"
    )

    # Use only genes represented in this database.
    # This prevents unavailable bulk-reference
    # annotations from becoming false nonmembers.

    local <- ranks[
        ranks$gene_id %in% ref$ensembl_gene_id,
        ,
        drop = FALSE
    ]

    local <- local[
        order(
            -local$statistic,
            local$gene_id,
            method = "radix"
        ),
        ,
        drop = FALSE
    ]

    statistics <- local$statistic
    names(statistics) <- local$gene_id

    check(
        length(statistics) >= 100L &&
        any(statistics != 0),
        "Insufficient informative ranked genes"
    )

    pathways <- split(
        ref$ensembl_gene_id,
        ref$term_id
    )

    pathways <- lapply(
        pathways,
        function(x) intersect(unique(x), names(statistics))
    )

    sizes <- lengths(pathways)

    pathways <- pathways[
        sizes >= 10L &
        sizes <= 500L &
        sizes < length(statistics)
    ]

    check(
        length(pathways) > 0L,
        "No eligible gene sets"
    )

    cat("Ranked genes:", length(statistics), "\n")
    cat("Eligible pathways:", length(pathways), "\n")

    set.seed(seed + j)

    result <- as.data.frame(
        fgseaMultilevel(
            pathways = pathways,
            stats = statistics,
            minSize = 10L,
            maxSize = 500L,
            sampleSize = 101L,
            nPermSimple = 1000L,
            eps = 1e-10,
            scoreType = "std",
            gseaParam = 1,
            BPPARAM = SerialParam(
                progressbar = FALSE
            )
        )
    )

    check(
        !anyDuplicated(result$pathway) &&
        setequal(result$pathway, names(pathways)),
        "Incomplete fgsea pathway result inventory"
    )

    check(
        all(
            result$size ==
            lengths(pathways)[result$pathway]
        ),
        "fgsea pathway sizes differ"
    )

    leading <- vapply(
        result$leadingEdge,
        function(x) paste(x, collapse = ";"),
        character(1)
    )

    for (i in seq_len(nrow(result))) {

        genes <- result$leadingEdge[[i]]

        check(
            all(genes %in% pathways[[result$pathway[i]]]),
            "Leading-edge gene membership differs"
        )
    }

    outputs[[database]] <- data.frame(
        database = database,
        term_id = result$pathway,
        effective_size = result$size,
        universe_genes = length(statistics),
        ES = result$ES,
        NES = result$NES,
        pvalue = result$pval,
        original_fgsea_padj = result$padj,
        log2err = result$log2err,
        leading_edge = leading,
        ranking_tied_fraction = mean(
            duplicated(statistics) |
            duplicated(statistics, fromLast = TRUE)
        ),
        seed = seed + j
    )

    cat(
        "Nonmissing pathway p-values:",
        sum(is.finite(result$pval)),
        "\n"
    )
}

result <- do.call(rbind, outputs)

write.table(
    result,
    output_file,
    sep = "\t",
    row.names = FALSE,
    quote = FALSE,
    na = "NA"
)

cat("\nPASS: GSEA completed.\n")
