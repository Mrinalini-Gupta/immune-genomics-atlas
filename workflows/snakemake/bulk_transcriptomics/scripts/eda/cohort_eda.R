options(stringsAsFactors = FALSE, digits = 16)

root <- Sys.getenv("IGA_ROOT")
raw <- Sys.getenv("IGA_RAW")
meta_dir <- Sys.getenv("IGA_META")
audit <- Sys.getenv("IGA_AUDIT")
run <- Sys.getenv("IGA_RUN")

out <- file.path(run, "results")
fig <- file.path(run, "figures")

project <- file.path(root, "environments/r")

setwd(project)

source(file.path(project, "renv/activate.R"))

library(edgeR)
library(limma)

stopifnot(packageVersion("edgeR") >= "4.0.0")

cat("edgeR:", as.character(packageVersion("edgeR")), "\n")
cat("limma:", as.character(packageVersion("limma")), "\n")

writeLines(
    capture.output(sessionInfo()),
    file.path(run, "sessionInfo.txt")
)

write_tsv <- function(x, name) {
    write.table(
        x, file.path(out, name),
        sep = "\t", quote = FALSE,
        row.names = FALSE, na = "NA"
    )
}

cat("\n===== 3. IMPORT ORIGINAL FRACTIONAL COUNTS =====\n")

mapping <- read.delim(
    file.path(audit, "sample_column_audit.tsv"),
    check.names = FALSE
)

mapping <- mapping[
    order(mapping$matrix_column_index), ]

stopifnot(
    nrow(mapping) == 218,
    !anyDuplicated(mapping$geo_accession),
    identical(
        as.integer(mapping$matrix_column_index),
        2:219
    )
)

matrix_file <- file.path(
    raw, "processed",
    "GSE89408_GEO_count_matrix_rename.txt.gz"
)

con <- gzfile(matrix_file, "rt")
header <- readLines(con, n = 1)
close(con)

header <- strsplit(header, "\t", fixed = TRUE)[[1]]
header <- gsub('^"|"$', "", header)

if (length(header) == 219) {
    header <- header[-1]
}

stopifnot(
    identical(header, mapping$matrix_column_name)
)

x <- read.delim(
    matrix_file,
    header = FALSE,
    skip = 1,
    check.names = FALSE,
    colClasses = c("character", rep("numeric", 218))
)

stopifnot(
    nrow(x) == 25049,
    ncol(x) == 219,
    !anyDuplicated(x[[1]])
)

counts <- as.matrix(x[, -1])

rownames(counts) <- x[[1]]
colnames(counts) <- mapping$geo_accession

stopifnot(
    all(is.finite(counts)),
    all(counts >= 0),
    sum(counts != floor(counts)) == 614697,
    max(abs(
        colSums(counts) - mapping$library_size
    )) < 0.01
)

rm(x)

cat("PASS:", nrow(counts), "features;",
    ncol(counts), "samples.\n")
cat("PASS: Fractional counts preserved.\n")

cat("\n===== 4. METADATA AND MISSINGNESS =====\n")

metadata <- read.delim(
    file.path(meta_dir, "joined_sample_run_manifest.tsv"),
    colClasses = "character",
    na.strings = c("", "NA", "N/A", "Unknown"),
    check.names = FALSE
)

metadata <- metadata[
    match(colnames(counts), metadata$geo_accession), ]

stopifnot(
    identical(metadata$geo_accession, colnames(counts)),
    identical(metadata$group, mapping$group)
)

metadata$age_original <- metadata$age

metadata$age <- suppressWarnings(
    as.numeric(metadata$age)
)

invalid_age <- !is.na(metadata$age) &
    (!is.finite(metadata$age) |
     metadata$age < 0 |
     metadata$age > 120)

metadata$age[invalid_age] <- NA_real_

sex <- toupper(trimws(metadata$sex))

metadata$sex_original <- metadata$sex

metadata$sex <- ifelse(
    sex %in% c("F", "FEMALE"), "F",
    ifelse(sex %in% c("M", "MALE"), "M", NA)
)

metadata$adult_confirmed <-
    !is.na(metadata$age) & metadata$age >= 18

metadata$adjusted_eligible <-
    metadata$adult_confirmed & !is.na(metadata$sex)

metadata$group <- factor(
    metadata$group,
    levels = c(
        "healthy", "early_RA", "established_RA",
        "osteoarthritis", "arthralgia",
        "undifferentiated_arthritis"
    )
)

stopifnot(!anyNA(metadata$group))

rownames(metadata) <- metadata$geo_accession

group_summary <- do.call(rbind, lapply(
    levels(metadata$group),
    function(g) {

        d <- metadata[metadata$group == g, ]
        ages <- d$age[!is.na(d$age)]

        data.frame(
            group = g,
            total = nrow(d),
            female = sum(d$sex == "F", na.rm = TRUE),
            male = sum(d$sex == "M", na.rm = TRUE),
            missing_sex = sum(is.na(d$sex)),
            missing_age = sum(is.na(d$age)),
            age_under_18 = sum(d$age < 18, na.rm = TRUE),
            median_age = if(length(ages)) median(ages) else NA,
            minimum_age = if(length(ages)) min(ages) else NA,
            maximum_age = if(length(ages)) max(ages) else NA,
            adjusted_eligible = sum(d$adjusted_eligible)
        )
    }
))

print(group_summary)

write_tsv(group_summary, "group_demographics.tsv")

write_tsv(
    metadata[, c(
        "geo_accession", "group", "age_original",
        "age", "sex_original", "sex", "acpa",
        "adult_confirmed", "adjusted_eligible"
    )],
    "analysis_metadata.tsv"
)

# Inventory the available characteristics in GEO.
con <- gzfile(
    file.path(meta_dir, "GSE89408_family.soft.gz"),
    "rt"
)

soft <- readLines(con)
close(con)

characteristics <- grep(
    "^!Sample_characteristics_ch1 = ",
    soft, value = TRUE
)

characteristics <- sub(
    "^!Sample_characteristics_ch1 = ",
    "", characteristics
)

keys <- sub(":.*$", "", characteristics)

write_tsv(
    as.data.frame(table(keys)),
    "geo_characteristic_inventory.tsv"
)

cat("\nAvailable GEO characteristic fields:\n")
print(table(keys))

cat("\n===== 5. LIBRARY COMPOSITION AUDIT =====\n")

library_size <- colSums(counts)

proportions <- sweep(
    counts, 2, library_size, "/"
)

top_index <- max.col(
    t(counts), ties.method = "first"
)

top_fraction <- apply(proportions, 2, max)

library_qc <- data.frame(
    sample = colnames(counts),
    group = metadata$group,
    library_size = library_size,
    positive_features = colSums(counts > 0),
    dominant_feature = rownames(counts)[top_index],
    dominant_feature_count = counts[
        cbind(top_index, seq_len(ncol(counts)))
    ],
    dominant_feature_percent = 100 * top_fraction,
    top10_feature_percent = 100 * apply(
        proportions, 2,
        function(v) sum(sort(v, decreasing = TRUE)[1:10])
    )
)

maximum <- which(
    counts == max(counts), arr.ind = TRUE
)

cat("Maximum expression value:", max(counts), "\n")

print(data.frame(
    feature = rownames(counts)[maximum[, 1]],
    sample = colnames(counts)[maximum[, 2]],
    count = counts[maximum],
    library_percent = 100 * proportions[maximum]
))

cat("\nTen most compositionally concentrated samples:\n")

print(head(
    library_qc[
        order(-library_qc$dominant_feature_percent), ],
    10
))

# Exploratory feature flag: at least 10% of any library.
dominant <- apply(proportions, 1, max) >= 0.10

write_tsv(
    data.frame(
        feature_id = rownames(counts)[dominant],
        maximum_library_percent =
            100 * apply(proportions[dominant, ,
                                     drop = FALSE], 1, max)
    ),
    "dominant_features.tsv"
)

# Preserve original identifiers; do not merge by symbol.
write_tsv(
    data.frame(
        feature_id = rownames(counts),
        contains_ensembl_id = grepl(
            "ENSG[0-9]+", rownames(counts)
        ),
        contains_colon = grepl(":", rownames(counts))
    ),
    "feature_identifier_inventory.tsv"
)

rm(proportions)

cat("\n===== 6. TMM NORMALISATION =====\n")

y <- DGEList(
    counts = counts,
    group = metadata$group
)

y <- calcNormFactors(y, method = "TMM")

keep <- filterByExpr(
    y, group = metadata$group
)

stopifnot(sum(keep) >= 500)

cat("Features before filtering:", nrow(y), "\n")
cat("Features retained for EDA:", sum(keep), "\n")
cat("Dominant features flagged:", sum(dominant), "\n")

# Alternative TMM fit excluding dominant features,
# while retaining original library-size denominators.
alt <- DGEList(
    counts = counts[!dominant, , drop = FALSE],
    group = metadata$group,
    lib.size = library_size
)

alt <- calcNormFactors(alt, method = "TMM")

library_qc$TMM_factor <- y$samples$norm.factors
library_qc$effective_library_size <-
    library_size * library_qc$TMM_factor

library_qc$alternative_TMM_factor <-
    alt$samples$norm.factors

library_qc$alternative_effective_library_ratio <-
    alt$samples$norm.factors / y$samples$norm.factors

stopifnot(
    all(is.finite(library_qc$TMM_factor)),
    all(library_qc$TMM_factor > 0),
    all(is.finite(library_qc$alternative_TMM_factor)),
    all(library_qc$alternative_TMM_factor > 0)
)

print(summary(library_qc$TMM_factor))
print(summary(library_qc$alternative_effective_library_ratio))

write_tsv(library_qc, "library_qc.tsv")

write_tsv(
    data.frame(
        feature_id = rownames(counts),
        retained_for_eda = keep,
        dominant_feature = dominant
    ),
    "feature_qc_flags.tsv"
)

cat("\n===== 7. PCA AND EXPLORATORY FIGURES =====\n")

logcpm <- cpm(
    y,
    log = TRUE,
    prior.count = 2
)

filtered <- logcpm[keep, , drop = FALSE]

variances <- apply(filtered, 1, var)

top <- order(
    variances,
    decreasing = TRUE
)[seq_len(500)]

pca <- prcomp(
    t(filtered[top, , drop = FALSE]),
    center = TRUE,
    scale. = FALSE,
    rank. = 10
)

explained <- 100 * pca$sdev^2 /
    sum(pca$sdev^2)

scores <- data.frame(
    sample = rownames(pca$x),
    group = metadata$group,
    pca$x
)

write_tsv(scores, "pca_scores.tsv")

write_tsv(
    data.frame(
        component = seq_along(explained),
        variance_explained_percent = explained
    ),
    "pca_variance.tsv"
)

write_tsv(
    data.frame(feature_id = rownames(filtered)[top]),
    "pca_features.tsv"
)

cat("PC1:", explained[1], "%\n")
cat("PC2:", explained[2], "%\n")

cols <- setNames(
    c("#427AA1", "#E69F00", "#C44E52",
      "#009E73", "#8172B2", "#8C8C8C"),
    levels(metadata$group)
)

png(
    file.path(fig, "01_pca.png"),
    width = 1600, height = 1200, res = 160
)

plot(
    pca$x[, 1], pca$x[, 2],
    pch = 19,
    col = cols[as.character(metadata$group)],
    xlab = sprintf("PC1 (%.2f%%)", explained[1]),
    ylab = sprintf("PC2 (%.2f%%)", explained[2]),
    main = "GSE89408 | TMM log-CPM PCA"
)

legend(
    "topright",
    legend = names(cols),
    col = cols,
    pch = 19, cex = 0.8,
    bty = "n"
)

dev.off()

png(
    file.path(fig, "02_library_sizes.png"),
    width = 1800, height = 1000, res = 160
)

par(mar = c(10, 5, 4, 2))

boxplot(
    I(library_size / 1e6) ~ metadata$group,
    col = cols, las = 2,
    ylab = "Estimated fragments (millions)",
    main = "Library sizes by disease group"
)

dev.off()

png(
    file.path(fig, "03_dominant_feature_burden.png"),
    width = 1800, height = 1000, res = 160
)

par(mar = c(10, 5, 4, 2))

boxplot(
    I(100 * top_fraction) ~ metadata$group,
    col = cols, las = 2,
    ylab = "Largest feature (% of library)",
    main = "RNA composition concentration"
)

dev.off()

png(
    file.path(fig, "04_normalisation_sensitivity.png"),
    width = 1300, height = 1100, res = 160
)

plot(
    library_qc$TMM_factor,
    library_qc$alternative_TMM_factor,
    pch = 19,
    col = cols[as.character(metadata$group)],
    xlab = "Standard TMM factor",
    ylab = "Dominant-feature exclusion TMM factor",
    main = "Normalisation sensitivity"
)

abline(0, 1, lty = 2)

dev.off()

cat("\n===== 8. CANDIDATE STATISTICAL DESIGNS =====\n")

contrasts <- list(
    all_RA_vs_healthy = list(
        c("early_RA", "established_RA"), "healthy"
    ),
    early_RA_vs_healthy = list("early_RA", "healthy"),
    established_RA_vs_healthy = list(
        "established_RA", "healthy"
    ),
    established_vs_early_RA = list(
        "established_RA", "early_RA"
    ),
    all_RA_vs_OA = list(
        c("early_RA", "established_RA"), "osteoarthritis"
    )
)

design_results <- list()

for (name in names(contrasts)) {

    contrast <- contrasts[[name]]

    eligible <- as.character(metadata$group) %in%
        unlist(contrast)

    d <- metadata[eligible, , drop = FALSE]

    d$case <- as.integer(
        d$group %in% contrast[[1]]
    )

    total_cases <- sum(d$case == 1)
    total_controls <- sum(d$case == 0)

    # Complete-case adult model.
    a <- d[d$adjusted_eligible, , drop = FALSE]

    a$sex <- factor(a$sex)

    cases <- sum(a$case == 1)
    controls <- sum(a$case == 0)

    rank <- columns <- residual_df <- NA_integer_
    condition <- NA_real_
    estimable <- FALSE
    overlap_low <- overlap_high <- NA_real_

    if (cases > 0 && controls > 0) {

        age_case <- a$age[a$case == 1]
        age_control <- a$age[a$case == 0]

        overlap_low <- max(
            min(age_case), min(age_control)
        )

        overlap_high <- min(
            max(age_case), max(age_control)
        )

        if (nlevels(a$sex) == 2) {

            a$age_centered <- a$age - mean(a$age)

            design <- model.matrix(
                ~ case + age_centered + sex,
                data = a
            )

            rank <- qr(design)$rank
            columns <- ncol(design)
            residual_df <- nrow(design) - rank

            estimable <- rank == columns &&
                residual_df > 0

            condition <- kappa(design, exact = TRUE)

            write_tsv(
                data.frame(
                    sample = a$geo_accession,
                    design, check.names = FALSE
                ),
                paste0("design_", name, ".tsv")
            )
        }
    }

    design_results[[name]] <- data.frame(
        contrast = name,
        original_cases = total_cases,
        original_controls = total_controls,
        adjusted_cases = cases,
        adjusted_controls = controls,
        excluded_missing_or_underage =
            nrow(d) - nrow(a),
        design_rank = rank,
        design_columns = columns,
        residual_df = residual_df,
        condition_number = condition,
        age_overlap_lower = overlap_low,
        age_overlap_upper = overlap_high,
        age_range_overlap =
            !is.na(overlap_low) &&
            overlap_low <= overlap_high,
        full_rank_design = estimable
    )
}

design_summary <- do.call(
    rbind, design_results
)

print(design_summary)

write_tsv(
    design_summary,
    "candidate_design_summary.tsv"
)

saveRDS(
    list(
        counts = counts,
        metadata = metadata,
        dge = y,
        eda_keep = keep,
        dominant_features = dominant,
        design_summary = design_summary
    ),
    file.path(out, "cohort_eda.rds")
)

cat("\nPASS: Exploratory analysis completed.\n")
cat("No sample removed from the original count matrix.\n")
cat("No differential expression performed.\n")
