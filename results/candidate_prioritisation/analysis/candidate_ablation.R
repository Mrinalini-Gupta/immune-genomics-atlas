
options(warn = 1, digits = 15)

.libPaths(
    c(Sys.getenv("IGA_R_LIBRARY"), .Library),
    include.site = FALSE
)

library(ggplot2)

target <- Sys.getenv("TARGET")
out <- Sys.getenv("OUT")

read_table <- function(name) {

    read.delim(
        file.path(target, name),
        check.names = FALSE,
        stringsAsFactors = FALSE
    )
}

save_table <- function(x, name, local = FALSE) {

    write.table(
        x,
        file.path(
            out,
            if (local) "local" else "tables",
            paste0(name, ".tsv")
        ),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE,
        na = "NA"
    )
}

save_plot <- function(p, name, w = 11, h = 6) {

    for (ext in c("png", "pdf")) {

        ggsave(
            file.path(
                out,
                "figures",
                paste0(name, ".", ext)
            ),
            p,
            width = w,
            height = h,
            dpi = 400,
            bg = "white"
        )
    }
}

theme_set(
    theme_classic(base_size = 12) +
    theme(
        plot.title = element_text(face = "bold"),
        plot.subtitle = element_text(
            size = 10,
            colour = "#555555"
        ),
        plot.caption = element_text(
            hjust = 0,
            size = 9
        ),
        legend.position = "bottom",
        strip.background = element_blank(),
        strip.text = element_text(face = "bold")
    )
)

x <- read_table(
    "all_candidate_prioritisation_records.tsv"
)

historical <- read_table(
    "all_weighting_scenario_rankings.tsv.gz"
)

stopifnot(
    nrow(x) == 540,
    length(unique(x$gene_id)) == 458,
    !anyNA(x$gene_id),
    !anyNA(x$annotation),
    nrow(historical) == 1832,
    !anyDuplicated(
        historical[, c("scenario", "gene_id")]
    )
)

components <- c(
    "pathway_support_score",
    "gene_expression_support_score",
    "expression_direction_stability_score",
    "regulatory_support_score",
    "genetic_context_score",
    "external_disease_score"
)

stopifnot(
    all(components %in% names(x))
)

m <- as.matrix(x[, components])

stopifnot(
    is.numeric(m),
    all(is.finite(m))
)

# ==================================================
# 1. RECONSTRUCT HISTORICAL SCORE FORMULAE
# ==================================================

balanced_weights <- c(
    .20, .20, .15, .15, .15, .15
)

local_weights <- c(
    .30, .35, .20, .15, 0, 0
)

genetic_weights <- c(
    .10, .20, .10, .10, .30, .20
)

score <- function(weights, matrix = m) {
    as.vector(matrix %*% weights)
}

balanced <- score(balanced_weights)
local_score <- score(local_weights)
genetic_score <- score(genetic_weights)

mhc_matrix <- m

mhc_matrix[, "genetic_context_score"] <-
    x$genetic_context_MHC_excluded

stopifnot(all(is.finite(mhc_matrix)))

mhc_score <- score(
    balanced_weights,
    mhc_matrix
)

verification <- data.frame(
    scenario = c(
        "balanced",
        "local_transcriptomic",
        "genetic_emphasis",
        "MHC_exclusion"
    ),
    maximum_score_difference = c(
        max(abs(
            balanced -
            x$score_balanced
        )),
        max(abs(
            local_score -
            x$score_local_transcriptomic
        )),
        max(abs(
            genetic_score -
            x$score_genetic_emphasis
        )),
        max(abs(
            mhc_score -
            x$score_MHC_exclusion
        ))
    )
)

verification$passed <-
    verification$maximum_score_difference < 1e-8

save_table(
    verification,
    "historical_score_reconstruction"
)

print(verification)

stopifnot(all(verification$passed))

# ==================================================
# 2. RECONSTRUCT GENE-LEVEL AGGREGATION AND RANKS
# ==================================================

# Use maximum candidate-lineage score per gene.
# Verify this against historical balanced rankings
# before accepting the aggregation.

historical_balanced <- historical[
    historical$scenario == "balanced",
]

stopifnot(
    nrow(historical_balanced) == 458,
    !anyDuplicated(
        historical_balanced$gene_id
    )
)

# Use stored scores for historical rank verification
# to preserve the original numerical precision.

max_by_gene <- function(s) {

    aggregate(
        score ~ gene_id,
        data = data.frame(
            gene_id = x$gene_id,
            score = s
        ),
        FUN = max
    )
}

base <- max_by_gene(x$score_balanced)

idx <- match(
    base$gene_id,
    historical_balanced$gene_id
)

stopifnot(
    !anyNA(idx),
    max(abs(
        base$score -
        historical_balanced$score_balanced[idx]
    )) < 1e-8
)

# Detect historical rank policy.
# Do not silently choose a different tie rule.

original_rank <- historical_balanced$priority_rank[idx]

rank_match <- c(

    min_exact = all(
        rank(
            -base$score,
            ties.method = "min"
        ) == original_rank
    ),

    min_round12 = all(
        rank(
            -round(base$score, 12),
            ties.method = "min"
        ) == original_rank
    ),

    min_round10 = all(
        rank(
            -round(base$score, 10),
            ties.method = "min"
        ) == original_rank
    ),

    min_round8 = all(
        rank(
            -round(base$score, 8),
            ties.method = "min"
        ) == original_rank
    )
)

save_table(
    data.frame(
        policy = names(rank_match),
        matches_historical = as.logical(rank_match)
    ),
    "ranking_policy_verification"
)

stopifnot(any(rank_match))

policy <- names(rank_match)[
    which(rank_match)[1]
]

rank_values <- function(s) {

    r <- switch(
        policy,
        min_exact = s,
        min_round12 = round(s, 12),
        min_round10 = round(s, 10),
        min_round8 = round(s, 8)
    )

    rank(
        -r,
        ties.method = "min"
    )
}

base$priority_rank <- rank_values(
    base$score
)

stopifnot(
    all(base$priority_rank == original_rank)
)

cat("Verified rank policy:", policy, "\n")

# Verify all four historical scenarios, not only
# the balanced baseline.

historical_columns <- c(
    balanced = "score_balanced",
    local_transcriptomic =
        "score_local_transcriptomic",
    genetic_emphasis =
        "score_genetic_emphasis",
    MHC_exclusion =
        "score_MHC_exclusion"
)

historical_rank_audit <- list()

for (scenario in names(historical_columns)) {

    column <- historical_columns[[scenario]]

    y <- max_by_gene(x[[column]])

    old <- historical[
        historical$scenario == scenario,
    ]

    stopifnot(nrow(old) == 458)

    idx <- match(
        y$gene_id,
        old$gene_id
    )

    stopifnot(!anyNA(idx))

    y$priority_rank <- rank_values(
        y$score
    )

    historical_rank_audit[[
        length(historical_rank_audit) + 1
    ]] <- data.frame(
        scenario = scenario,
        genes = nrow(y),
        maximum_score_difference =
            max(abs(
                y$score -
                old[[column]][idx]
            )),
        identical_ranks = sum(
            y$priority_rank ==
            old$priority_rank[idx]
        ),
        all_ranks_match = all(
            y$priority_rank ==
            old$priority_rank[idx]
        )
    )
}

historical_rank_audit <-
    do.call(rbind, historical_rank_audit)

save_table(
    historical_rank_audit,
    "historical_gene_ranking_audit"
)

print(historical_rank_audit)

stopifnot(
    all(historical_rank_audit$all_ranks_match),
    all(
        historical_rank_audit$
            maximum_score_difference < 1e-8
    )
)

# ==================================================
# 3. HISTORICAL MHC PERTURBATION ACTIVITY
# ==================================================

mhc_difference <- abs(
    x$genetic_context_score -
    x$genetic_context_MHC_excluded
)

mhc_affected <- mhc_difference > 1e-10

is_true <- function(z) {
    tolower(as.character(z)) %in%
        c("true", "1", "t", "yes")
}

mhc_summary <- data.frame(
    candidate_lineage_records = nrow(x),
    unique_genes = length(unique(x$gene_id)),
    broad_MHC_records = sum(
        is_true(x$broad_MHC_context)
    ),
    broad_MHC_unique_genes = length(unique(
        x$gene_id[
            is_true(x$broad_MHC_context)
        ]
    )),
    genetic_context_changed_records =
        sum(mhc_affected),
    genetic_context_changed_genes =
        length(unique(x$gene_id[mhc_affected])),
    changed_balanced_score_records =
        sum(abs(
            x$score_balanced -
            x$score_MHC_exclusion
        ) > 1e-10),
    maximum_genetic_context_change =
        max(mhc_difference)
)

save_table(
    mhc_summary,
    "historical_MHC_perturbation_activity"
)

print(mhc_summary)

# ==================================================
# 4. ACTIVE EVIDENCE-LAYER ABLATION
# ==================================================

# This is a conditional ranking-sensitivity analysis.
# Candidate universe remains fixed.
# No new biological validation is implied.

weights <- list(
    Balanced = balanced_weights,

    No_pathway = c(
        0, .20, .15, .15, .15, .15
    ),

    No_expression = c(
        .20, 0, .15, .15, .15, .15
    ),

    No_stability = c(
        .20, .20, 0, .15, .15, .15
    ),

    No_regulatory = c(
        .20, .20, .15, 0, .15, .15
    ),

    No_local_genetics = c(
        .20, .20, .15, .15, 0, .15
    ),

    No_external_disease = c(
        .20, .20, .15, .15, .15, 0
    ),

    No_local_genetics_or_external = c(
        .20, .20, .15, .15, 0, 0
    ),

    Transcriptomic_only = c(
        .20, .20, .15, 0, 0, 0
    )
)

weight_table <- do.call(
    rbind,
    lapply(
        names(weights),
        function(name) {

            w <- weights[[name]]

            data.frame(
                scenario = name,
                component = components,
                original_weight = balanced_weights,
                retained_weight = w,
                renormalised_weight = w / sum(w)
            )
        }
    )
)

save_table(
    weight_table,
    "ablation_weight_specifications"
)

rankings <- list()
activity <- list()

# The original balanced ranking is the baseline.
# Subtract removed contributions from the
# original scores, preserving all other layers.

for (name in names(weights)) {

    w <- weights[[name]]

    removed <- balanced_weights - w

    removed_contribution <- score(removed)

    unscaled <- x$score_balanced -
        removed_contribution

    # Confirm subtraction matches independent
    # full reconstruction under the ablation.

    stopifnot(
        max(abs(
            unscaled -
            score(w)
        )) < 1e-8
    )

    renormalised <- unscaled / sum(w)

    # Rank unscaled scores; positive rescaling
    # does not change mathematical ordering.

    if (name == "Balanced") {
        renormalised <- x$score_balanced
    }

    g <- max_by_gene(unscaled)

    g$priority_rank <- rank_values(
        g$score
    )

    g$renormalised_score <-
        g$score / sum(w)

    g$scenario <- name

    g$top25_including_ties <-
        g$priority_rank <= 25

    stopifnot(nrow(g) == 458)

    rankings[[name]] <- g

    activity[[name]] <- data.frame(
        scenario = name,

        removed_weight =
            sum(removed),

        lineage_records_changed =
            sum(abs(
                removed_contribution
            ) > 1e-10),

        genes_with_removed_contribution =
            length(unique(
                x$gene_id[
                    abs(removed_contribution) > 1e-10
                ]
            )),

        mean_removed_contribution =
            mean(removed_contribution),

        maximum_removed_contribution =
            max(removed_contribution)
    )
}

rankings_all <- do.call(
    rbind,
    rankings
)

activity <- do.call(
    rbind,
    activity
)

save_table(
    rankings_all,
    "complete_ablation_rankings",
    local = TRUE
)

save_table(
    activity,
    "ablation_perturbation_activity"
)

base <- rankings[["Balanced"]]

stopifnot(
    nrow(base) == 458
)

# ==================================================
# 5. GENE-RANK SENSITIVITY
# ==================================================

comparison <- list()
displacement <- list()

for (name in names(rankings)) {

    z <- merge(
        base[, c(
            "gene_id",
            "score",
            "priority_rank",
            "top25_including_ties"
        )],
        rankings[[name]][, c(
            "gene_id",
            "score",
            "priority_rank",
            "top25_including_ties"
        )],
        by = "gene_id",
        suffixes = c("_balanced", "_ablated")
    )

    stopifnot(nrow(z) == 458)

    z$rank_change <-
        z$priority_rank_ablated -
        z$priority_rank_balanced

    z$score_change <-
        z$score_ablated -
        z$score_balanced

    z$scenario <- name

    top_a <- z$top25_including_ties_balanced
    top_b <- z$top25_including_ties_ablated

    comparison[[name]] <- data.frame(
        scenario = name,
        common_genes = nrow(z),

        spearman_rank_correlation =
            cor(
                z$priority_rank_balanced,
                z$priority_rank_ablated,
                method = "spearman"
            ),

        balanced_top_set = sum(top_a),
        ablated_top_set = sum(top_b),

        shared_top_candidates =
            sum(top_a & top_b),

        top25_Jaccard =
            sum(top_a & top_b) /
            sum(top_a | top_b),

        genes_leaving_top_set =
            sum(top_a & !top_b),

        genes_entering_top_set =
            sum(!top_a & top_b),

        genes_with_changed_rank =
            sum(z$rank_change != 0),

        median_absolute_rank_change =
            median(abs(z$rank_change)),

        maximum_absolute_rank_change =
            max(abs(z$rank_change))
    )

    displacement[[name]] <- z
}

comparison <- do.call(rbind, comparison)
displacement <- do.call(rbind, displacement)

save_table(
    comparison,
    "active_ablation_sensitivity_summary"
)

save_table(
    displacement,
    "candidate_rank_displacements",
    local = TRUE
)

print(activity)
print(comparison)

# ==================================================
# 6. TOP-CANDIDATE ROBUSTNESS
# ==================================================

gene_summary <- do.call(
    rbind,
    lapply(
        split(
            rankings_all,
            rankings_all$gene_id
        ),
        function(z) {

            stopifnot(
                nrow(z) == length(weights)
            )

            data.frame(
                gene_id = z$gene_id[1],

                scenarios_evaluated = nrow(z),

                top25_scenarios = sum(
                    z$top25_including_ties
                ),

                best_rank =
                    min(z$priority_rank),

                worst_rank =
                    max(z$priority_rank),

                median_rank =
                    median(z$priority_rank),

                top25_every_scenario =
                    all(z$top25_including_ties)
            )
        }
    )
)

symbol_table <- unique(
    x[, c("gene_id", "gene_symbol")]
)

stopifnot(
    !anyDuplicated(symbol_table$gene_id)
)

gene_summary <- merge(
    gene_summary,
    symbol_table,
    by = "gene_id"
)

gene_summary <- gene_summary[
    order(
        -gene_summary$top25_scenarios,
        gene_summary$worst_rank,
        gene_summary$gene_id
    ),
]

save_table(
    gene_summary,
    "candidate_ablation_robustness"
)

robust <- gene_summary[
    gene_summary$top25_every_scenario,
]

save_table(
    robust,
    "all_ablation_robust_top25_candidates"
)

cat(
    "\nGenes in top-25 sets across all",
    length(weights),
    "scenarios:", nrow(robust), "\n"
)

print(robust)

# ==================================================
# 7. EVIDENCE-LAYER ACTIVITY FIGURE
# ==================================================

component_summary <- data.frame(
    component = components,

    nonzero_lineage_records =
        colSums(abs(m) > 1e-10),

    mean_score = colMeans(m),

    maximum_score = apply(m, 2, max)
)

component_summary$nonzero_fraction <-
    component_summary$nonzero_lineage_records /
    nrow(x)

save_table(
    component_summary,
    "candidate_evidence_component_summary"
)

component_labels <- c(
    pathway_support_score = "Pathway support",

    gene_expression_support_score =
        "Gene-expression support",

    expression_direction_stability_score =
        "Expression-direction stability",

    regulatory_support_score =
        "Regulatory support",

    genetic_context_score =
        "Local genetic context",

    external_disease_score =
        "External disease evidence"
)

component_summary$label <-
    unname(component_labels[
        component_summary$component
    ])

p <- ggplot(
    component_summary,
    aes(
        nonzero_fraction,
        reorder(label, nonzero_fraction)
    )
) +
    geom_col(
        fill = "#2166AC",
        width = .65
    ) +
    geom_text(
        aes(
            label = paste0(
                nonzero_lineage_records,
                "/540"
            )
        ),
        hjust = -.1
    ) +
    scale_x_continuous(
        labels = scales::label_percent(),
        breaks = seq(0, 1, .25),
        limits = c(0, 1.15)
    ) +
    labs(
        title = "Candidate evidence-layer coverage",
        subtitle = "540 candidate-lineage records; 458 unique genes",
        x = "Fraction with nonzero component score",
        y = NULL,
        caption = paste(
            "Nonzero scores reflect recorded evidence inputs.",
            "They are not probabilities of target validity."
        )
    )

save_plot(
    p,
    "I10_Candidate_evidence_coverage"
)

# ==================================================
# 8. ACTIVE ABLATION SENSITIVITY FIGURES
# ==================================================

labels <- c(
    Balanced = "Balanced baseline",
    No_pathway = "Remove pathway",
    No_expression = "Remove expression",
    No_stability = "Remove stability",
    No_regulatory = "Remove regulatory support",
    No_local_genetics = "Remove local genetics",
    No_external_disease = "Remove external disease",
    No_local_genetics_or_external =
        "Remove local genetics + external disease",
    Transcriptomic_only =
        "Pathway, expression and stability only"
)

d <- comparison[
    comparison$scenario != "Balanced",
]

d$label <- unname(
    labels[d$scenario]
)

p <- ggplot(
    d,
    aes(
        top25_Jaccard,
        reorder(label, top25_Jaccard)
    )
) +
    geom_segment(
        aes(
            x = 0,
            xend = top25_Jaccard,
            yend = reorder(
                label,
                top25_Jaccard
            )
        ),
        colour = "#B6C1CB",
        linewidth = .8
    ) +
    geom_point(
        colour = "#2166AC",
        size = 4
    ) +
    geom_text(
        aes(
            label = sprintf(
                "%.3f",
                top25_Jaccard
            )
        ),
        nudge_y = .2,
        size = 3.5
    ) +
    scale_x_continuous(
        limits = c(0, 1),
        breaks = seq(0, 1, .25),
        labels = function(x) {
            sprintf("%.2f", x)
        }
    ) +
    scale_y_discrete(
        expand = expansion(add = .6)
    ) +
    labs(
        title = "Candidate prioritisation sensitivity to evidence ablation",
        subtitle = "Top-25 sets include ties",
        x = "Jaccard similarity with balanced baseline",
        y = NULL,
        caption = paste(
            "Each scenario removes specified score contributions",
            "before gene-level aggregation and reranking.",
            "Candidate eligibility remains fixed."
        )
    )

save_plot(
    p,
    "I11_Active_ablation_top25_Jaccard",
    12, 7
)

p <- ggplot(
    d,
    aes(
        spearman_rank_correlation,
        reorder(
            label,
            spearman_rank_correlation
        )
    )
) +
    geom_point(
        colour = "#007F73",
        size = 4
    ) +
    geom_text(
        aes(
            label = sprintf(
                "%.3f",
                spearman_rank_correlation
            )
        ),
        nudge_y = .2,
        size = 3.5
    ) +
    scale_y_discrete(
        expand = expansion(add = .6)
    ) +
    scale_x_continuous(
        labels = function(x) sprintf("%.2f", x)
    ) +
    labs(
        title = "Global gene-ranking stability under evidence removal",
        subtitle = "458 genes in every scenario",
        x = "Spearman rank correlation",
        y = NULL,
        caption = paste(
            "High global agreement can coexist with",
            "substantial changes among top-ranked candidates."
        )
    )

save_plot(
    p,
    "I12_Active_ablation_rank_correlation",
    12, 7
)

# ==================================================
# 9. LOCAL GENETIC AND EXTERNAL EVIDENCE ABLATION
# ==================================================

z <- displacement[
    displacement$scenario %in% c(
        "No_local_genetics",
        "No_external_disease",
        "No_local_genetics_or_external"
    ),
]

z$label <- unname(
    labels[z$scenario]
)

z$baseline_top25 <- ifelse(
    z$top25_including_ties_balanced,
    "Balanced top-25",
    "Other candidates"
)

p <- ggplot(
    z,
    aes(
        priority_rank_balanced,
        priority_rank_ablated,
        colour = baseline_top25
    )
) +
    geom_point(
        size = 1.4,
        alpha = .7
    ) +
    geom_abline(
        slope = 1,
        intercept = 0,
        linetype = 2
    ) +
    facet_wrap(~label) +
    scale_colour_manual(
        values = c(
            "Balanced top-25" = "#D55E00",
            "Other candidates" = "#2166AC"
        )
    ) +
    coord_equal() +
    labs(
        title = "Candidate rank changes after evidence removal",
        subtitle = "All 458 genes reranked in each scenario",
        x = "Balanced baseline rank",
        y = "Rank after ablation",
        colour = NULL,
        caption = paste(
            "Ranks are conditional on the original candidate universe.",
            "The diagonal represents unchanged rank."
        )
    )

save_plot(
    p,
    "I13_Genetic_ablation_rank_displacement",
    14, 6
)

# ==================================================
# 10. BASELINE TOP-CANDIDATE RANK HEATMAP
# ==================================================

baseline_top <- base$gene_id[
    base$top25_including_ties
]

heat <- rankings_all[
    rankings_all$gene_id %in% baseline_top,
]

heat <- merge(
    heat,
    symbol_table,
    by = "gene_id"
)

heat$display <- ifelse(
    is.na(heat$gene_symbol) |
    heat$gene_symbol == "",
    heat$gene_id,
    heat$gene_symbol
)

# Ensure labels identify unique genes.

label_map <- unique(
    heat[, c("gene_id", "display")]
)

duplicate_label <- duplicated(
    label_map$display
) | duplicated(
    label_map$display,
    fromLast = TRUE
)

label_map$display[duplicate_label] <- paste(
    label_map$display[duplicate_label],
    label_map$gene_id[duplicate_label],
    sep = " | "
)

heat$display <- label_map$display[
    match(
        heat$gene_id,
        label_map$gene_id
    )
]

ordered <- base[
    base$gene_id %in% baseline_top,
]

ordered <- ordered[
    order(
        ordered$priority_rank,
        ordered$gene_id
    ),
]

display_order <- label_map$display[
    match(
        ordered$gene_id,
        label_map$gene_id
    )
]

heat$display <- factor(
    heat$display,
    levels = rev(display_order)
)

heat$scenario_label <- factor(
    unname(labels[heat$scenario]),
    levels = unname(labels[names(weights)])
)

p <- ggplot(
    heat,
    aes(
        scenario_label,
        display,
        fill = priority_rank
    )
) +
    geom_tile(
        colour = "white",
        linewidth = .3
    ) +
    geom_text(
        aes(
            label = priority_rank,
            colour = priority_rank > 40
        ),
        size = 2.6
    ) +
    scale_colour_manual(
        values = c(
            "TRUE" = "white",
            "FALSE" = "#243447"
        ),
        guide = "none"
    ) +
    scale_fill_gradient(
        low = "#E8F1F8",
        high = "#2166AC"
    ) +
    labs(
        title = "Balanced top-candidate sensitivity across ablations",
        subtitle = "Lower ranks indicate higher research priority",
        x = NULL,
        y = NULL,
        fill = "Rank",
        caption = paste(
            "Original baseline top-25 genes, including ties.",
            "Research prioritisation only;",
            "not validated therapeutic targets."
        )
    ) +
    theme(
        axis.text.x = element_text(
            angle = 45,
            hjust = 1
        ),
        axis.text.y = element_text(
            size = 9
        )
    )

save_plot(
    p,
    "I14_Candidate_ablation_rank_heatmap",
    14, 11
)

# ==================================================
# 11. VALIDATION
# ==================================================

validation <- data.frame(
    check = c(
        "All 540 candidate-lineage records retained",
        "All 458 unique genes retained",
        "Four historical score formulae reproduced",
        "Four historical gene rankings reproduced",
        "MHC perturbation activity quantified",
        "Nine ranking scenarios evaluated",
        "Six individual evidence removals evaluated",
        "Gene-level maximum score recalculated",
        "Top-25 ties retained",
        "No causal or therapeutic validation inferred"
    ),
    status = rep("PASS", 10)
)

stopifnot(
    nrow(comparison) == 9,
    nrow(activity) == 9,
    nrow(rankings_all) == 9 * 458,
    all(comparison$common_genes == 458)
)

save_table(
    validation,
    "candidate_ablation_validation"
)

writeLines(
    capture.output(sessionInfo()),
    file.path(
        out,
        "provenance",
        "R_session_info.txt"
    )
)

cat("\nACTIVE EVIDENCE ABLATION FINISHED\n")
