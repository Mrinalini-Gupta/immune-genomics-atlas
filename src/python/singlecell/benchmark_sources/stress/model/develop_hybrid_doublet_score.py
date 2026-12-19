
import hashlib
import json
import sys

from pathlib import Path

import numpy as np
import pandas as pd

from sklearn.metrics import (
    roc_auc_score,
    average_precision_score
)


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def digest(path):
    return hashlib.sha256(
        Path(path).read_bytes()
    ).hexdigest()


def save_json(path, value):
    Path(path).write_text(
        json.dumps(value, indent=2, allow_nan=False) + "\n"
    )


def build_scores(pred, thresholds, cfg):

    # This function does not use any ground-truth labels.
    # It can be reused on an independent validation cohort.

    scored = pred["doublet_scored"].to_numpy(dtype=bool)
    basic = pred["flag_basic_qc"].to_numpy(dtype=bool)

    require(
        np.array_equal(scored, ~basic),
        "Unexpected basic-QC scoring inventory"
    )

    eligible = pred.loc[scored].copy()

    require(
        eligible["cell_id"].is_unique,
        "Duplicate eligible cell identities"
    )

    scores = eligible[[
        "cell_id", "donor_id"
    ]].copy()

    scores["M01_scrublet"] = eligible[
        "doublet_score"
    ].to_numpy(dtype=float)

    for method, feature, prefix in [
        ("M02_count_z", "total_counts", "count"),
        ("M03_gene_z", "detected_genes", "gene")
    ]:

        centers = eligible["donor_id"].map(
            thresholds[f"{prefix}_log_median"]
        ).to_numpy(dtype=float)

        scales = cfg["mad_consistency_factor"] * (
            eligible["donor_id"].map(
                thresholds[f"{prefix}_log_mad"]
            ).to_numpy(dtype=float)
        )

        require(
            np.all(np.isfinite(centers))
            and np.all(np.isfinite(scales))
            and np.all(scales > 0),
            "Invalid donor robust scaling"
        )

        scores[method] = (
            np.log1p(
                eligible[feature].to_numpy(dtype=float)
            ) - centers
        ) / scales

    scrublet_rank = eligible.groupby(
        "donor_id", observed=True
    )["doublet_score"].rank(
        method="average", pct=True
    ).to_numpy(dtype=float)

    gene_rank = eligible.groupby(
        "donor_id", observed=True
    )["detected_genes"].rank(
        method="average", pct=True
    ).to_numpy(dtype=float)

    method_names = [
        "M04_gene_rank",
        "M05_hybrid_25",
        "M06_hybrid_50",
        "M07_hybrid_75",
        "M08_scrublet_rank"
    ]

    for method, weight in zip(
        method_names,
        cfg["scrublet_rank_weights"]
    ):

        scores[method] = (
            weight * scrublet_rank
            + (1.0 - weight) * gene_rank
        )

    methods = [
        c for c in scores.columns
        if c.startswith("M")
    ]

    require(
        len(methods) == 8
        and np.all(np.isfinite(
            scores[methods].to_numpy()
        )),
        "Invalid candidate score inventory"
    )

    return scores


def main():

    QC = Path(sys.argv[1])
    TRUTH = Path(sys.argv[2])
    RUN = Path(sys.argv[3])

    cfg = json.loads(
        (RUN / "hybrid_configuration.json").read_text()
    )

    print("\n===== DEVELOPMENT A: BUILD TRUTH-FREE SCORES =====")

    pred = pd.read_csv(
        QC / "qc_predictions.tsv",
        sep="\t",
        float_precision="round_trip"
    )

    thresholds = pd.read_csv(
        QC / "donor_qc_thresholds.tsv",
        sep="\t",
        float_precision="round_trip"
    ).set_index("donor_id")

    require(
        len(pred) == 9540
        and pred["cell_id"].is_unique
        and thresholds.index.is_unique
        and len(thresholds) == 18,
        "Unexpected development inventory"
    )

    for field in [
        "flag_basic_qc", "doublet_scored",
        "flag_doublet", "exclude", "retain"
    ]:
        require(
            pred[field].dtype.kind == "b",
            f"Invalid Boolean field: {field}"
        )

    require(
        int(pred["flag_basic_qc"].sum()) == 429
        and int(pred["doublet_scored"].sum()) == 9111,
        "Unexpected baseline scoring inventory"
    )

    scores = build_scores(pred, thresholds, cfg)

    score_path = RUN / "candidate_scores.tsv"

    scores.to_csv(score_path, sep="\t", index=False)

    score_hash = digest(score_path)

    print("PASS: Eight candidate scores calculated.")
    print("Frozen candidate score SHA256:", score_hash)


    print("\n===== DEVELOPMENT B: OPEN GROUND TRUTH =====")

    truth = pd.read_csv(
        TRUTH, sep="\t", keep_default_na=False
    )

    require(
        len(truth) == 9540
        and truth["cell_id"].is_unique
        and set(truth["cell_id"]) == set(pred["cell_id"]),
        "Ground-truth identities differ"
    )

    data = pred.merge(
        truth[[
            "cell_id", "donor_id",
            "qc_class", "true_cell_type"
        ]],
        on="cell_id",
        validate="one_to_one",
        suffixes=("", "_truth")
    )

    require(
        len(data) == 9540
        and data["donor_id"].equals(data["donor_id_truth"]),
        "Ground-truth donor mapping differs"
    )

    class_names = [
        "clean_singlet",
        "low_depth",
        "high_mitochondrial",
        "heterotypic_doublet",
        "homotypic_doublet"
    ]

    expected = np.array([
        8550, 270, 180, 360, 180
    ], dtype=np.int64)

    labels = data["qc_class"].to_numpy()

    actual = np.column_stack([
        labels == c for c in class_names
    ]).astype(np.int64)

    require(
        np.array_equal(actual.sum(axis=0), expected)
        and np.all(actual.sum(axis=1) == 1),
        "Unexpected QC class inventory"
    )

    basic = data["flag_basic_qc"].to_numpy(dtype=bool)
    scored = data["doublet_scored"].to_numpy(dtype=bool)

    clean = labels == "clean_singlet"

    is_doublet = np.isin(
        labels,
        ["heterotypic_doublet", "homotypic_doublet"]
    )

    score_frame = scores.set_index("cell_id").loc[
        data.loc[scored, "cell_id"]
    ]

    methods = [
        c for c in score_frame.columns
        if c.startswith("M")
    ]

    basic_removed = actual[basic].sum(axis=0)
    scored_classes = actual[scored]

    baseline_call = (
        score_frame["M01_scrublet"].to_numpy() > 0.20
    )

    require(
        np.array_equal(
            baseline_call,
            data.loc[scored, "flag_doublet"].to_numpy()
        ),
        "Original Scrublet calls differ"
    )

    print("PASS: Baseline predictions reproduced.")


    print("\n===== DEVELOPMENT C: EXACT THRESHOLD SEARCH =====")

    sweeps = []
    method_results = []

    scored_doublets = is_doublet[scored]

    for method in methods:

        s = score_frame[method].to_numpy(dtype=float)

        auc = float(
            roc_auc_score(scored_doublets, s)
        )

        ap = float(
            average_precision_score(scored_doublets, s)
        )

        order = np.argsort(s, kind="stable")
        ordered = s[order]

        # Cumulative class counts allow every distinct
        # strict-greater-than threshold to be evaluated.

        cumulative = np.vstack([
            np.zeros((1, 5), dtype=np.int64),
            np.cumsum(scored_classes[order], axis=0)
        ])

        grid = np.unique(np.concatenate([
            ordered,
            [np.nextafter(ordered[0], -np.inf)]
        ]))

        if method == "M01_scrublet":
            grid = np.unique(
                np.concatenate([grid, [0.20]])
            )

        positions = np.searchsorted(
            ordered, grid, side="right"
        )

        flagged = (
            cumulative[-1] - cumulative[positions]
        )

        removed = flagged + basic_removed[None, :]

        tp = flagged[:, 3] + flagged[:, 4]
        fp = flagged[:, :3].sum(axis=1)

        doublet_precision = np.divide(
            tp,
            tp + fp,
            out=np.zeros(len(tp), dtype=float),
            where=(tp + fp) > 0
        )

        doublet_f1 = (
            2 * tp
            / (540 + tp + fp)
        )

        retained = 9540 - removed.sum(axis=1)

        residual_doublets = (
            540 - removed[:, 3] - removed[:, 4]
        )

        clean_retention = (
            1 - removed[:, 0] / 8550
        )

        heterotypic_removal = removed[:, 3] / 360
        homotypic_removal = removed[:, 4] / 180

        overall_removal = (
            removed[:, 1:].sum(axis=1) / 990
        )

        sweep = pd.DataFrame({
            "method": method,
            "threshold": grid,
            "auroc": auc,
            "average_precision": ap,
            "doublet_true_positive": tp,
            "doublet_false_positive": fp,
            "doublet_sensitivity": tp / 540,
            "doublet_specificity": 1 - fp / 8571,
            "doublet_precision": doublet_precision,
            "doublet_precision_defined": (tp + fp) > 0,
            "doublet_f1": doublet_f1,
            "clean_singlet_retention": clean_retention,
            "clean_singlets_removed": removed[:, 0],
            "heterotypic_removal": heterotypic_removal,
            "homotypic_removal": homotypic_removal,
            "low_depth_removal": removed[:, 1] / 270,
            "high_mitochondrial_removal": removed[:, 2] / 180,
            "overall_abnormality_removal": overall_removal,
            "final_retained": retained,
            "final_excluded": removed.sum(axis=1),
            "residual_doublets": residual_doublets,
            "residual_doublet_fraction": np.divide(
                residual_doublets,
                retained,
                out=np.zeros(len(retained), dtype=float),
                where=retained > 0
            ),
            "residual_fraction_defined": retained > 0
        })

        sweep["meets_retention"] = (
            clean_retention
            >= cfg["minimum_clean_singlet_retention"]
        )

        sweep["meets_all_targets"] = (
            sweep["meets_retention"]
            & (
                heterotypic_removal
                >= cfg["minimum_heterotypic_removal"]
            )
            & (
                overall_removal
                >= cfg["minimum_overall_abnormality_removal"]
            )
            & (
                auc >= cfg["minimum_doublet_auroc"]
            )
        )

        sweeps.append(sweep)

        feasible = sweep.loc[
            sweep["meets_retention"]
        ].copy()

        require(
            len(feasible) > 0,
            f"No retention-feasible threshold: {method}"
        )

        # Prefer all-target candidates, then abnormality
        # removal, clean retention and doublet F1.

        selected = feasible.sort_values(
            [
                "meets_all_targets",
                "overall_abnormality_removal",
                "clean_singlet_retention",
                "doublet_f1",
                "threshold"
            ],
            ascending=False,
            kind="stable"
        ).iloc[0]

        result = selected.to_dict()

        result["thresholds_evaluated"] = len(sweep)

        result["thresholds_meeting_all_targets"] = int(
            sweep["meets_all_targets"].sum()
        )

        method_results.append(result)

        print(
            method,
            "| AUROC:", round(auc, 4),
            "| AP:", round(ap, 4),
            "| Threshold:", round(result["threshold"], 6),
            "| Clean retention:",
            round(result["clean_singlet_retention"], 4),
            "| Heterotypic:",
            round(result["heterotypic_removal"], 4),
            "| Homotypic:",
            round(result["homotypic_removal"], 4),
            "| Overall:",
            round(result["overall_abnormality_removal"], 4),
            "| All targets:",
            result["meets_all_targets"],
            flush=True
        )


    print("\n===== DEVELOPMENT D: SELECT CANDIDATE =====")

    all_sweeps = pd.concat(
        sweeps, ignore_index=True
    )

    comparison = pd.DataFrame(method_results)

    comparison = comparison.sort_values(
        [
            "meets_all_targets",
            "overall_abnormality_removal",
            "clean_singlet_retention",
            "doublet_f1",
            "auroc",
            "method"
        ],
        ascending=[
            False, False, False, False, False, True
        ],
        kind="stable"
    ).reset_index(drop=True)

    candidate = comparison.iloc[0].to_dict()

    all_sweeps.to_csv(
        RUN / "all_candidate_thresholds.tsv",
        sep="\t", index=False
    )

    comparison.to_csv(
        RUN / "method_performance_comparison.tsv",
        sep="\t", index=False
    )

    baseline = all_sweeps.loc[
        (all_sweeps["method"] == "M01_scrublet")
        & (all_sweeps["threshold"] == 0.20)
    ].iloc[0].to_dict()

    require(
        baseline["final_retained"] == 8953
        and baseline["doublet_true_positive"] == 149
        and baseline["doublet_false_positive"] == 9
        and np.isclose(
            baseline["auroc"],
            0.8063901960530124,
            rtol=0, atol=1e-12
        ),
        "Historical baseline was not reproduced"
    )

    print("\nMETHOD COMPARISON:")

    print(comparison[[
        "method",
        "threshold",
        "auroc",
        "average_precision",
        "clean_singlet_retention",
        "heterotypic_removal",
        "homotypic_removal",
        "overall_abnormality_removal",
        "residual_doublets",
        "meets_all_targets"
    ]].round(4).to_string(index=False))

    print("\nSELECTED DEVELOPMENT CANDIDATE:")
    print(json.dumps(candidate, indent=2, allow_nan=False))


    print("\n===== DEVELOPMENT E: RECONSTRUCT CANDIDATE CALLS =====")

    chosen_scores = score_frame[
        candidate["method"]
    ].to_numpy(dtype=float)

    calls = np.zeros(len(data), dtype=bool)

    calls[scored] = (
        chosen_scores > candidate["threshold"]
    )

    excluded = basic | calls

    require(
        int(excluded.sum()) == candidate["final_excluded"]
        and int(np.sum(calls & is_doublet))
            == candidate["doublet_true_positive"]
        and int(np.sum(calls & ~is_doublet))
            == candidate["doublet_false_positive"]
        and int(np.sum(~excluded & is_doublet))
            == candidate["residual_doublets"],
        "Candidate decision accounting failed"
    )

    full_score = np.full(len(data), np.nan)
    full_score[scored] = chosen_scores

    predictions = pd.DataFrame({
        "cell_id": data["cell_id"],
        "donor_id": data["donor_id"],
        "candidate_score": full_score,
        "doublet_scored": scored,
        "flag_basic_qc": basic,
        "candidate_flag_doublet": calls,
        "candidate_exclude": excluded,
        "candidate_retain": ~excluded
    })

    predictions.to_csv(
        RUN / "hybrid_development_predictions.tsv",
        sep="\t", index=False
    )


    print("\n===== DEVELOPMENT F: DONOR AND CELL-TYPE SAFEGUARDS =====")

    donor_rows = []

    for donor in sorted(data["donor_id"].unique()):

        mask = data["donor_id"].to_numpy() == donor

        donor_clean = mask & clean
        donor_doublet = mask & is_doublet
        donor_abnormal = mask & ~clean

        require(
            donor_clean.sum() == 475
            and donor_doublet.sum() == 30
            and donor_abnormal.sum() == 55,
            "Unexpected donor class inventory"
        )

        donor_rows.append({
            "donor_id": str(donor),
            "clean_retention": float(
                (~excluded[donor_clean]).mean()
            ),
            "doublet_removal": float(
                excluded[donor_doublet].mean()
            ),
            "abnormality_removal": float(
                excluded[donor_abnormal].mean()
            ),
            "retained_droplets": int(
                np.sum(mask & ~excluded)
            )
        })

    donor_table = pd.DataFrame(donor_rows)

    donor_table.to_csv(
        RUN / "hybrid_donor_performance.tsv",
        sep="\t", index=False
    )

    type_rows = []

    for cell_type in sorted(
        data.loc[clean, "true_cell_type"].unique()
    ):

        mask = clean & (
            data["true_cell_type"].to_numpy() == cell_type
        )

        type_rows.append({
            "cell_type": str(cell_type),
            "original_clean_singlets": int(mask.sum()),
            "retained_clean_singlets": int(
                np.sum(mask & ~excluded)
            ),
            "clean_retention": float(
                (~excluded[mask]).mean()
            )
        })

    type_table = pd.DataFrame(type_rows)

    type_table.to_csv(
        RUN / "hybrid_cell_type_retention.tsv",
        sep="\t", index=False
    )

    group_rows = []

    for group in sorted(data["disease_group"].unique()):

        mask = clean & (
            data["disease_group"].to_numpy() == group
        )

        group_rows.append({
            "disease_group": str(group),
            "clean_singlets": int(mask.sum()),
            "clean_retention": float(
                (~excluded[mask]).mean()
            )
        })

    pd.DataFrame(group_rows).to_csv(
        RUN / "hybrid_group_retention.tsv",
        sep="\t", index=False
    )

    print("\nDonor-level performance:")
    print(donor_table.round(4).to_string(index=False))

    print("\nCell-type retention:")
    print(type_table.round(4).to_string(index=False))

    require(
        digest(score_path) == score_hash,
        "Candidate score file changed after truth access"
    )


    print("\n===== DEVELOPMENT G: SAVE CANDIDATE SPECIFICATION =====")

    weight_map = {
        "M04_gene_rank": 0.0,
        "M05_hybrid_25": 0.25,
        "M06_hybrid_50": 0.50,
        "M07_hybrid_75": 0.75,
        "M08_scrublet_rank": 1.0
    }

    candidate_spec = {
        "selected_method": candidate["method"],
        "threshold": candidate["threshold"],
        "threshold_rule": "strictly_greater_than",
        "scrublet_weight": weight_map.get(
            candidate["method"]
        ),
        "scoring_configuration": cfg,
        "basic_qc_configuration": json.loads(
            (QC / "qc_configuration.json").read_text()
        ),
        "score_source_sha256": digest(
            Path(__file__)
        ),
        "selection_used_development_truth": True,
        "meets_development_targets": bool(
            candidate["meets_all_targets"]
        ),
        "independent_validation_required": True,
        "independent_validation_completed": False,
        "approved_for_real_data": False
    }

    save_json(
        RUN / "selected_candidate_specification.json",
        candidate_spec
    )

    report = {
        "status": "synthetic_hybrid_development_completed",
        "synthetic_only": True,
        "development_dataset_only": True,
        "methods_evaluated": len(methods),
        "total_thresholds_evaluated": len(all_sweeps),
        "methods_meeting_all_targets": int(
            comparison["meets_all_targets"].sum()
        ),
        "baseline": baseline,
        "selected_candidate": candidate,
        "method_comparison": method_results,
        "minimum_donor_clean_retention": float(
            donor_table["clean_retention"].min()
        ),
        "minimum_cell_type_clean_retention": float(
            type_table["clean_retention"].min()
        ),
        "minimum_disease_group_clean_retention": min(
            r["clean_retention"] for r in group_rows
        ),
        "all_donors_retained": bool(
            (donor_table["retained_droplets"] > 0).all()
        ),
        "frozen_candidate_scores_preserved": True,
        "candidate_scores_used_ground_truth": False,
        "threshold_selection_used_ground_truth": True,
        "independent_validation_completed": False,
        "candidate_approved_for_downstream_analysis": False,
        "real_data_threshold_approved": False,
        "replacement_filtered_matrix_created": False
    }

    save_json(
        RUN / "hybrid_development_results.json",
        report
    )

    print("\n===== FINAL DEVELOPMENT RESULTS =====")
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
