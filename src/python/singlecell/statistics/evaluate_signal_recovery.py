#!/usr/bin/env python3
"""Evaluate frozen synthetic pseudobulk differential expression results."""


# Portable runtime integrity anchor interface.
import hashlib as _portable_hashlib
import json as _portable_json
import os as _portable_os
from pathlib import Path as _PortablePath


def _portable_expected(role):

    anchor_path = _PortablePath(
        _portable_os.environ["IGA_STATISTICAL_ANCHORS"]
    )

    payload = anchor_path.read_bytes()

    expected = _portable_os.environ[
        "IGA_STATISTICAL_ANCHORS_SHA256"
    ]

    observed = _portable_hashlib.sha256(
        payload
    ).hexdigest()

    if observed != expected:
        raise RuntimeError(
            "Runtime integrity anchor manifest changed"
        )

    value = _portable_json.loads(payload)[role]

    if (
        not isinstance(value, str)
        or len(value) != (
            40 if role == "repository_commit" else 64
        )
        or any(
            c not in "0123456789abcdef"
            for c in value
        )
    ):
        raise RuntimeError(
            "Invalid runtime integrity anchor: " + role
        )

    return value



import argparse
import gc
import hashlib
import json
import subprocess

from pathlib import Path
from datetime import datetime, timezone

import numpy as np
import pandas as pd


DATASETS = ["A1", "A2", "B1", "B2", "C1", "C2", "D1"]

TYPES = [
    "Macrophage",
    "Monocyte",
    "T_cell",
    "B_cell",
    "Fibroblast",
    "Endothelial"
]

CONTRASTS = [
    "RA_vs_HC",
    "PsA_vs_HC",
    "RA_vs_PsA"
]

KEYS = [
    "dataset",
    "cell_type",
    "contrast",
    "gene_id"
]

ALPHA = 0.05

POLICIES = {
    "edgeR_dataset": ("edgeR", "FDR_dataset"),
    "edgeR_family": ("edgeR", "FDR_family"),
    "DESeq2_dataset": ("DESeq2", "FDR_dataset"),
    "DESeq2_family": ("DESeq2", "FDR_family"),
    "consensus_dataset": ("consensus", None)
}


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def sha(path):

    h = hashlib.sha256()

    with path.open("rb") as stream:

        for block in iter(
            lambda: stream.read(1048576), b""
        ):
            h.update(block)

    return h.hexdigest()


def read_json(path):
    return json.loads(path.read_text())


def write_json(path, value):

    path.write_text(
        json.dumps(
            value, indent=2, allow_nan=False
        ) + "\n"
    )


def table(path):

    return pd.read_csv(
        path,
        sep="\t",
        low_memory=False
    )


def save(frame, path):

    frame.to_csv(
        path,
        sep="\t",
        index=False,
        float_format="%.15g",
        na_rep="NA"
    )


def git(*args):

    return subprocess.check_output(
        ["git", *args],
        text=True
    ).strip()


def ratio(numerator, denominator):

    return (
        float(numerator / denominator)
        if denominator > 0
        else None
    )


def records(frame):

    return json.loads(
        frame.to_json(orient="records")
    )


def main():

    parser = argparse.ArgumentParser(
        description=__doc__
    )

    for name in [
        "pseudobulk",
        "design",
        "edger",
        "deseq2",
        "independent",
        "output"
    ]:

        parser.add_argument(
            "--" + name,
            type=Path,
            required=True
        )

    args = parser.parse_args()

    root = Path.cwd().resolve()

    pb = args.pseudobulk.resolve()
    des = args.design.resolve()
    edger = args.edger.resolve()
    deseq = args.deseq2.resolve()
    ind = args.independent.resolve()
    run = args.output.resolve()

    head = git("rev-parse", "HEAD")

    def guard():

        require(
            git("rev-parse", "HEAD") == head
            and git("rev-parse", "origin/main") == head
            and git("branch", "--show-current") == "main"
            and not git("status", "--porcelain"),
            "Repository state changed"
        )

    guard()

    require(
        run.is_dir()
        and run.is_relative_to(root / "scratch")
        and not (run / "validation.json").exists(),
        "Invalid output directory"
    )

    print("================================================")
    print("IMMUNE GENOMICS ATLAS")
    print("CODE 18D.8C")
    print("SIMULATION SIGNAL RECOVERY")
    print("================================================")

    print("\n===== 1. VERIFY FROZEN STATISTICAL INPUTS =====")

    protected = {}

    def protect(path, expected):

        require(
            path.is_file()
            and path.resolve() == path
            and path.is_relative_to(root)
            and sha(path) == expected,
            f"Input fingerprint differs: {path}"
        )

        protected[path] = expected

    for folder, status, count in [
        (
            pb,
            "single_cell_pseudobulk_aggregation_review_ready",
            35
        ),
        (
            des,
            "single_cell_pseudobulk_design_review_ready",
            14
        ),
        (
            edger,
            "single_cell_edger_review_ready",
            14
        ),
        (
            deseq,
            "single_cell_deseq2_review_ready",
            16
        )
    ]:

        validation_path = folder / "validation.json"

        validation = read_json(validation_path)

        require(
            validation["status"] == status
            and validation["published_commit"] == head
            and len(validation["output_checksums"]) == count,
            f"Incomplete checkpoint: {folder.name}"
        )

        protect(validation_path, sha(validation_path))

        for name, expected in (
            validation["output_checksums"].items()
        ):

            path = folder / name

            require(
                path.resolve().is_relative_to(folder),
                "Unsafe manifest path"
            )

            protect(path, expected)

    anchors = {
        pb / "gene_inventory.tsv":
            _portable_expected('pb_genes'),

        des / "gene_filter_inventory.tsv":
            _portable_expected('design_filters'),

        edger / "edger_results.tsv":
            _portable_expected('edger_results'),

        deseq / "deseq2_results.tsv":
            _portable_expected('deseq2_results'),

        deseq / "edger_deseq2_matched_results.tsv":
            _portable_expected('matched_de_results')
    }

    for path, expected in anchors.items():

        require(
            protected[path] == expected,
            f"Historical anchor differs: {path.name}"
        )

    print("PASS: All 79 frozen analytical artifacts.")
    print("PASS: Four prior validation records.")

    print("\n===== 2. VERIFY ORIGINAL SIMULATION GENE TRUTH =====")

    truth_path = ind / "clean/gene_ground_truth.tsv"

    require(
        truth_path.is_file(),
        f"Original gene truth missing: {truth_path}"
    )

    truth_sha = sha(truth_path)

    protect(truth_path, truth_sha)

    truth = table(truth_path)

    required = {
        "gene_id",
        "ra_macrophage_log2fc"
    }

    require(
        required.issubset(truth.columns),
        "Gene truth schema differs: "
        + repr(list(truth.columns))
    )

    genes = table(
        pb / "gene_inventory.tsv"
    )["gene_id"]

    require(
        len(truth) == 3000
        and truth["gene_id"].is_unique
        and len(genes) == 3000
        and genes.is_unique
        and set(truth["gene_id"]) == set(genes),
        "Original gene inventory differs"
    )

    truth = truth.set_index("gene_id").loc[
        genes.to_list()
    ].reset_index()

    truth["ra_macrophage_log2fc"] = pd.to_numeric(
        truth["ra_macrophage_log2fc"],
        errors="raise"
    )

    effects = truth["ra_macrophage_log2fc"].to_numpy()

    require(
        np.isfinite(effects).all()
        and set(effects).issubset({-1.0, 0.0, 1.0}),
        "Unexpected programmed effect magnitudes"
    )

    observed_up = set(
        truth.loc[
            truth["ra_macrophage_log2fc"] == 1,
            "gene_id"
        ]
    )

    observed_down = set(
        truth.loc[
            truth["ra_macrophage_log2fc"] == -1,
            "gene_id"
        ]
    )

    expected_up = {
        f"SYN_GENE_{i:05d}"
        for i in range(261, 291)
    }

    expected_down = {
        f"SYN_GENE_{i:05d}"
        for i in range(291, 321)
    }

    require(
        observed_up == expected_up
        and observed_down == expected_down,
        "Saved truth disagrees with the intended signal specification"
    )

    # Look for a pre-existing gene-truth checksum in
    # upstream validation or checksum manifests.
    # A current checksum alone is not a historical anchor.

    historical_truth_anchors = []

    def find_truth_anchors(obj, source):

        if isinstance(obj, dict):

            for key, value in obj.items():

                if (
                    isinstance(key, str)
                    and key.endswith("gene_ground_truth.tsv")
                    and isinstance(value, str)
                    and len(value) == 64
                    and all(
                        c in "0123456789abcdef"
                        for c in value.lower()
                    )
                ):

                    historical_truth_anchors.append({
                        "source": str(
                            source.relative_to(root)
                        ),
                        "manifest_key": key,
                        "sha256": value.lower()
                    })

                elif isinstance(value, (dict, list)):

                    find_truth_anchors(value, source)

        elif isinstance(obj, list):

            for value in obj:

                if isinstance(value, (dict, list)):

                    find_truth_anchors(value, source)

    candidate_manifests = {
        ind / "validation.json",
        ind / "clean/validation.json"
    }

    for directory in [ind, ind / "clean"]:

        for pattern in [
            "*checksum*.json",
            "*manifest*.json"
        ]:

            candidate_manifests.update(
                directory.glob(pattern)
            )

    for candidate in sorted(candidate_manifests):

        if candidate.is_file():

            before = len(historical_truth_anchors)

            find_truth_anchors(
                read_json(candidate),
                candidate
            )

            if len(historical_truth_anchors) > before:

                protect(candidate, sha(candidate))

    require(
        all(
            item["sha256"] == truth_sha
            for item in historical_truth_anchors
        ),
        "Historical gene truth checksum differs"
    )

    print("PASS: 3,000 original gene identifiers.")
    print("PASS: Exactly 30 upregulated signal genes.")
    print("PASS: Exactly 30 downregulated signal genes.")
    print("PASS: Exact expected signal identities and effect sizes.")
    print("Gene truth SHA256:", truth_sha)
    print(
        "Historical gene truth checksum references:",
        len(historical_truth_anchors)
    )

    if not historical_truth_anchors:

        print(
            "NOTE: No pre-existing gene truth checksum "
            "was located in the searched manifests."
        )

        print(
            "Truth is structurally validated and "
            "fingerprinted at this stage."
        )

    save(
        truth,
        run / "verified_gene_truth.tsv"
    )

    write_json(
        run / "signal_recovery_configuration.json",
        {
            "synthetic_only": True,
            "primary_policy": "edgeR_dataset",
            "primary_dataset": "A1",
            "oracle_dataset": "D1",
            "policies": list(POLICIES),
            "fdr_threshold": ALPHA,
            "programmed_signal_genes": 60,
            "programmed_signal_hypotheses_per_dataset": 120,
            "evaluation_truth":
                "programmed_disease_expression_coefficients",
            "relative_expression_null_identical_to_programmed_null":
                False,
            "full_universe_includes_filtered_genes": True,
            "matched_analysis_uses_original_fdr_values": True,
            "zero_discovery_fdp_defined_as_null": True,
            "simulation_gene_truth_sha256": truth_sha,
            "historical_gene_truth_anchors":
                historical_truth_anchors,
            "thresholds_retuned": False,
            "models_refitted": False
        }
    )

    print("\n===== 3. CONSTRUCT COMPLETE EVALUATION UNIVERSE =====")

    filters = table(
        des / "gene_filter_inventory.tsv"
    )

    filter_keys = [
        "dataset", "cell_type", "gene_id"
    ]

    require(
        len(filters) == 126000
        and not filters.duplicated(filter_keys).any()
        and set(filters["dataset"]) == set(DATASETS)
        and set(filters["cell_type"]) == set(TYPES)
        and set(filters["gene_id"]) == set(genes)
        and set(filters["retained"]).issubset({0, 1}),
        "Unexpected gene filtering inventory"
    )

    filter_sizes = filters.groupby(
        ["dataset", "cell_type"]
    ).size()

    require(
        len(filter_sizes) == 42
        and (filter_sizes == 3000).all()
        and int(filters["retained"].sum()) == 70331,
        "Unexpected filtering dimensions"
    )

    universe = filters[
        filter_keys + ["retained"]
    ].merge(
        pd.DataFrame({"contrast": CONTRASTS}),
        how="cross"
    )

    universe = universe.merge(
        truth[
            ["gene_id", "ra_macrophage_log2fc"]
        ],
        on="gene_id",
        validate="many_to_one"
    )

    universe["programmed_log2fc"] = np.where(
        (universe["cell_type"] == "Macrophage")
        & universe["contrast"].isin(
            ["RA_vs_HC", "RA_vs_PsA"]
        ),
        universe["ra_macrophage_log2fc"],
        0.0
    )

    universe["programmed_signal"] = (
        universe["programmed_log2fc"] != 0
    )

    universe["eligible"] = (
        universe["retained"] == 1
    )

    common = filters.groupby(
        ["cell_type", "gene_id"]
    )["retained"].sum().eq(len(DATASETS))

    common = common.rename(
        "eligible_all_seven"
    ).reset_index()

    frozen_common = table(
        des / "common_gene_inventory.tsv"
    )

    common_check = common.merge(
        frozen_common[
            [
                "cell_type",
                "gene_id",
                "common_all_seven"
            ]
        ],
        on=["cell_type", "gene_id"],
        validate="one_to_one"
    )

    require(
        len(common_check) == 18000
        and np.array_equal(
            common_check["eligible_all_seven"].astype(int),
            common_check["common_all_seven"]
        )
        and int(common["eligible_all_seven"].sum()) == 9479,
        "Frozen common gene inventory differs"
    )

    universe = universe.merge(
        common,
        on=["cell_type", "gene_id"],
        validate="many_to_one"
    )

    require(
        len(universe) == 378000
        and not universe.duplicated(KEYS).any()
        and int(universe["eligible"].sum()) == 210993
        and int(universe["programmed_signal"].sum()) == 840
        and (
            universe.groupby("dataset")[
                "programmed_signal"
            ].sum() == 120
        ).all(),
        "Unexpected full evaluation universe"
    )

    print("PASS: 378,000 complete evaluation records.")
    print("PASS: 210,993 eligible hypothesis records.")
    print("PASS: 840 repeated programmed signal records.")
    print("PASS: 120 programmed signals per dataset.")

    print("\n===== 4. MATCH BOTH STATISTICAL FRAMEWORKS =====")

    columns = KEYS + [
        "logFC",
        "PValue",
        "FDR_family",
        "FDR_dataset"
    ]

    eligible_keys = pd.MultiIndex.from_frame(
        universe.loc[
            universe["eligible"], KEYS
        ]
    ).sort_values()

    for method, folder, filename in [
        ("edgeR", edger, "edger_results.tsv"),
        ("DESeq2", deseq, "deseq2_results.tsv")
    ]:

        result = pd.read_csv(
            folder / filename,
            sep="\t",
            usecols=columns
        )

        require(
            len(result) == 210993
            and not result.duplicated(KEYS).any()
            and pd.MultiIndex.from_frame(
                result[KEYS]
            ).sort_values().equals(eligible_keys),
            f"Eligible hypothesis identities differ: {method}"
        )

        for field in [
            "PValue", "FDR_family", "FDR_dataset"
        ]:

            values = result[field].to_numpy()

            valid = np.isfinite(values)

            require(
                np.all(
                    (values[valid] >= 0)
                    & (values[valid] <= 1)
                ),
                f"Invalid probability values: {method}"
            )

        # The historical run had no unavailable tests.

        require(
            np.isfinite(
                result[
                    [
                        "logFC",
                        "PValue",
                        "FDR_family",
                        "FDR_dataset"
                    ]
                ].to_numpy()
            ).all(),
            f"Unexpected unavailable result: {method}"
        )

        result = result.rename(
            columns={
                field: method + "_" + field
                for field in columns
                if field not in KEYS
            }
        )

        universe = universe.merge(
            result,
            on=KEYS,
            how="left",
            validate="one_to_one"
        )

        available = np.isfinite(
            universe[method + "_PValue"]
        )

        require(
            np.array_equal(
                available.to_numpy(),
                universe["eligible"].to_numpy()
            ),
            f"Test availability differs: {method}"
        )

        print("PASS:", method, "eligible tests matched.")

        del result

        gc.collect()

    for policy, (method, fdr_column) in POLICIES.items():

        if method == "consensus":

            available = (
                universe["edgeR_dataset_available"]
                & universe["DESeq2_dataset_available"]
            )

            significant = (
                universe["edgeR_dataset_discovered"]
                & universe["DESeq2_dataset_discovered"]
                & (
                    np.sign(universe["edgeR_logFC"])
                    == np.sign(universe["DESeq2_logFC"])
                )
            )

            correct_direction = (
                np.sign(universe["edgeR_logFC"])
                == np.sign(universe["programmed_log2fc"])
            ) & (
                np.sign(universe["DESeq2_logFC"])
                == np.sign(universe["programmed_log2fc"])
            )

        else:

            available = np.isfinite(
                universe[method + "_PValue"]
            )

            significant = (
                available
                & (
                    universe[
                        method + "_" + fdr_column
                    ] <= ALPHA
                )
            )

            correct_direction = (
                np.sign(universe[method + "_logFC"])
                == np.sign(universe["programmed_log2fc"])
            )

        universe[policy + "_available"] = available

        universe[policy + "_discovered"] = significant

        universe[policy + "_correct_direction"] = (
            significant
            & universe["programmed_signal"]
            & correct_direction
        )

    primary = universe[
        universe["dataset"] == "A1"
    ]

    expected_primary = {
        "edgeR_dataset": 66,
        "edgeR_family": 101,
        "DESeq2_dataset": 85,
        "DESeq2_family": 105,
        "consensus_dataset": 61
    }

    for policy, expected in expected_primary.items():

        require(
            int(primary[policy + "_discovered"].sum())
            == expected,
            f"Historical discovery count differs: {policy}"
        )

    print("PASS: All five primary discovery inventories recovered.")

    print("\n===== 5. CALCULATE SIGNAL RECOVERY METRICS =====")

    def evaluate(frame, policy):

        signal = frame["programmed_signal"].to_numpy()

        eligible = frame["eligible"].to_numpy()

        available = frame[
            policy + "_available"
        ].to_numpy()

        discovered = frame[
            policy + "_discovered"
        ].to_numpy()

        direction = frame[
            policy + "_correct_direction"
        ].to_numpy()

        tp = int(np.sum(discovered & signal))
        fp = int(np.sum(discovered & ~signal))

        fn = int(np.sum(~discovered & signal))

        tn = int(np.sum(~discovered & ~signal))

        filtered_signals = int(
            np.sum(signal & ~eligible)
        )

        unavailable_signals = int(
            np.sum(signal & eligible & ~available)
        )

        tested_undetected_signals = int(
            np.sum(signal & available & ~discovered)
        )

        correct = int(direction.sum())

        n_signal = int(signal.sum())
        n_available_signal = int(
            np.sum(signal & available)
        )

        require(
            tp + fp + fn + tn == len(frame)
            and fn == (
                filtered_signals
                + unavailable_signals
                + tested_undetected_signals
            )
            and correct <= tp,
            "Signal recovery counts do not reconcile"
        )

        return {
            "evaluation_hypotheses": len(frame),
            "eligible_hypotheses": int(eligible.sum()),
            "available_tests": int(available.sum()),
            "programmed_signals": n_signal,
            "eligible_signals": int(
                np.sum(signal & eligible)
            ),
            "available_signal_tests": n_available_signal,
            "signals_lost_to_filtering": filtered_signals,
            "signals_with_unavailable_tests": unavailable_signals,
            "tested_signals_not_detected": tested_undetected_signals,
            "discoveries": tp + fp,
            "programmed_signal_discoveries": tp,
            "programmed_null_discoveries": fp,
            "undetected_programmed_signals": fn,
            "programmed_null_nondiscoveries": tn,
            "correct_direction_signal_discoveries": correct,
            "incorrect_direction_signal_discoveries":
                tp - correct,
            "overall_signal_recovery":
                ratio(tp, n_signal),
            "conditional_signal_recovery":
                ratio(tp, n_available_signal),
            "directional_signal_recovery":
                ratio(correct, n_signal),
            "programmed_null_fdp":
                ratio(fp, tp + fp),
            "programmed_signal_precision":
                ratio(tp, tp + fp),
            "full_universe_programmed_null_specificity":
                ratio(tn, tn + fp),
            "tested_programmed_null_specificity":
                ratio(
                    int(np.sum(
                        ~signal & available & ~discovered
                    )),
                    int(np.sum(~signal & available))
                )
        }

    dataset_rows = []
    population_rows = []
    matched_rows = []
    direction_rows = []

    for dataset in DATASETS:

        frame = universe[
            universe["dataset"] == dataset
        ]

        common_frame = frame[
            frame["eligible_all_seven"]
        ]

        require(
            len(frame) == 54000
            and len(common_frame) == 28437,
            "Unexpected dataset evaluation dimensions"
        )

        for policy in POLICIES:

            dataset_rows.append({
                "dataset": dataset,
                "policy": policy,
                **evaluate(frame, policy)
            })

            matched_rows.append({
                "dataset": dataset,
                "policy": policy,
                "evaluation_scope": "common_all_seven",
                **evaluate(common_frame, policy)
            })

            for keys, sub in frame.groupby(
                ["cell_type", "contrast"],
                sort=False
            ):

                population, contrast = keys

                population_rows.append({
                    "dataset": dataset,
                    "policy": policy,
                    "cell_type": population,
                    "contrast": contrast,
                    **evaluate(sub, policy)
                })

            for direction, label in [
                (1, "up"),
                (-1, "down")
            ]:

                sub = frame[
                    frame["programmed_log2fc"] == direction
                ]

                require(
                    len(sub) == 60,
                    "Unexpected directional signal inventory"
                )

                direction_rows.append({
                    "dataset": dataset,
                    "policy": policy,
                    "programmed_direction": label,
                    **evaluate(sub, policy)
                })

    dataset_metrics = pd.DataFrame(dataset_rows)

    population_metrics = pd.DataFrame(population_rows)

    matched_metrics = pd.DataFrame(matched_rows)

    direction_metrics = pd.DataFrame(direction_rows)

    require(
        len(dataset_metrics) == 35
        and len(population_metrics) == 630
        and len(matched_metrics) == 35
        and len(direction_metrics) == 70,
        "Unexpected signal recovery summary inventory"
    )

    save(
        dataset_metrics,
        run / "dataset_signal_recovery.tsv"
    )

    save(
        population_metrics,
        run / "population_contrast_signal_recovery.tsv"
    )

    save(
        matched_metrics,
        run / "common_gene_signal_recovery.tsv"
    )

    save(
        direction_metrics,
        run / "directional_signal_recovery.tsv"
    )

    print("\nPRIMARY A1 SIGNAL RECOVERY")

    print(
        dataset_metrics.loc[
            dataset_metrics["dataset"] == "A1",
            [
                "policy",
                "eligible_signals",
                "programmed_signal_discoveries",
                "programmed_null_discoveries",
                "signals_lost_to_filtering",
                "tested_signals_not_detected",
                "overall_signal_recovery",
                "programmed_null_fdp"
            ]
        ].round(6).to_string(index=False)
    )

    print("\nCROSS-DATASET PRIMARY EDGER PERFORMANCE")

    print(
        dataset_metrics.loc[
            dataset_metrics["policy"] == "edgeR_dataset",
            [
                "dataset",
                "eligible_signals",
                "programmed_signal_discoveries",
                "programmed_null_discoveries",
                "overall_signal_recovery",
                "directional_signal_recovery",
                "programmed_null_fdp"
            ]
        ].round(6).to_string(index=False)
    )

    print("\nCROSS-DATASET DESEQ2 PERFORMANCE")

    print(
        dataset_metrics.loc[
            dataset_metrics["policy"] == "DESeq2_dataset",
            [
                "dataset",
                "programmed_signal_discoveries",
                "programmed_null_discoveries",
                "overall_signal_recovery",
                "programmed_null_fdp"
            ]
        ].round(6).to_string(index=False)
    )

    print("\n===== 6. EVALUATE FOLD-CHANGE RECOVERY =====")

    # Programmed absolute expression effects and fitted
    # relative expression effects are not identical
    # estimands. These discrepancies are descriptive.

    effect_rows = []

    for dataset in DATASETS:

        for method in ["edgeR", "DESeq2"]:

            source = universe.loc[
                (universe["dataset"] == dataset)
                & universe["programmed_signal"]
                & universe["eligible"]
            ]

            for keys, sub in source.groupby(
                ["contrast", "programmed_log2fc"]
            ):

                contrast, programmed = keys

                observed = sub[
                    method + "_logFC"
                ].to_numpy()

                error = observed - programmed

                effect_rows.append({
                    "dataset": dataset,
                    "method": method,
                    "cell_type": "Macrophage",
                    "contrast": contrast,
                    "programmed_log2fc": float(programmed),
                    "eligible_signal_genes": len(sub),
                    "mean_estimated_log2fc":
                        float(observed.mean()),
                    "mean_difference_from_programmed":
                        float(error.mean()),
                    "mae_from_programmed":
                        float(np.abs(error).mean()),
                    "rmse_from_programmed":
                        float(np.sqrt(np.mean(error**2))),
                    "direction_agreement":
                        float(np.mean(
                            np.sign(observed)
                            == np.sign(programmed)
                        ))
                })

    effect_metrics = pd.DataFrame(effect_rows)

    require(
        len(effect_metrics) == 56,
        "Unexpected directional effect summary inventory"
    )

    save(
        effect_metrics,
        run / "programmed_effect_recovery.tsv"
    )

    print("\nPRIMARY A1 PROGRAMMED EFFECT RECOVERY")

    print(
        effect_metrics.loc[
            effect_metrics["dataset"] == "A1",
            [
                "method",
                "contrast",
                "programmed_log2fc",
                "eligible_signal_genes",
                "mean_estimated_log2fc",
                "mae_from_programmed",
                "direction_agreement"
            ]
        ].round(6).to_string(index=False)
    )

    print("\n===== 7. COMPARE WITH REALISED ORACLE EFFECTS =====")

    oracle_rows = []

    comparison_keys = [
        "cell_type",
        "contrast",
        "gene_id"
    ]

    for method in ["edgeR", "DESeq2"]:

        effect = method + "_logFC"
        decision = method + "_dataset_discovered"

        oracle = universe.loc[
            (universe["dataset"] == "D1")
            & universe["eligible"],
            comparison_keys + [effect, decision]
        ].rename(columns={
            effect: "oracle_logFC",
            decision: "oracle_discovered"
        })

        for dataset in DATASETS[:-1]:

            observed = universe.loc[
                (universe["dataset"] == dataset)
                & universe["eligible"],
                comparison_keys + [
                    effect,
                    decision,
                    "programmed_signal",
                    "eligible_all_seven"
                ]
            ]

            matched = observed.merge(
                oracle,
                on=comparison_keys,
                validate="one_to_one"
            )

            for scope, sub in [
                ("pairwise_common", matched),
                (
                    "all_seven_common",
                    matched[matched["eligible_all_seven"]]
                ),
                (
                    "pairwise_common_programmed_signals",
                    matched[matched["programmed_signal"]]
                )
            ]:

                difference = (
                    sub[effect] - sub["oracle_logFC"]
                ).to_numpy()

                require(
                    len(sub) > 1
                    and np.isfinite(difference).all(),
                    "Empty or invalid oracle comparison"
                )

                oracle_rows.append({
                    "dataset": dataset,
                    "method": method,
                    "scope": scope,
                    "matched_hypotheses": len(sub),
                    "mean_signed_logFC_difference":
                        float(difference.mean()),
                    "mean_absolute_logFC_difference":
                        float(np.abs(difference).mean()),
                    "rmse_logFC_difference":
                        float(np.sqrt(
                            np.mean(difference**2)
                        )),
                    "logFC_pearson":
                        float(sub[effect].corr(
                            sub["oracle_logFC"]
                        )),
                    "direction_agreement":
                        float(np.mean(
                            np.sign(sub[effect])
                            == np.sign(sub["oracle_logFC"])
                        )),
                    "fdr_decision_agreement":
                        float(np.mean(
                            sub[decision]
                            == sub["oracle_discovered"]
                        ))
                })

    oracle_metrics = pd.DataFrame(oracle_rows)

    require(
        len(oracle_metrics) == 36,
        "Unexpected oracle comparison inventory"
    )

    save(
        oracle_metrics,
        run / "oracle_expression_effect_comparison.tsv"
    )

    print("\nMATCHED PROGRAMMED-SIGNAL ORACLE COMPARISONS")

    print(
        oracle_metrics.loc[
            oracle_metrics["scope"]
            == "pairwise_common_programmed_signals",
            [
                "dataset",
                "method",
                "matched_hypotheses",
                "mean_absolute_logFC_difference",
                "rmse_logFC_difference",
                "direction_agreement"
            ]
        ].round(6).to_string(index=False)
    )

    print("\n===== 8. AUDIT PRIMARY DISCOVERY IDENTITIES =====")

    discovery_audit = universe.loc[
        (universe["dataset"] == "A1")
        & (
            universe["edgeR_dataset_discovered"]
            | universe["DESeq2_dataset_discovered"]
        )
    ].copy()

    require(
        len(discovery_audit) == 90,
        "Historical primary discovery union differs"
    )

    discovery_audit["discovery_class"] = np.select(
        [
            discovery_audit["programmed_signal"]
            & discovery_audit["consensus_dataset_discovered"],
            discovery_audit["programmed_signal"],
            ~discovery_audit["programmed_signal"]
            & discovery_audit["consensus_dataset_discovered"]
        ],
        [
            "programmed_signal_consensus",
            "programmed_signal_method_specific",
            "programmed_null_consensus"
        ],
        default="programmed_null_method_specific"
    )

    save(
        discovery_audit,
        run / "primary_discovery_truth_audit.tsv"
    )

    off_target = discovery_audit.loc[
        ~discovery_audit["programmed_signal"]
    ]

    save(
        off_target,
        run / "primary_programmed_null_discoveries.tsv"
    )

    print("\nPRIMARY OFF-TARGET DISCOVERIES")

    print(
        off_target[
            [
                "cell_type",
                "contrast",
                "gene_id",
                "edgeR_logFC",
                "DESeq2_logFC",
                "edgeR_FDR_dataset",
                "DESeq2_FDR_dataset",
                "consensus_dataset_discovered"
            ]
        ].round(6).to_string(index=False)
    )

    print("\n===== 9. VERIFY CLEAN-REFERENCE POSITIVE CONTROL =====")

    compare_columns = [
        col for col in universe.columns
        if col != "dataset"
    ]

    clean = universe.loc[
        universe["dataset"] == "C1",
        compare_columns
    ].sort_values(
        comparison_keys
    ).reset_index(drop=True)

    oracle = universe.loc[
        universe["dataset"] == "D1",
        compare_columns
    ].sort_values(
        comparison_keys
    ).reset_index(drop=True)

    pd.testing.assert_frame_equal(
        clean,
        oracle,
        check_exact=True
    )

    require(
        (
            oracle_metrics.loc[
                oracle_metrics["dataset"] == "C1",
                "mean_absolute_logFC_difference"
            ] == 0
        ).all(),
        "Clean-reference effect errors should be zero"
    )

    print("PASS: All 54,000 C1 and D1 evaluation records identical.")

    print("\n===== 10. FREEZE COMPLETE EVALUATION RESULTS =====")

    save(
        universe,
        run / "complete_signal_recovery_inventory.tsv"
    )

    save(
        universe.loc[
            universe["programmed_signal"]
        ],
        run / "programmed_signal_gene_results.tsv"
    )

    write_json(
        run / "protected_input_checksums.json",
        {
            str(path.relative_to(root)): expected
            for path, expected in sorted(
                protected.items()
            )
        }
    )

    for path, expected in protected.items():

        require(
            sha(path) == expected,
            f"Original research input changed: {path.name}"
        )

    guard()

    summary = {
        "status":
            "single_cell_signal_recovery_review_ready",

        "audit_utc":
            datetime.now(timezone.utc).isoformat(),

        "published_commit": head,
        "synthetic_only": True,
        "primary_dataset": "A1",
        "primary_discovery_policy": "edgeR_dataset",
        "oracle_dataset": "D1",
        "independent_donors": 18,
        "datasets": 7,
        "biological_populations": 6,
        "disease_contrasts": 3,
        "statistical_frameworks": 2,
        "discovery_policies": 5,
        "original_genes": 3000,
        "programmed_signal_genes": 60,
        "programmed_signal_hypotheses_per_dataset": 120,
        "full_evaluation_records": len(universe),
        "eligible_hypothesis_records": int(
            universe["eligible"].sum()
        ),
        "common_hypotheses_per_dataset": 28437,
        "dataset_policy_evaluations": len(dataset_metrics),
        "population_contrast_policy_evaluations":
            len(population_metrics),
        "directional_policy_evaluations":
            len(direction_metrics),
        "oracle_effect_comparisons": len(oracle_metrics),
        "primary_discovery_union": len(discovery_audit),
        "primary_programmed_null_discovery_union":
            len(off_target),
        "primary_signal_recovery": records(
            dataset_metrics.loc[
                dataset_metrics["dataset"] == "A1"
            ]
        ),
        "primary_policy_cross_dataset_recovery": records(
            dataset_metrics.loc[
                dataset_metrics["policy"] == "edgeR_dataset"
            ]
        ),
        "deseq2_cross_dataset_recovery": records(
            dataset_metrics.loc[
                dataset_metrics["policy"] == "DESeq2_dataset"
            ]
        ),
        "gene_truth_sha256": truth_sha,
        "gene_truth_structurally_verified": True,
        "historical_truth_checksum_found":
            bool(historical_truth_anchors),
        "historical_truth_checksum_references":
            historical_truth_anchors,
        "clean_reference_equals_oracle": True,
        "all_historical_primary_discovery_counts_reproduced":
            True,
        "protected_input_files": len(protected),
        "original_inputs_preserved": True,
        "simulation_truth_used_for_evaluation_only": True,
        "observed_recovery_is_general_statistical_power":
            False,
        "programmed_null_fdp_is_proven_statistical_fdr":
            False,
        "models_refitted": False,
        "thresholds_retuned": False,
        "real_data_approved": False,
        "hybrid_model_approved": False,
        "repository_unchanged": True,
        "git_commit_performed": False,
        "github_push_performed": False,
        "output_checksums": {
            str(path.relative_to(run)): sha(path)
            for path in sorted(run.rglob("*"))
            if path.is_file()
            and path.suffix in {
                ".py", ".tsv", ".json"
            }
            and path.name != "validation.json"
        }
    }

    write_json(
        run / "validation.json",
        summary
    )

    print("\n===== FINAL SIGNAL RECOVERY SUMMARY =====")

    print(json.dumps(summary, indent=2, allow_nan=False))

    print("\nCheckpoint:", run)

    print("================================================")
    print("SIMULATION SIGNAL RECOVERY COMPLETED")
    print("378,000 COMPLETE EVALUATION RECORDS")
    print("FIVE DISCOVERY STRATEGIES EVALUATED")
    print("EXPRESSION FILTER LOSSES QUANTIFIED")
    print("PROGRAMMED SIGNAL RECOVERY QUANTIFIED")
    print("OFF-TARGET DISCOVERIES AUDITED")
    print("ORACLE EFFECT AGREEMENT EVALUATED")
    print("READY FOR MILESTONE IV REPRODUCIBILITY")
    print("NO COMMIT OR GITHUB PUSH PERFORMED")
    print("================================================")


if __name__ == "__main__":
    main()

