#!/usr/bin/env python3
"""Construct donor-level synthetic cellular composition datasets."""

import argparse
import hashlib
import json
import subprocess

from pathlib import Path
from datetime import datetime, timezone

import numpy as np
import pandas as pd


TYPES = [
    "Macrophage",
    "Monocyte",
    "T_cell",
    "B_cell",
    "Fibroblast",
    "Endothelial"
]

UNKNOWN = "Unclassified"

CATEGORIES = TYPES + [UNKNOWN]

GROUPS = ["HC", "RA", "PsA"]

META = [
    "donor_id",
    "disease_group",
    "technical_batch"
]

ARMS = {
    "A_baseline_qc": {
        "cells": 9001,
        "prefix": "A",
        "marker_unclassified": 111
    },
    "B_hybrid_qc": {
        "cells": 8321,
        "prefix": "B",
        "marker_unclassified": 27
    },
    "C_clean_reference": {
        "cells": 9000,
        "prefix": "C",
        "marker_unclassified": 13
    }
}

METHODS = {
    "1": "cluster_annotation",
    "2": "cell_marker_annotation"
}

CONTRASTS = [
    ("RA", "HC"),
    ("PsA", "HC"),
    ("RA", "PsA")
]


def require(condition, message):

    if not condition:
        raise RuntimeError(message)


def sha(path):

    h = hashlib.sha256()

    with Path(path).open("rb") as stream:

        for block in iter(
            lambda: stream.read(1048576), b""
        ):
            h.update(block)

    return h.hexdigest()


def read(path):

    return json.loads(Path(path).read_text())


def write(path, value):

    Path(path).write_text(
        json.dumps(
            value, indent=2, allow_nan=False
        ) + "\n"
    )


def git(*args):

    return subprocess.check_output(
        ["git", *args], text=True
    ).strip()


def table(path):

    frame = pd.read_csv(
        path,
        sep="\t",
        dtype=str,
        keep_default_na=False
    ).set_index("cell_id")

    require(
        frame.index.is_unique,
        f"Duplicate cell identifiers: {path.name}"
    )

    require(
        not (frame.index == "").any(),
        f"Missing cell identifiers: {path.name}"
    )

    return frame


def save(frame, path):

    frame.to_csv(
        path,
        sep="\t",
        index=False,
        float_format="%.12g"
    )


def main():

    parser = argparse.ArgumentParser(
        description=__doc__
    )

    parser.add_argument(
        "--output", type=Path, required=True
    )

    parser.add_argument(
        "--annotation", type=Path, required=True
    )

    parser.add_argument(
        "--truth", type=Path, required=True
    )

    parser.add_argument(
        "--annotation-manifest-sha256",
        required=True
    )

    parser.add_argument(
        "--truth-sha256",
        required=True
    )

    args = parser.parse_args()

    root = Path.cwd().resolve()
    run = args.output.resolve()
    ann = args.annotation.resolve()
    truth_path = args.truth.resolve()

    head = git("rev-parse", "HEAD")

    def guard():

        require(
            git("rev-parse", "HEAD") == head
            and not git("status", "--porcelain"),
            "Repository changed during execution"
        )

    guard()

    require(
        run.is_dir()
        and not (run / "validation.json").exists(),
        "Output already completed or missing"
    )

    print("================================================")
    print("IMMUNE GENOMICS ATLAS")
    print("CODE 18D.6A")
    print("DONOR-LEVEL CELLULAR COMPOSITION")
    print("================================================")

    print("\n===== 1. VERIFY FROZEN ANNOTATION INPUTS =====")

    manifest_path = (
        ann / "frozen_annotation_checksums.json"
    )

    require(
        sha(manifest_path)
        == args.annotation_manifest_sha256,
        "Frozen annotation manifest differs"
    )

    manifest = read(manifest_path)

    require(
        len(manifest) == 27,
        "Unexpected annotation inventory"
    )

    protected = {
        manifest_path: args.annotation_manifest_sha256,
        truth_path: args.truth_sha256
    }

    for relative, expected in manifest.items():

        path = ann / relative

        require(
            path.is_file()
            and path.resolve() == path
            and path.is_relative_to(ann)
            and sha(path) == expected,
            f"Frozen annotation artifact differs: {relative}"
        )

        protected[path] = expected

    require(
        sha(truth_path) == args.truth_sha256,
        "Original synthetic truth differs"
    )

    print("PASS: All 28 frozen annotation artifacts.")
    print("PASS: Original synthetic cell truth verified.")

    print("\n===== 2. DEFINE STATISTICAL CONFIGURATION =====")

    configuration = {
        "synthetic_only": True,
        "biological_replication_unit": "donor",
        "donors": 18,
        "disease_groups": GROUPS,
        "donors_per_group": 6,
        "biological_cell_types": TYPES,
        "unclassified_category": UNKNOWN,
        "primary_dataset": "A1",
        "oracle_dataset": "D1",
        "proportion_denominator": "all_retained_droplets",
        "unclassified_cells_retained_in_denominator": True,
        "disease_reference_group": "HC",
        "design_formula": "~ technical_batch + disease_group",
        "contrasts": [
            f"{a}_vs_{b}" for a, b in CONTRASTS
        ],
        "group_means": "equal_weight_per_donor",
        "inferential_tests_performed": False,
        "real_data_approved": False
    }

    write(
        run / "composition_configuration.json",
        configuration
    )

    print("PASS: Primary and sensitivity analyses fixed.")

    print("\n===== 3. LOAD FROZEN CELLULAR ANNOTATIONS =====")

    annotations = {}

    for arm, settings in ARMS.items():

        path = (
            ann / arm
            / "frozen_annotation_predictions.tsv"
        )

        frame = table(path)

        require(
            len(frame) == settings["cells"],
            f"Unexpected cell count: {arm}"
        )

        require(
            set(
                META + list(METHODS.values())
            ).issubset(frame.columns),
            f"Required annotation fields missing: {arm}"
        )

        require(
            not (frame[META] == "").any().any(),
            f"Missing donor metadata: {arm}"
        )

        for method in METHODS.values():

            require(
                set(frame[method]).issubset(CATEGORIES),
                f"Unexpected annotation label: {arm}"
            )

        require(
            frame["donor_id"].nunique() == 18,
            "Unexpected donor inventory"
        )

        require(
            int(
                (frame["cluster_annotation"] == UNKNOWN).sum()
            ) == 0,
            "Cluster annotation coverage changed"
        )

        require(
            int(
                (frame["cell_marker_annotation"] == UNKNOWN).sum()
            ) == settings["marker_unclassified"],
            "Individual annotation coverage changed"
        )

        annotations[arm] = frame

        print(
            arm,
            "| droplets:", len(frame),
            "| donors:", frame["donor_id"].nunique()
        )

    print("\n===== 4. ESTABLISH DONOR METADATA =====")

    reference = annotations["C_clean_reference"]

    donor_metadata = (
        reference[META]
        .drop_duplicates()
        .sort_values("donor_id")
        .set_index("donor_id")
    )

    require(
        len(donor_metadata) == 18
        and donor_metadata.index.is_unique,
        "Inconsistent donor-level metadata"
    )

    for arm, frame in annotations.items():

        observed = (
            frame[META]
            .drop_duplicates()
            .sort_values("donor_id")
            .set_index("donor_id")
        )

        pd.testing.assert_frame_equal(
            donor_metadata, observed
        )

    require(
        donor_metadata["disease_group"]
        .value_counts().to_dict()
        == {"HC": 6, "RA": 6, "PsA": 6},
        "Unexpected disease-group allocation"
    )

    batch_balance = pd.crosstab(
        donor_metadata["disease_group"],
        donor_metadata["technical_batch"]
    ).reindex(GROUPS)

    require(
        batch_balance.shape == (3, 2)
        and np.all(batch_balance.to_numpy() == 3),
        "Unexpected technical-batch allocation"
    )

    batch_balance.to_csv(
        run / "disease_batch_balance.tsv",
        sep="\t"
    )

    save(
        donor_metadata.reset_index(),
        run / "donor_metadata.tsv"
    )

    print(batch_balance.to_string())

    print("PASS: Identical donor metadata across all arms.")
    print("PASS: Six donors per disease group.")
    print("PASS: Balanced technical batches.")

    print("\n===== 5. VERIFY STATISTICAL DESIGN MATRIX =====")

    batches = sorted(
        donor_metadata["technical_batch"].unique()
    )

    design = pd.DataFrame(
        {
            "Intercept": 1.0,
            "batch_" + batches[1]: (
                donor_metadata["technical_batch"]
                == batches[1]
            ).astype(float),
            "disease_RA": (
                donor_metadata["disease_group"] == "RA"
            ).astype(float),
            "disease_PsA": (
                donor_metadata["disease_group"] == "PsA"
            ).astype(float)
        },
        index=donor_metadata.index
    )

    rank = int(
        np.linalg.matrix_rank(
            design.to_numpy()
        )
    )

    require(
        design.shape == (18, 4)
        and rank == 4,
        "Statistical design is rank deficient"
    )

    residual_df = len(design) - rank

    save(
        design.reset_index(),
        run / "design_matrix.tsv"
    )

    contrast_matrix = pd.DataFrame(
        [
            [0, 0, 1, 0],
            [0, 0, 0, 1],
            [0, 0, 1, -1]
        ],
        columns=design.columns,
        index=[
            "RA_vs_HC",
            "PsA_vs_HC",
            "RA_vs_PsA"
        ]
    )

    contrast_matrix.to_csv(
        run / "contrast_matrix.tsv",
        sep="\t",
        index_label="contrast"
    )

    print("Design dimensions:", design.shape)
    print("Design rank:", rank)
    print("Residual degrees of freedom:", residual_df)
    print("Batch reference:", batches[0])

    print("PASS: All three contrasts estimable.")

    print("\n===== 6. LOAD ORACLE CELLULAR COMPOSITION =====")

    truth = table(truth_path)

    require(
        len(truth) == 9000
        and set(truth["true_cell_type"]) == set(TYPES),
        "Unexpected clean synthetic truth"
    )

    require(
        set(truth.index) == set(reference.index),
        "Clean-reference cell identifiers differ"
    )

    truth = truth.loc[reference.index]

    require(
        truth["donor_id"].equals(reference["donor_id"]),
        "Oracle donor identities differ"
    )

    oracle = reference[META].copy()

    oracle["true_cell_type"] = truth["true_cell_type"]

    require(
        (oracle["donor_id"].value_counts() == 500).all(),
        "Unexpected oracle cells per donor"
    )

    print("PASS: 9,000 original synthetic cells.")
    print("PASS: Exactly 500 original cells per donor.")

    print("\n===== 7. CONSTRUCT SEVEN COMPOSITION DATASETS =====")

    datasets = []

    for arm, settings in ARMS.items():

        for suffix, method in METHODS.items():

            datasets.append(
                (
                    settings["prefix"] + suffix,
                    arm,
                    method,
                    annotations[arm],
                    settings["cells"]
                )
            )

    datasets.append(
        (
            "D1",
            "oracle_clean_truth",
            "true_cell_type",
            oracle,
            9000
        )
    )

    count_tables = []
    proportion_tables = []
    long_tables = []

    dataset_summary = {}

    for dataset, arm, method, frame, expected in datasets:

        counts = pd.crosstab(
            frame["donor_id"],
            frame[method]
        ).reindex(
            index=donor_metadata.index,
            columns=CATEGORIES,
            fill_value=0
        ).astype(np.int64)

        totals = counts.sum(axis=1)

        require(
            counts.shape == (18, 7)
            and int(totals.sum()) == expected
            and (totals > 0).all(),
            f"Count conservation failed: {dataset}"
        )

        observed_totals = (
            frame["donor_id"]
            .value_counts()
            .reindex(donor_metadata.index)
        )

        require(
            np.array_equal(
                totals.to_numpy(),
                observed_totals.to_numpy()
            ),
            f"Donor count conservation failed: {dataset}"
        )

        proportions = counts.div(totals, axis=0)

        require(
            np.allclose(
                proportions.sum(axis=1).to_numpy(),
                1.0,
                rtol=0,
                atol=1e-12
            )
            and np.isfinite(proportions.to_numpy()).all(),
            f"Compositional closure failed: {dataset}"
        )

        count_wide = donor_metadata.copy()

        count_wide.insert(0, "dataset", dataset)

        count_wide["total_droplets"] = totals

        count_wide = count_wide.join(counts)

        proportion_wide = donor_metadata.copy()

        proportion_wide.insert(0, "dataset", dataset)

        proportion_wide["total_droplets"] = totals

        proportion_wide = proportion_wide.join(
            proportions
        )

        count_wide = count_wide.reset_index()

        proportion_wide = proportion_wide.reset_index()

        count_tables.append(count_wide)
        proportion_tables.append(proportion_wide)

        identifiers = [
            "dataset",
            "donor_id",
            "disease_group",
            "technical_batch",
            "total_droplets"
        ]

        long_counts = count_wide.melt(
            id_vars=identifiers,
            value_vars=CATEGORIES,
            var_name="cell_type",
            value_name="count"
        )

        long_props = proportion_wide.melt(
            id_vars=identifiers,
            value_vars=CATEGORIES,
            var_name="cell_type",
            value_name="proportion"
        )

        combined = long_counts.merge(
            long_props,
            on=identifiers + ["cell_type"],
            validate="one_to_one"
        )

        combined["proportion_percent"] = (
            100 * combined["proportion"]
        )

        long_tables.append(combined)

        dataset_summary[dataset] = {
            "analytical_arm": arm,
            "annotation_method": method,
            "donors": 18,
            "total_droplets": expected,
            "minimum_droplets_per_donor": int(totals.min()),
            "maximum_droplets_per_donor": int(totals.max()),
            "unclassified_droplets": int(counts[UNKNOWN].sum()),
            "zero_biological_count_entries": int(
                (counts[TYPES] == 0).sum().sum()
            ),
            "cell_type_totals": {
                str(k): int(v)
                for k, v in counts.sum().items()
            },
            "count_conservation_passed": True,
            "compositional_closure_passed": True
        }

        print(
            dataset,
            "| droplets:", expected,
            "| donors:", len(counts),
            "| unclassified:", int(counts[UNKNOWN].sum()),
            "| donor range:",
            int(totals.min()), "-", int(totals.max())
        )

    all_counts = pd.concat(
        count_tables,
        ignore_index=True
    )

    all_proportions = pd.concat(
        proportion_tables,
        ignore_index=True
    )

    long = pd.concat(
        long_tables,
        ignore_index=True
    )

    require(
        len(all_counts) == 126
        and len(all_proportions) == 126
        and len(long) == 882,
        "Unexpected final composition inventory"
    )

    require(
        not long.duplicated(
            ["dataset", "donor_id", "cell_type"]
        ).any(),
        "Duplicate donor-population records"
    )

    save(
        all_counts,
        run / "donor_cell_type_counts.tsv"
    )

    save(
        all_proportions,
        run / "donor_cell_type_proportions.tsv"
    )

    save(
        long,
        run / "donor_composition_long.tsv"
    )

    print("PASS: Seven donor-level composition datasets.")
    print("PASS: 126 dataset-donor records.")
    print("PASS: 882 dataset-donor-population records.")
    print("PASS: All counts conserved.")

    print("\n===== 8. DESCRIPTIVE DISEASE-GROUP COMPOSITION =====")

    group_summary = (
        long.groupby(
            ["dataset", "disease_group", "cell_type"],
            observed=True
        )
        .agg(
            donors=("donor_id", "nunique"),
            mean_proportion=("proportion", "mean"),
            sd_proportion=("proportion", "std"),
            median_proportion=("proportion", "median"),
            minimum_proportion=("proportion", "min"),
            maximum_proportion=("proportion", "max")
        )
        .reset_index()
    )

    require(
        len(group_summary) == 147
        and (group_summary["donors"] == 6).all(),
        "Unexpected descriptive group inventory"
    )

    group_summary["mean_percent"] = (
        100 * group_summary["mean_proportion"]
    )

    group_summary["sd_percent"] = (
        100 * group_summary["sd_proportion"]
    )

    save(
        group_summary,
        run / "disease_group_composition_summary.tsv"
    )

    print("\nPRIMARY DATASET A1 — Mean donor percentages")

    primary = group_summary[
        group_summary["dataset"] == "A1"
    ].pivot(
        index="cell_type",
        columns="disease_group",
        values="mean_percent"
    ).reindex(
        index=CATEGORIES,
        columns=GROUPS
    )

    print(primary.round(3).to_string())

    print("\nORACLE DATASET D1 — Mean donor percentages")

    oracle_summary = group_summary[
        group_summary["dataset"] == "D1"
    ].pivot(
        index="cell_type",
        columns="disease_group",
        values="mean_percent"
    ).reindex(
        index=CATEGORIES,
        columns=GROUPS
    )

    print(oracle_summary.round(3).to_string())

    print("\n===== 9. ESTIMATE DESCRIPTIVE COMPOSITION ERRORS =====")

    keys = [
        "donor_id",
        "disease_group",
        "technical_batch",
        "cell_type"
    ]

    oracle_long = long.loc[
        long["dataset"] == "D1",
        keys + ["count", "proportion"]
    ].rename(
        columns={
            "count": "oracle_count",
            "proportion": "oracle_proportion"
        }
    )

    errors = long[
        long["dataset"] != "D1"
    ].merge(
        oracle_long,
        on=keys,
        how="left",
        validate="many_to_one"
    )

    require(
        len(errors) == 756
        and not errors["oracle_proportion"].isna().any(),
        "Oracle comparison failed"
    )

    errors["signed_error_pp"] = (
        100 * (
            errors["proportion"]
            - errors["oracle_proportion"]
        )
    )

    errors["absolute_error_pp"] = (
        errors["signed_error_pp"].abs()
    )

    errors["squared_error_pp"] = (
        errors["signed_error_pp"] ** 2
    )

    save(
        errors,
        run / "donor_composition_errors.tsv"
    )

    error_summary = (
        errors.groupby(
            ["dataset", "cell_type"],
            observed=True
        )
        .agg(
            donors=("donor_id", "nunique"),
            mean_signed_error_pp=("signed_error_pp", "mean"),
            mae_pp=("absolute_error_pp", "mean"),
            mse_pp=("squared_error_pp", "mean"),
            maximum_absolute_error_pp=(
                "absolute_error_pp", "max"
            )
        )
        .reset_index()
    )

    error_summary["rmse_pp"] = np.sqrt(
        error_summary.pop("mse_pp")
    )

    save(
        error_summary,
        run / "composition_error_summary.tsv"
    )

    print("\nMean absolute composition error by cell type")
    print(
        error_summary.pivot(
            index="cell_type",
            columns="dataset",
            values="mae_pp"
        ).reindex(CATEGORIES).round(4).to_string()
    )

    print("\n===== 10. CALCULATE DESCRIPTIVE DISEASE CONTRASTS =====")

    contrast_rows = []

    means = group_summary.set_index(
        ["dataset", "disease_group", "cell_type"]
    )["mean_percent"]

    for dataset in dataset_summary:

        for first, second in CONTRASTS:

            for population in CATEGORIES:

                difference = float(
                    means.loc[
                        (dataset, first, population)
                    ]
                    - means.loc[
                        (dataset, second, population)
                    ]
                )

                true_difference = float(
                    means.loc[
                        ("D1", first, population)
                    ]
                    - means.loc[
                        ("D1", second, population)
                    ]
                )

                contrast_rows.append({
                    "dataset": dataset,
                    "contrast": f"{first}_vs_{second}",
                    "cell_type": population,
                    "difference_pp": difference,
                    "oracle_difference_pp": true_difference,
                    "signed_contrast_error_pp":
                        difference - true_difference
                })

    contrasts = pd.DataFrame(contrast_rows)

    require(
        len(contrasts) == 147,
        "Unexpected descriptive contrast inventory"
    )

    save(
        contrasts,
        run / "descriptive_disease_contrasts.tsv"
    )

    print("\nPrimary RA versus HC descriptive differences")

    print(
        contrasts.loc[
            (contrasts["dataset"] == "A1")
            & (contrasts["contrast"] == "RA_vs_HC"),
            [
                "cell_type",
                "difference_pp",
                "oracle_difference_pp",
                "signed_contrast_error_pp"
            ]
        ].round(4).to_string(index=False)
    )

    print("PASS: Three descriptive disease contrasts.")
    print("No statistical hypothesis tests performed yet.")

    print("\n===== 11. VERIFY ORIGINAL RESEARCH STATE =====")

    for path, expected in protected.items():

        require(
            sha(path) == expected,
            f"Historical input changed: {path.name}"
        )

    guard()

    checksums = {
        path.name: sha(path)
        for path in sorted(run.iterdir())
        if path.is_file()
        and path.suffix in {".py", ".json", ".tsv"}
        and path.name != "validation.json"
    }

    overall_mae = (
        errors[errors["cell_type"].isin(TYPES)]
        .groupby("dataset")["absolute_error_pp"]
        .mean()
    )

    summary = {
        "status": "single_cell_donor_composition_review_ready",
        "audit_utc": datetime.now(timezone.utc).isoformat(),
        "published_commit": head,
        "synthetic_only": True,
        "biological_replication_unit": "donor",
        "independent_donors": 18,
        "disease_groups": 3,
        "donors_per_disease_group": 6,
        "technical_batches": 2,
        "design_dimensions": [18, 4],
        "design_rank": rank,
        "ordinary_linear_model_residual_df": residual_df,
        "composition_datasets": 7,
        "biological_cell_types": 6,
        "explicit_unclassified_category": True,
        "dataset_donor_records": len(all_counts),
        "dataset_donor_population_records": len(long),
        "descriptive_group_records": len(group_summary),
        "oracle_error_records": len(errors),
        "descriptive_contrast_records": len(contrasts),
        "all_counts_conserved": True,
        "all_proportions_sum_to_one": True,
        "all_donors_preserved": True,
        "primary_dataset": "A1",
        "oracle_dataset": "D1",
        "dataset_results": dataset_summary,
        "mean_absolute_biological_composition_error_pp": {
            str(k): float(v)
            for k, v in overall_mae.items()
        },
        "historical_inputs_preserved": True,
        "inferential_tests_performed": False,
        "real_data_approved": False,
        "hybrid_model_approved": False,
        "repository_unchanged": True,
        "git_commit_performed": False,
        "github_push_performed": False,
        "output_checksums": checksums
    }

    write(run / "validation.json", summary)

    print("\n===== FINAL COMPOSITION SUMMARY =====")

    print(json.dumps(summary, indent=2))

    print("\nComposition checkpoint:", run)

    print("================================================")
    print("DONOR-LEVEL COMPOSITION COMPLETED")
    print("SEVEN COMPOSITION DATASETS CONSTRUCTED")
    print("18 INDEPENDENT BIOLOGICAL REPLICATES")
    print("ALL COUNTS CONSERVED")
    print("FULL-RANK STATISTICAL DESIGN")
    print("ORACLE COMPOSITION ERRORS QUANTIFIED")
    print("READY FOR DIFFERENTIAL ABUNDANCE MODELLING")
    print("NO COMMIT OR GITHUB PUSH PERFORMED")
    print("================================================")


if __name__ == "__main__":
    main()

