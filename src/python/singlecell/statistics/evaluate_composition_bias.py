#!/usr/bin/env python3
"""Decompose synthetic cellular composition and effect estimation errors."""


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
import hashlib
import importlib.util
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

CATEGORIES = TYPES + ["Unclassified"]

STAGES = [
    "oracle",
    "challenge_singlets",
    "retained_singlets",
    "retained_with_doublets",
    "observed"
]

COMPONENTS = [
    "challenge",
    "qc_selection",
    "residual_doublets",
    "singlet_annotation"
]

ARMS = {
    "A_baseline_qc": {
        "prefix": "A",
        "droplets": 9001,
        "singlets": 8579,
        "doublets": 422
    },
    "B_hybrid_qc": {
        "prefix": "B",
        "droplets": 8321,
        "singlets": 8180,
        "doublets": 141
    }
}

METHODS = {
    "1": "cluster_annotation",
    "2": "cell_marker_annotation"
}

META = [
    "donor_id",
    "disease_group",
    "technical_batch"
]


def require(ok, message):
    if not ok:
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


def save(frame, path):

    frame.to_csv(
        path,
        sep="\t",
        index=False,
        float_format="%.15g",
        na_rep="NA"
    )


def table(path):

    frame = pd.read_csv(
        path,
        sep="\t",
        dtype=str,
        keep_default_na=False
    ).set_index("cell_id")

    require(
        frame.index.is_unique
        and not (frame.index == "").any(),
        f"Invalid cell identifiers: {path.name}"
    )

    return frame


def git(*args):

    return subprocess.check_output(
        ["git", *args], text=True
    ).strip()


def main():

    parser = argparse.ArgumentParser(
        description=__doc__
    )

    for name in [
        "composition",
        "differential-abundance",
        "annotation",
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

    comp = args.composition.resolve()
    da = args.differential_abundance.resolve()
    ann = args.annotation.resolve()
    ind = args.independent.resolve()
    run = args.output.resolve()

    head = git("rev-parse", "HEAD")

    def guard():

        require(
            git("rev-parse", "HEAD") == head
            and not git("status", "--porcelain"),
            "Repository changed"
        )

    guard()

    require(
        run.is_dir()
        and run.is_relative_to(root / "scratch")
        and not (run / "validation.json").exists(),
        "Unexpected output directory"
    )

    print("================================================")
    print("IMMUNE GENOMICS ATLAS")
    print("CODE 18D.6C")
    print("QC-INDUCED COMPOSITION BIAS")
    print("================================================")

    print("\n===== 1. VERIFY FROZEN RESEARCH INPUTS =====")

    protected = {}

    def protect(path, expected):

        require(
            path.is_file()
            and path.resolve() == path
            and sha(path) == expected,
            f"Input fingerprint differs: {path}"
        )

        protected[path] = expected

    for folder, status, count in [
        (
            comp,
            "single_cell_donor_composition_review_ready",
            13
        ),
        (
            da,
            "single_cell_differential_abundance_review_ready",
            10
        )
    ]:

        validation = read(folder / "validation.json")

        require(
            validation["status"] == status
            and validation["published_commit"] == head
            and len(validation["output_checksums"]) == count,
            "Previous analytical checkpoint incomplete"
        )

        for name, expected in (
            validation["output_checksums"].items()
        ):

            protect(folder / name, expected)

    protect(
        comp / "donor_cell_type_counts.tsv",
        _portable_expected('composition_counts')
    )

    protect(
        da / "differential_abundance_results.tsv",
        _portable_expected('da_results')
    )

    protect(
        da / "run_differential_abundance.py",
        _portable_expected('da_source')
    )

    manifest = ann / "frozen_annotation_checksums.json"

    protect(
        manifest,
        _portable_expected('annotation_manifest')
    )

    annotation_checksums = read(manifest)

    require(
        len(annotation_checksums) == 27,
        "Unexpected annotation inventory"
    )

    for name, expected in annotation_checksums.items():

        protect(ann / name, expected)

    clean_path = ind / "clean/cell_ground_truth.tsv"

    challenge_path = (
        ind / "challenge/challenge_ground_truth.tsv"
    )

    protect(
        clean_path,
        _portable_expected('clean_truth')
    )

    protect(
        challenge_path,
        _portable_expected('challenge_truth')
    )

    print(
        "PASS:",
        len(protected),
        "protected input artifacts verified."
    )

    print("\n===== 2. FREEZE BIAS EVALUATION CONFIGURATION =====")

    write(
        run / "composition_bias_configuration.json",
        {
            "synthetic_only": True,
            "primary_dataset": "A1",
            "datasets_decomposed": [
                "A1", "A2", "B1", "B2"
            ],
            "biological_replication_unit": "donor",
            "stages": STAGES,
            "components": COMPONENTS,
            "biological_populations": TYPES,
            "unclassified_retained": True,
            "retained_doublets_use_predicted_labels": True,
            "singlet_annotation_component_uses_true_labels": True,
            "decomposition_order_fixed": True,
            "effect_scales": [
                "percentage_points", "log_odds"
            ],
            "leave_one_donor_out_primary_model": True,
            "leave_one_out_family_size": 18,
            "leave_one_out_fdr_threshold": 0.05,
            "new_qc_thresholds_selected": False,
            "real_data_approved": False
        }
    )

    metadata = pd.read_csv(
        comp / "donor_metadata.tsv",
        sep="\t", dtype=str
    ).set_index("donor_id")

    design = pd.read_csv(
        comp / "design_matrix.tsv",
        sep="\t"
    ).set_index("donor_id")

    contrast_frame = pd.read_csv(
        comp / "contrast_matrix.tsv",
        sep="\t"
    ).set_index("contrast")

    require(
        len(metadata) == 18
        and metadata.index.is_unique
        and metadata.index.equals(design.index)
        and list(design.columns)
        == list(contrast_frame.columns),
        "Donor design differs"
    )

    X = design.to_numpy(dtype=float)

    require(
        X.shape == (18, 4)
        and np.linalg.matrix_rank(X) == 4,
        "Design is rank deficient"
    )

    contrast_matrix = {
        name: row.to_numpy(dtype=float)
        for name, row in contrast_frame.iterrows()
    }

    prior_counts = pd.read_csv(
        comp / "donor_cell_type_counts.tsv",
        sep="\t"
    )

    previous_effects = pd.read_csv(
        da / "differential_abundance_results.tsv",
        sep="\t"
    )

    def count_matrix(frame, label):

        require(
            set(frame[label]).issubset(CATEGORIES)
            and set(frame["donor_id"]).issubset(
                metadata.index
            ),
            "Unexpected donor or cellular label"
        )

        result = pd.crosstab(
            frame["donor_id"],
            frame[label]
        ).reindex(
            index=metadata.index,
            columns=CATEGORIES,
            fill_value=0
        ).astype(np.int64)

        require(
            int(result.to_numpy().sum()) == len(frame),
            "Cell count conservation failed"
        )

        return result

    def proportions(counts):

        totals = counts.sum(axis=1)

        require(
            (totals > 0).all(),
            "Empty donor in composition matrix"
        )

        p = counts.div(totals, axis=0)

        require(
            np.allclose(
                p.sum(axis=1),
                1,
                atol=1e-12,
                rtol=0
            ),
            "Compositional closure failed"
        )

        return p

    def check_historical_counts(dataset, observed):

        expected = prior_counts.loc[
            prior_counts["dataset"] == dataset
        ].set_index(
            "donor_id"
        ).reindex(metadata.index)

        require(
            np.array_equal(
                observed.to_numpy(),
                expected[CATEGORIES].to_numpy()
            ),
            f"Historical composition differs: {dataset}"
        )

    print("\n===== 3. LOAD CLEAN AND CHALLENGE TRUTH =====")

    clean = table(clean_path)

    challenge = table(challenge_path)

    require(
        len(clean) == 9000
        and len(challenge) == 9540,
        "Unexpected synthetic cohort dimensions"
    )

    required = {
        "donor_id",
        "true_cell_type",
        "true_doublet",
        "source_cell_id",
        "qc_class"
    }

    require(
        required.issubset(challenge.columns),
        "Challenge truth schema differs"
    )

    doublet_flag = challenge[
        "true_doublet"
    ].str.lower()

    require(
        set(doublet_flag).issubset(
            {"true", "false", "0", "1"}
        ),
        "Unexpected doublet flag encoding"
    )

    challenge["is_doublet"] = doublet_flag.isin(
        ["true", "1"]
    )

    challenge_singlets = challenge.loc[
        ~challenge["is_doublet"]
    ].copy()

    require(
        int(challenge["is_doublet"].sum()) == 540
        and len(challenge_singlets) == 9000,
        "Unexpected singlet/doublet inventory"
    )

    source_ids = challenge_singlets[
        "source_cell_id"
    ]

    require(
        source_ids.is_unique
        and set(source_ids) == set(clean.index),
        "Challenge-to-clean source mapping differs"
    )

    source = clean.loc[source_ids.to_numpy()]

    for field in ["donor_id", "true_cell_type"]:

        require(
            np.array_equal(
                source[field].to_numpy(),
                challenge_singlets[field].to_numpy()
            ),
            f"Challenge source identity differs: {field}"
        )

    oracle_counts = count_matrix(
        clean, "true_cell_type"
    )

    challenge_counts = count_matrix(
        challenge_singlets, "true_cell_type"
    )

    check_historical_counts("D1", oracle_counts)

    pd.testing.assert_frame_equal(
        oracle_counts, challenge_counts
    )

    print("PASS: 9,000 genuine singlets.")
    print("PASS: 540 artificial doublets.")
    print("PASS: Exact challenge-to-clean cell mapping.")
    print("PASS: Challenge construction preserves true composition.")

    print("\n===== 4. DECOMPOSE QC AND ANNOTATION ERRORS =====")

    donor_rows = []
    retention_rows = []
    class_rows = []
    doublet_rows = []
    effect_rows = []

    arm_summary = {}

    primary_log_odds = None

    for arm, settings in ARMS.items():

        predictions = table(
            ann / arm
            / "frozen_annotation_predictions.tsv"
        )

        require(
            len(predictions) == settings["droplets"]
            and predictions.index.isin(
                challenge.index
            ).all(),
            f"Unexpected prediction inventory: {arm}"
        )

        joined = predictions.join(
            challenge[
                [
                    "donor_id",
                    "true_cell_type",
                    "is_doublet",
                    "qc_class"
                ]
            ].rename(columns={
                "donor_id": "truth_donor_id"
            }),
            how="left",
            validate="one_to_one"
        )

        require(
            joined["donor_id"].equals(
                joined["truth_donor_id"]
            )
            and not joined["is_doublet"].isna().any(),
            "Prediction-to-truth mapping failed"
        )

        retained_singlets = joined.loc[
            ~joined["is_doublet"]
        ].copy()

        retained_doublets = joined.loc[
            joined["is_doublet"]
        ].copy()

        require(
            len(retained_singlets)
            == settings["singlets"]
            and len(retained_doublets)
            == settings["doublets"],
            "Unexpected retained truth inventory"
        )

        singlet_counts = count_matrix(
            retained_singlets,
            "true_cell_type"
        )

        require(
            np.all(
                singlet_counts.to_numpy()
                <= challenge_counts.to_numpy()
            ),
            "Retained singlet counts exceed source"
        )

        print(
            "\nARM:", arm,
            "| singlets:", len(retained_singlets),
            "| residual doublets:", len(retained_doublets)
        )

        arm_summary[arm] = {
            "retained_droplets": len(joined),
            "retained_singlets": len(retained_singlets),
            "removed_singlets":
                9000 - len(retained_singlets),
            "retained_doublets": len(retained_doublets),
            "removed_doublets":
                540 - len(retained_doublets),
            "singlet_retention_fraction":
                len(retained_singlets) / 9000,
            "doublet_retention_fraction":
                len(retained_doublets) / 540,
            "residual_doublet_fraction":
                len(retained_doublets) / len(joined)
        }

        # Evaluate genuine-cell retention by donor
        # and true biological population.

        for donor in metadata.index:

            for population in TYPES:

                original = int(
                    challenge_counts.loc[
                        donor, population
                    ]
                )

                retained = int(
                    singlet_counts.loc[
                        donor, population
                    ]
                )

                require(
                    original > 0,
                    "Empty source population"
                )

                retention_rows.append({
                    "arm": arm,
                    "donor_id": donor,
                    "disease_group":
                        metadata.loc[
                            donor, "disease_group"
                        ],
                    "technical_batch":
                        metadata.loc[
                            donor, "technical_batch"
                        ],
                    "cell_type": population,
                    "original_singlets": original,
                    "retained_singlets": retained,
                    "removed_singlets":
                        original - retained,
                    "retention_fraction":
                        retained / original
                })

        # Preserve observed QC-class terminology
        # rather than imposing assumed class names.

        class_source = challenge_singlets.copy()

        class_source["retained"] = (
            class_source.index.isin(
                retained_singlets.index
            )
        )

        class_source["disease_group"] = (
            class_source["donor_id"].map(
                metadata["disease_group"]
            )
        )

        for keys, group in class_source.groupby(
            [
                "donor_id",
                "disease_group",
                "true_cell_type",
                "qc_class"
            ]
        ):

            donor, disease, population, qc_class = keys

            n = len(group)

            retained = int(group["retained"].sum())

            class_rows.append({
                "arm": arm,
                "donor_id": donor,
                "disease_group": disease,
                "cell_type": population,
                "qc_class": qc_class,
                "original_singlets": n,
                "retained_singlets": retained,
                "retention_fraction": retained / n
            })

        for suffix, method in METHODS.items():

            dataset = settings["prefix"] + suffix

            doublet_counts = count_matrix(
                retained_doublets, method
            )

            mixed_counts = (
                singlet_counts + doublet_counts
            )

            observed_counts = count_matrix(
                joined, method
            )

            check_historical_counts(
                dataset, observed_counts
            )

            require(
                np.array_equal(
                    mixed_counts.sum(axis=1),
                    observed_counts.sum(axis=1)
                ),
                "Mixed denominator differs"
            )

            matrices = {
                "oracle": oracle_counts,
                "challenge_singlets": challenge_counts,
                "retained_singlets": singlet_counts,
                "retained_with_doublets": mixed_counts,
                "observed": observed_counts
            }

            props = {
                name: proportions(matrix)
                for name, matrix in matrices.items()
            }

            deltas = [
                100 * (
                    props[STAGES[i + 1]]
                    - props[STAGES[i]]
                )
                for i in range(4)
            ]

            total_error = 100 * (
                props["observed"] - props["oracle"]
            )

            require(
                np.allclose(
                    sum(deltas).to_numpy(),
                    total_error.to_numpy(),
                    atol=1e-12,
                    rtol=0
                ),
                "Donor-level decomposition failed"
            )

            for delta in deltas:

                require(
                    np.allclose(
                        delta.sum(axis=1),
                        0,
                        atol=1e-12,
                        rtol=0
                    ),
                    "Composition error does not sum to zero"
                )

            for donor in metadata.index:

                for population in CATEGORIES:

                    record = {
                        "dataset": dataset,
                        "donor_id": donor,
                        "disease_group":
                            metadata.loc[
                                donor, "disease_group"
                            ],
                        "technical_batch":
                            metadata.loc[
                                donor, "technical_batch"
                            ],
                        "cell_type": population
                    }

                    for name in STAGES:

                        record[name + "_proportion"] = float(
                            props[name].loc[
                                donor, population
                            ]
                        )

                        record[name + "_count"] = int(
                            matrices[name].loc[
                                donor, population
                            ]
                        )

                    for name, delta in zip(
                        COMPONENTS, deltas
                    ):

                        record[name + "_error_pp"] = float(
                            delta.loc[
                                donor, population
                            ]
                        )

                    record["total_error_pp"] = float(
                        total_error.loc[
                            donor, population
                        ]
                    )

                    donor_rows.append(record)

                    doublet_rows.append({
                        "dataset": dataset,
                        "donor_id": donor,
                        "cell_type": population,
                        "assigned_doublets": int(
                            doublet_counts.loc[
                                donor, population
                            ]
                        )
                    })

            # Propagate the decomposition through
            # the same batch-adjusted linear design.

            for model in [
                "percentage_points", "log_odds"
            ]:

                outcomes = {}

                for name in STAGES:

                    p = props[name][TYPES].to_numpy()

                    require(
                        np.all((p > 0) & (p < 1)),
                        "Boundary proportion requires review"
                    )

                    if model == "percentage_points":

                        y = 100 * p

                    else:

                        y = np.log(p / (1 - p))

                    outcomes[name] = y

                if (
                    dataset == "A1"
                    and model == "log_odds"
                ):

                    primary_log_odds = outcomes[
                        "observed"
                    ].copy()

                coefficients = {
                    name: np.linalg.lstsq(
                        X, values, rcond=None
                    )[0]
                    for name, values in outcomes.items()
                }

                for contrast, vector in (
                    contrast_matrix.items()
                ):

                    effects = {
                        name: vector @ beta
                        for name, beta in coefficients.items()
                    }

                    for j, population in enumerate(TYPES):

                        record = {
                            "dataset": dataset,
                            "model": model,
                            "contrast": contrast,
                            "cell_type": population
                        }

                        for name in STAGES:

                            record[name + "_effect"] = float(
                                effects[name][j]
                            )

                        for i, name in enumerate(
                            COMPONENTS
                        ):

                            record[name + "_effect_error"] = float(
                                effects[STAGES[i + 1]][j]
                                - effects[STAGES[i]][j]
                            )

                        total = float(
                            effects["observed"][j]
                            - effects["oracle"][j]
                        )

                        component_sum = sum(
                            record[name + "_effect_error"]
                            for name in COMPONENTS
                        )

                        require(
                            np.isclose(
                                component_sum,
                                total,
                                atol=1e-10,
                                rtol=0
                            ),
                            "Contrast decomposition failed"
                        )

                        record["total_effect_error"] = total

                        effect_rows.append(record)

            print(
                "PASS:", dataset,
                "| exact additive error decomposition"
            )

    print("\n===== 5. QUANTIFY RETENTION AND COMPOSITION BIAS =====")

    donor_errors = pd.DataFrame(donor_rows)

    retention = pd.DataFrame(retention_rows)

    retention_classes = pd.DataFrame(class_rows)

    doublet_labels = pd.DataFrame(doublet_rows)

    effects = pd.DataFrame(effect_rows)

    require(
        len(donor_errors) == 504
        and len(retention) == 216
        and len(effects) == 144,
        "Unexpected decomposition inventory"
    )

    save(
        donor_errors,
        run / "donor_composition_bias_decomposition.tsv"
    )

    save(
        retention,
        run / "singlet_retention_by_donor_population.tsv"
    )

    save(
        retention_classes,
        run / "singlet_retention_by_qc_class.tsv"
    )

    save(
        doublet_labels,
        run / "residual_doublet_population_counts.tsv"
    )

    save(
        effects,
        run / "disease_contrast_bias_decomposition.tsv"
    )

    retention_summary = retention.groupby(
        ["arm", "cell_type"]
    ).agg(
        donors=("donor_id", "nunique"),
        original_singlets=("original_singlets", "sum"),
        retained_singlets=("retained_singlets", "sum"),
        mean_donor_retention=(
            "retention_fraction", "mean"
        ),
        sd_donor_retention=(
            "retention_fraction", "std"
        )
    ).reset_index()

    retention_summary["pooled_retention_fraction"] = (
        retention_summary["retained_singlets"]
        / retention_summary["original_singlets"]
    )

    save(
        retention_summary,
        run / "population_retention_summary.tsv"
    )

    print("\nEqual-donor mean singlet retention (%)")

    retention_display = (
        100 * retention_summary.pivot(
            index="cell_type",
            columns="arm",
            values="mean_donor_retention"
        )
    ).reindex(TYPES)

    print(
        retention_display.round(4).to_string()
    )

    group_retention = retention.groupby(
        ["arm", "disease_group", "cell_type"]
    ).agg(
        donors=("donor_id", "nunique"),
        original_singlets=("original_singlets", "sum"),
        retained_singlets=("retained_singlets", "sum"),
        mean_donor_retention=(
            "retention_fraction", "mean"
        )
    ).reset_index()

    save(
        group_retention,
        run / "disease_population_retention_summary.tsv"
    )

    class_summary = retention_classes.groupby(
        ["arm", "cell_type", "qc_class"]
    ).agg(
        represented_donors=("donor_id", "nunique"),
        original_singlets=("original_singlets", "sum"),
        retained_singlets=("retained_singlets", "sum"),
        mean_represented_donor_retention=(
            "retention_fraction", "mean"
        )
    ).reset_index()

    class_summary["pooled_retention_fraction"] = (
        class_summary["retained_singlets"]
        / class_summary["original_singlets"]
    )

    save(
        class_summary,
        run / "qc_class_population_retention_summary.tsv"
    )

    error_columns = [
        name + "_error_pp"
        for name in COMPONENTS
    ] + ["total_error_pp"]

    error_summary_rows = []

    for keys, group in donor_errors.groupby(
        ["dataset", "cell_type"]
    ):

        dataset, population = keys

        for field in error_columns:

            values = group[field].to_numpy()

            error_summary_rows.append({
                "dataset": dataset,
                "cell_type": population,
                "component": field,
                "donors": len(group),
                "mean_signed_error_pp":
                    float(values.mean()),
                "mean_absolute_error_pp":
                    float(np.abs(values).mean()),
                "rmse_pp":
                    float(np.sqrt(np.mean(values**2)))
            })

    error_summary = pd.DataFrame(
        error_summary_rows
    )

    save(
        error_summary,
        run / "population_bias_component_summary.tsv"
    )

    overall_rows = []

    for dataset, group in donor_errors.loc[
        donor_errors["cell_type"].isin(TYPES)
    ].groupby("dataset"):

        record = {"dataset": dataset}

        for field in error_columns:

            record[field + "_mae"] = float(
                group[field].abs().mean()
            )

        overall_rows.append(record)

    overall = pd.DataFrame(overall_rows)

    save(
        overall,
        run / "overall_composition_bias_summary.tsv"
    )

    print("\nMean absolute component errors (percentage points)")

    print(
        overall.round(6).to_string(index=False)
    )

    # Component MAEs do not generally add up to
    # total MAE because signed errors can cancel.

    print("\n===== 6. VERIFY HISTORICAL DISEASE EFFECTS =====")

    keys = [
        "dataset", "model",
        "contrast", "cell_type"
    ]

    compared = effects.merge(
        previous_effects[
            keys + ["estimate"]
        ],
        on=keys,
        validate="one_to_one"
    )

    require(
        len(compared) == 144
        and np.allclose(
            compared["observed_effect"],
            compared["estimate"],
            atol=1e-10,
            rtol=0
        ),
        "Observed historical disease effects differ"
    )

    oracle_effects = previous_effects.loc[
        previous_effects["dataset"] == "D1",
        [
            "model", "contrast",
            "cell_type", "estimate"
        ]
    ].rename(columns={
        "estimate": "historical_oracle"
    })

    compared_oracle = effects.merge(
        oracle_effects,
        on=["model", "contrast", "cell_type"],
        validate="many_to_one"
    )

    require(
        len(compared_oracle) == 144
        and np.allclose(
            compared_oracle["oracle_effect"],
            compared_oracle["historical_oracle"],
            atol=1e-10,
            rtol=0
        ),
        "Historical oracle effects differ"
    )

    print("PASS: All 144 historical disease estimates recovered.")
    print("PASS: All 144 oracle reference estimates recovered.")

    effect_summary_rows = []

    for keys, group in effects.groupby(
        ["dataset", "model"]
    ):

        dataset, model = keys

        record = {
            "dataset": dataset,
            "model": model,
            "contrasts": len(group)
        }

        for component in COMPONENTS:

            field = component + "_effect_error"

            record[component + "_mae"] = float(
                group[field].abs().mean()
            )

        record["total_effect_mae"] = float(
            group["total_effect_error"].abs().mean()
        )

        effect_summary_rows.append(record)

    effect_summary = pd.DataFrame(
        effect_summary_rows
    )

    save(
        effect_summary,
        run / "disease_contrast_bias_summary.tsv"
    )

    print("\nLog-odds effect error decomposition")

    print(
        effect_summary.loc[
            effect_summary["model"] == "log_odds"
        ].round(6).to_string(index=False)
    )

    print("\n===== 7. LEAVE-ONE-DONOR-OUT SENSITIVITY =====")

    # Reuse the previously verified regression
    # and BH implementations without modifying them.

    spec = importlib.util.spec_from_file_location(
        "previous_da",
        da / "run_differential_abundance.py"
    )

    require(
        spec is not None
        and spec.loader is not None,
        "Previous regression module unavailable"
    )

    module = importlib.util.module_from_spec(spec)

    spec.loader.exec_module(module)

    require(
        primary_log_odds is not None
        and primary_log_odds.shape == (18, 6),
        "Primary transformed outcome missing"
    )

    primary_reference = previous_effects.loc[
        (previous_effects["dataset"] == "A1")
        & (previous_effects["model"] == "log_odds")
    ].copy()

    primary_reference = primary_reference.set_index(
        ["cell_type", "contrast"]
    )

    require(
        len(primary_reference) == 18,
        "Primary result inventory differs"
    )

    for j, population in enumerate(TYPES):

        full_results, _ = module.fit_ols(
            X,
            primary_log_odds[:, j],
            contrast_matrix
        )

        for estimate in full_results:

            reference = primary_reference.loc[
                (population, estimate["contrast"])
            ]

            require(
                np.isclose(
                    estimate["estimate"],
                    reference["estimate"],
                    atol=1e-10,
                    rtol=0
                ),
                "Primary regression verification failed"
            )

    loo_rows = []

    for i, donor in enumerate(metadata.index):

        keep = np.arange(len(metadata)) != i

        X_sub = X[keep]

        require(
            X_sub.shape == (17, 4)
            and np.linalg.matrix_rank(X_sub) == 4,
            "Leave-one-out design is rank deficient"
        )

        family = []

        for j, population in enumerate(TYPES):

            estimates, _ = module.fit_ols(
                X_sub,
                primary_log_odds[keep, j],
                contrast_matrix
            )

            for estimate in estimates:

                reference = primary_reference.loc[
                    (population, estimate["contrast"])
                ]

                family.append({
                    "omitted_donor": donor,
                    "omitted_disease_group":
                        metadata.loc[
                            donor, "disease_group"
                        ],
                    "cell_type": population,
                    **estimate,
                    "full_estimate":
                        float(reference["estimate"]),
                    "full_q_value":
                        float(reference["q_value"])
                })

        require(
            len(family) == 18,
            "Unexpected leave-one-out family"
        )

        qvalues = module.bh(
            [row["p_value"] for row in family]
        )

        for record, q in zip(family, qvalues):

            record["q_value"] = float(q)

            record["effect_change"] = (
                record["estimate"]
                - record["full_estimate"]
            )

            record["sign_changed"] = bool(
                np.sign(record["estimate"])
                != np.sign(record["full_estimate"])
            )

            record["fdr_decision_changed"] = bool(
                (record["q_value"] <= 0.05)
                != (record["full_q_value"] <= 0.05)
            )

            record["fdr_significant"] = bool(
                record["q_value"] <= 0.05
            )

            loo_rows.append(record)

    loo = pd.DataFrame(loo_rows)

    require(
        len(loo) == 324
        and (loo["df"] == 13).all(),
        "Leave-one-out result inventory differs"
    )

    save(
        loo,
        run / "leave_one_donor_out_results.tsv"
    )

    loo["absolute_effect_change"] = (
        loo["effect_change"].abs()
    )

    loo_summary = loo.groupby(
        ["cell_type", "contrast"]
    ).agg(
        donor_omissions=("omitted_donor", "nunique"),
        full_estimate=("full_estimate", "first"),
        full_q_value=("full_q_value", "first"),
        minimum_estimate=("estimate", "min"),
        maximum_estimate=("estimate", "max"),
        minimum_q_value=("q_value", "min"),
        maximum_q_value=("q_value", "max"),
        maximum_absolute_effect_change=(
            "absolute_effect_change", "max"
        ),
        sign_changes=("sign_changed", "sum"),
        fdr_decision_changes=(
            "fdr_decision_changed", "sum"
        ),
        significant_omissions=(
            "fdr_significant", "sum"
        )
    ).reset_index()

    save(
        loo_summary,
        run / "leave_one_donor_out_summary.tsv"
    )

    print(
        loo_summary.loc[
            loo_summary["full_q_value"] <= 0.05,
            [
                "cell_type",
                "contrast",
                "full_q_value",
                "maximum_q_value",
                "sign_changes",
                "significant_omissions"
            ]
        ].round(6).to_string(index=False)
    )

    print("PASS: 18 donor omissions.")
    print("PASS: 324 sensitivity contrast estimates.")
    print("PASS: BH correction repeated for each omission.")

    print("\n===== 8. VERIFY PREVIOUS COMPOSITION ERRORS =====")

    old_mae = read(
        comp / "validation.json"
    )["mean_absolute_biological_composition_error_pp"]

    for record in overall_rows:

        dataset = record["dataset"]

        require(
            np.isclose(
                record["total_error_pp_mae"],
                old_mae[dataset],
                atol=1e-10,
                rtol=0
            ),
            "Historical composition MAE differs"
        )

    print("PASS: Original composition errors exactly recovered.")

    print("\n===== 9. VERIFY ORIGINAL RESEARCH STATE =====")

    for path, expected in protected.items():

        require(
            sha(path) == expected,
            f"Frozen research input changed: {path.name}"
        )

    guard()

    stable = loo_summary.loc[
        (loo_summary["full_q_value"] <= 0.05)
        & (loo_summary["significant_omissions"] == 18)
    ]

    primary_sig = loo_summary.loc[
        loo_summary["full_q_value"] <= 0.05
    ]

    summary = {
        "status":
            "single_cell_composition_bias_review_ready",
        "audit_utc":
            datetime.now(timezone.utc).isoformat(),
        "published_commit": head,
        "synthetic_only": True,
        "independent_donors": 18,
        "qc_arms": 2,
        "annotation_methods": 2,
        "datasets_decomposed": 4,
        "biological_populations": 6,
        "composition_categories": 7,
        "decomposition_stages": 5,
        "additive_error_components": 4,
        "donor_bias_records": len(donor_errors),
        "donor_population_retention_records":
            len(retention),
        "qc_class_retention_records":
            len(retention_classes),
        "disease_effect_decompositions": len(effects),
        "challenge_to_clean_mapping_verified": True,
        "challenge_construction_composition_error_zero": True,
        "all_composition_decompositions_close": True,
        "all_effect_decompositions_close": True,
        "historical_composition_errors_reproduced": True,
        "historical_effect_estimates_reproduced": True,
        "qc_arm_results": arm_summary,
        "overall_composition_bias": overall_rows,
        "disease_effect_bias": effect_summary_rows,
        "leave_one_out_donor_omissions": 18,
        "leave_one_out_estimates": len(loo),
        "primary_full_model_significant_contrasts":
            len(primary_sig),
        "primary_significant_under_all_omissions":
            len(stable),
        "leave_one_out_sign_changes":
            int(loo["sign_changed"].sum()),
        "leave_one_out_fdr_decision_changes":
            int(loo["fdr_decision_changed"].sum()),
        "protected_inputs_verified": len(protected),
        "original_research_inputs_preserved": True,
        "oracle_used_only_for_evaluation": True,
        "new_qc_thresholds_selected": False,
        "donors_excluded_from_primary_model": 0,
        "real_data_approved": False,
        "hybrid_model_approved": False,
        "repository_unchanged": True,
        "git_commit_performed": False,
        "github_push_performed": False,
        "output_checksums": {
            path.name: sha(path)
            for path in sorted(run.iterdir())
            if path.is_file()
            and path.suffix in {".py", ".json", ".tsv"}
            and path.name != "validation.json"
        }
    }

    write(run / "validation.json", summary)

    print("\n===== FINAL COMPOSITION BIAS SUMMARY =====")

    print(json.dumps(summary, indent=2))

    print("\nAnalysis checkpoint:", run)

    print("================================================")
    print("QC-INDUCED COMPOSITION BIAS ANALYSIS COMPLETED")
    print("GENUINE-CELL RETENTION QUANTIFIED")
    print("RESIDUAL DOUBLET CONTRIBUTIONS QUANTIFIED")
    print("ANNOTATION ERROR SEPARATED")
    print("144 DISEASE EFFECTS DECOMPOSED")
    print("324 LEAVE-ONE-DONOR-OUT ESTIMATES")
    print("HISTORICAL STATISTICAL RESULTS PRESERVED")
    print("READY FOR SPARSE PSEUDOBULK AGGREGATION")
    print("NO COMMIT OR GITHUB PUSH PERFORMED")
    print("================================================")


if __name__ == "__main__":
    main()

