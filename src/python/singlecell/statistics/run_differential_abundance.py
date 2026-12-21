#!/usr/bin/env python3
"""Donor-level differential abundance in synthetic single-cell data."""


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
import itertools
import json
import subprocess

from pathlib import Path
from datetime import datetime, timezone

import numpy as np
import pandas as pd

from scipy import stats


TYPES = [
    "Macrophage",
    "Monocyte",
    "T_cell",
    "B_cell",
    "Fibroblast",
    "Endothelial"
]

CATEGORIES = TYPES + ["Unclassified"]

DATASETS = [
    "A1", "A2", "B1", "B2",
    "C1", "C2", "D1"
]

MODELS = [
    "log_odds",
    "percentage_points",
    "clr"
]

CONTRASTS = {
    "RA_vs_HC": ("RA", "HC"),
    "PsA_vs_HC": ("PsA", "HC"),
    "RA_vs_PsA": ("RA", "PsA")
}

ALPHA = 0.05

TOL = 1e-10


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


def write(path, obj):

    Path(path).write_text(
        json.dumps(
            obj, indent=2, allow_nan=False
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


def git(*args):

    return subprocess.check_output(
        ["git", *args], text=True
    ).strip()


def bh(pvalues):
    """Benjamini-Hochberg adjusted p-values."""

    p = np.asarray(pvalues, dtype=float)

    require(
        p.ndim == 1
        and len(p) > 0
        and np.isfinite(p).all()
        and np.all((p >= 0) & (p <= 1)),
        "Invalid p-values"
    )

    order = np.argsort(p, kind="stable")

    ranked = p[order]

    adjusted = (
        ranked * len(p)
        / np.arange(1, len(p) + 1)
    )

    adjusted = np.minimum.accumulate(
        adjusted[::-1]
    )[::-1]

    result = np.empty_like(p)

    result[order] = np.minimum(
        adjusted, 1.0
    )

    return result


def fit_ols(X, y, contrast_matrix):
    """Equal-weight donor regression with classical t inference."""

    n, p = X.shape

    require(
        np.linalg.matrix_rank(X) == p,
        "Rank-deficient model"
    )

    beta = np.linalg.lstsq(
        X, y, rcond=None
    )[0]

    fitted = X @ beta
    residuals = y - fitted

    df = n - p

    sse = float(residuals @ residuals)
    sigma2 = sse / df

    require(
        np.isfinite(sigma2)
        and sigma2 > 0,
        "Nonpositive residual variance"
    )

    xtx_inv = np.linalg.inv(X.T @ X)

    covariance = sigma2 * xtx_inv

    leverage = np.einsum(
        "ij,jk,ik->i",
        X, xtx_inv, X
    )

    require(
        np.all(leverage < 1),
        "Invalid leverage"
    )

    cooks = (
        residuals**2
        / (p * sigma2)
        * leverage
        / (1 - leverage)**2
    )

    centered = y - y.mean()

    tss = float(centered @ centered)

    r2 = 1.0 - sse / tss

    shapiro = stats.shapiro(residuals)

    critical = float(
        stats.t.ppf(1 - ALPHA / 2, df)
    )

    results = []

    for name, contrast in contrast_matrix.items():

        effect = float(contrast @ beta)

        variance = float(
            contrast @ covariance @ contrast
        )

        require(
            variance > 0,
            "Nonpositive contrast variance"
        )

        se = np.sqrt(variance)

        statistic = effect / se

        pvalue = float(
            2 * stats.t.sf(
                abs(statistic), df
            )
        )

        results.append({
            "contrast": name,
            "estimate": effect,
            "standard_error": float(se),
            "statistic": float(statistic),
            "df": int(df),
            "p_value": pvalue,
            "ci_lower": float(
                effect - critical * se
            ),
            "ci_upper": float(
                effect + critical * se
            )
        })

    diagnostics = {
        "donors": n,
        "design_rank": p,
        "residual_df": df,
        "residual_sd": float(np.sqrt(sigma2)),
        "r_squared": float(r2),
        "shapiro_w": float(shapiro.statistic),
        "shapiro_p": float(shapiro.pvalue),
        "maximum_cooks_distance": float(cooks.max()),
        "maximum_leverage": float(leverage.max()),
        "cooks_above_4_over_n": int(
            np.sum(cooks > 4 / n)
        )
    }

    return results, diagnostics


def permutation_weights(metadata, first, second):
    """Enumerate all 400 balanced within-batch assignments."""

    groups = metadata["disease_group"].to_numpy()

    batches = metadata["technical_batch"].to_numpy()

    eligible = np.isin(
        groups, [first, second]
    )

    blocks = []

    for batch in sorted(set(batches)):

        positions = np.flatnonzero(
            eligible & (batches == batch)
        )

        require(
            len(positions) == 6
            and np.sum(
                groups[positions] == first
            ) == 3
            and np.sum(
                groups[positions] == second
            ) == 3,
            "Unbalanced permutation block"
        )

        allocations = list(
            itertools.combinations(
                positions, 3
            )
        )

        require(
            len(allocations) == 20,
            "Unexpected allocation count"
        )

        blocks.append(allocations)

    require(
        len(blocks) == 2,
        "Unexpected batch count"
    )

    weights = []

    for assignment in itertools.product(*blocks):

        w = np.zeros(len(metadata))

        w[eligible] = -1 / 6

        selected = [
            idx
            for block in assignment
            for idx in block
        ]

        w[selected] = 1 / 6

        weights.append(w)

    W = np.asarray(weights)

    observed = np.zeros(len(metadata))

    observed[groups == first] = 1 / 6

    observed[groups == second] = -1 / 6

    require(
        W.shape == (400, 18)
        and len(np.unique(W, axis=0)) == 400,
        "Permutation inventory differs"
    )

    require(
        np.sum(
            np.all(
                np.isclose(W, observed),
                axis=1
            )
        ) == 1,
        "Observed allocation not uniquely represented"
    )

    return W, observed


def main():

    parser = argparse.ArgumentParser(
        description=__doc__
    )

    parser.add_argument(
        "--composition",
        type=Path,
        required=True
    )

    parser.add_argument(
        "--output",
        type=Path,
        required=True
    )

    args = parser.parse_args()

    root = Path.cwd().resolve()

    pre = args.composition.resolve()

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
        run.is_relative_to(root / "scratch")
        and run.is_dir()
        and not (run / "validation.json").exists(),
        "Unexpected output directory"
    )

    print("================================================")
    print("IMMUNE GENOMICS ATLAS")
    print("CODE 18D.6B")
    print("DONOR-LEVEL DIFFERENTIAL ABUNDANCE")
    print("================================================")

    print("\n===== 1. VERIFY COMPOSITION CHECKPOINT =====")

    previous = read(pre / "validation.json")

    require(
        previous["status"]
        == "single_cell_donor_composition_review_ready"
        and previous["published_commit"] == head
        and previous["independent_donors"] == 18
        and previous["composition_datasets"] == 7
        and previous["all_counts_conserved"]
        and previous["all_proportions_sum_to_one"]
        and not previous["inferential_tests_performed"],
        "Composition checkpoint incomplete"
    )

    anchors = {
        "donor_cell_type_counts.tsv":
            _portable_expected('composition_counts'),

        "design_matrix.tsv":
            _portable_expected('composition_design'),

        "contrast_matrix.tsv":
            _portable_expected('composition_contrasts'),

        "donor_metadata.tsv":
            _portable_expected('composition_metadata')
    }

    protected = previous["output_checksums"]

    require(
        len(protected) == 13,
        "Unexpected composition source inventory"
    )

    for name, expected in anchors.items():

        require(
            protected[name] == expected,
            f"Integrity anchor differs: {name}"
        )

    for name, expected in protected.items():

        require(
            sha(pre / name) == expected,
            f"Composition input changed: {name}"
        )

    print("PASS: All 13 composition artifacts verified.")

    print("\n===== 2. LOAD STATISTICAL DESIGN =====")

    metadata = pd.read_csv(
        pre / "donor_metadata.tsv",
        sep="\t",
        dtype=str
    ).set_index("donor_id")

    design = pd.read_csv(
        pre / "design_matrix.tsv",
        sep="\t"
    ).set_index("donor_id")

    contrast_frame = pd.read_csv(
        pre / "contrast_matrix.tsv",
        sep="\t"
    ).set_index("contrast")

    require(
        metadata.index.is_unique
        and len(metadata) == 18
        and metadata.index.equals(design.index)
        and list(design.columns)
        == list(contrast_frame.columns)
        and set(contrast_frame.index)
        == set(CONTRASTS),
        "Design or donor ordering differs"
    )

    X = design.to_numpy(dtype=float)

    require(
        X.shape == (18, 4)
        and np.linalg.matrix_rank(X) == 4,
        "Unexpected design dimensions"
    )

    expected_X = np.column_stack([
        np.ones(18),
        (metadata["technical_batch"] == "B").astype(float),
        (metadata["disease_group"] == "RA").astype(float),
        (metadata["disease_group"] == "PsA").astype(float)
    ])

    require(
        np.array_equal(X, expected_X),
        "Design coding differs"
    )

    contrast_matrix = {
        name: contrast_frame.loc[name].to_numpy(
            dtype=float
        )
        for name in CONTRASTS
    }

    expected_contrasts = {
        "RA_vs_HC": [0, 0, 1, 0],
        "PsA_vs_HC": [0, 0, 0, 1],
        "RA_vs_PsA": [0, 0, 1, -1]
    }

    for name, values in expected_contrasts.items():

        require(
            np.array_equal(
                contrast_matrix[name], values
            ),
            "Disease contrast coding differs"
        )

    print("PASS: 18 independent donors.")
    print("PASS: Full-rank 18 x 4 design.")
    print("PASS: 14 residual degrees of freedom.")

    print("\n===== 3. FREEZE ANALYSIS CONFIGURATION =====")

    configuration = {
        "synthetic_only": True,
        "primary_dataset": "A1",
        "primary_model": "log_odds",
        "biological_replication_unit": "donor",
        "equal_donor_weights": True,
        "design_formula":
            "~ technical_batch + disease_group",
        "reference_disease": "HC",
        "reference_batch": "A",
        "biological_populations": TYPES,
        "contrasts": list(CONTRASTS),
        "models": MODELS,
        "pseudocount": 0,
        "primary_denominator":
            "all_other_retained_droplets",
        "percentage_point_denominator":
            "all_retained_droplets",
        "clr_reference":
            "geometric_mean_of_six_biological_populations",
        "unclassified_excluded_only_from_clr_reference": True,
        "confidence_level": 0.95,
        "confidence_intervals_multiplicity_adjusted": False,
        "fdr_method": "Benjamini-Hochberg",
        "hypotheses_per_testing_family": 18,
        "fdr_threshold": ALPHA,
        "permutation_statistic":
            "absolute_batch_balanced_pairwise_log_odds_difference",
        "permutation_allocations_per_contrast": 400,
        "permutation_null_assumption":
            "within_batch_exchangeability",
        "real_data_approved": False
    }

    write(
        run / "differential_abundance_configuration.json",
        configuration
    )

    permutation_designs = {}

    for name, (first, second) in CONTRASTS.items():

        permutation_designs[name] = (
            permutation_weights(
                metadata, first, second
            )
        )

    print("PASS: All model specifications frozen.")
    print("PASS: Three exact permutation designs.")

    print("\n===== 4. LOAD ALL SEVEN COUNT DATASETS =====")

    counts = pd.read_csv(
        pre / "donor_cell_type_counts.tsv",
        sep="\t"
    )

    require(
        len(counts) == 126
        and set(counts["dataset"]) == set(DATASETS)
        and not counts.duplicated(
            ["dataset", "donor_id"]
        ).any(),
        "Unexpected composition matrix"
    )

    model_rows = []
    diagnostics_rows = []
    permutation_rows = []
    transformed_rows = []

    for dataset in DATASETS:

        sub = counts.loc[
            counts["dataset"] == dataset
        ].set_index(
            "donor_id"
        ).reindex(metadata.index)

        require(
            len(sub) == 18
            and not sub[CATEGORIES].isna().any().any(),
            f"Incomplete donor matrix: {dataset}"
        )

        pd.testing.assert_frame_equal(
            sub[
                ["disease_group", "technical_batch"]
            ],
            metadata[
                ["disease_group", "technical_batch"]
            ]
        )

        raw = sub[CATEGORIES].to_numpy(dtype=float)

        total = sub["total_droplets"].to_numpy(
            dtype=float
        )

        require(
            np.all(raw >= 0)
            and np.all(raw == np.floor(raw))
            and np.array_equal(
                raw.sum(axis=1), total
            ),
            f"Count conservation failed: {dataset}"
        )

        biological = sub[TYPES].to_numpy(
            dtype=float
        )

        other = total[:, None] - biological

        require(
            np.all(biological > 0)
            and np.all(other > 0),
            "Zero counts require a separately reviewed method"
        )

        proportions = biological / total[:, None]

        log_odds = np.log(
            biological / other
        )

        log_counts = np.log(biological)

        clr = (
            log_counts
            - log_counts.mean(
                axis=1, keepdims=True
            )
        )

        require(
            np.allclose(
                clr.sum(axis=1),
                0, atol=1e-12, rtol=0
            ),
            "CLR zero-sum constraint failed"
        )

        outcomes = {
            "log_odds": log_odds,
            "percentage_points":
                100 * proportions,
            "clr": clr
        }

        print("\nANALYSE:", dataset)

        for model, matrix in outcomes.items():

            require(
                matrix.shape == (18, 6)
                and np.isfinite(matrix).all(),
                "Invalid transformed matrix"
            )

            for j, population in enumerate(TYPES):

                y = matrix[:, j]

                for i, donor in enumerate(metadata.index):

                    transformed_rows.append({
                        "dataset": dataset,
                        "model": model,
                        "donor_id": donor,
                        "cell_type": population,
                        "transformed_value": float(y[i])
                    })

                estimates, diagnostics = fit_ols(
                    X, y, contrast_matrix
                )

                diagnostics_rows.append({
                    "dataset": dataset,
                    "model": model,
                    "cell_type": population,
                    **diagnostics
                })

                for estimate in estimates:

                    row = {
                        "dataset": dataset,
                        "model": model,
                        "cell_type": population,
                        **estimate
                    }

                    if model != "percentage_points":

                        row.update({
                            "exponentiated_effect": float(
                                np.exp(row["estimate"])
                            ),
                            "exponentiated_ci_lower": float(
                                np.exp(row["ci_lower"])
                            ),
                            "exponentiated_ci_upper": float(
                                np.exp(row["ci_upper"])
                            )
                        })

                    else:

                        row.update({
                            "exponentiated_effect": np.nan,
                            "exponentiated_ci_lower": np.nan,
                            "exponentiated_ci_upper": np.nan
                        })

                    model_rows.append(row)

                    if model == "log_odds":

                        W, observed = permutation_designs[
                            row["contrast"]
                        ]

                        statistic = float(observed @ y)

                        require(
                            np.isclose(
                                statistic,
                                row["estimate"],
                                atol=TOL, rtol=0
                            ),
                            "Permutation and regression effects differ"
                        )

                        null_distribution = W @ y

                        extreme = int(np.sum(
                            np.abs(null_distribution)
                            >= abs(statistic) - 1e-12
                        ))

                        require(
                            1 <= extreme <= 400,
                            "Invalid permutation count"
                        )

                        permutation_rows.append({
                            "dataset": dataset,
                            "cell_type": population,
                            "contrast": row["contrast"],
                            "observed_effect": statistic,
                            "total_permutations": 400,
                            "extreme_permutations": extreme,
                            "permutation_p_value":
                                extreme / 400
                        })

            print(
                "PASS:", model,
                "| 18 disease contrast estimates"
            )

    print("\n===== 5. MULTIPLE-TESTING CORRECTION =====")

    results = pd.DataFrame(model_rows)

    diagnostics = pd.DataFrame(diagnostics_rows)

    permutation = pd.DataFrame(permutation_rows)

    transformed = pd.DataFrame(transformed_rows)

    require(
        len(results) == 378
        and len(diagnostics) == 126
        and len(permutation) == 126
        and len(transformed) == 2268,
        "Unexpected statistical result inventory"
    )

    result_keys = [
        "dataset", "model", "cell_type", "contrast"
    ]

    require(
        not results.duplicated(result_keys).any(),
        "Duplicate regression results"
    )

    results["q_value"] = np.nan

    for _, rows in results.groupby(
        ["dataset", "model"]
    ):

        require(
            len(rows) == 18,
            "Unexpected regression testing family"
        )

        results.loc[
            rows.index, "q_value"
        ] = bh(rows["p_value"].to_numpy())

    permutation["permutation_q_value"] = np.nan

    for _, rows in permutation.groupby("dataset"):

        require(
            len(rows) == 18,
            "Unexpected permutation testing family"
        )

        permutation.loc[
            rows.index, "permutation_q_value"
        ] = bh(
            rows["permutation_p_value"].to_numpy()
        )

    results["fdr_significant"] = (
        results["q_value"] <= ALPHA
    )

    permutation["permutation_fdr_significant"] = (
        permutation["permutation_q_value"] <= ALPHA
    )

    require(
        results["q_value"].notna().all()
        and permutation["permutation_q_value"].notna().all()
        and np.all(
            results["q_value"]
            >= results["p_value"] - 1e-14
        )
        and np.all(
            permutation["permutation_q_value"]
            >= permutation["permutation_p_value"] - 1e-14
        ),
        "FDR adjustment failed"
    )

    save(
        results,
        run / "differential_abundance_results.tsv"
    )

    save(
        diagnostics,
        run / "regression_diagnostics.tsv"
    )

    save(
        permutation,
        run / "exact_permutation_results.tsv"
    )

    save(
        transformed,
        run / "transformed_donor_composition.tsv"
    )

    print("PASS: 378 regression estimates.")
    print("PASS: 126 regression model diagnostics.")
    print("PASS: 126 exact permutation tests.")
    print("PASS: Family-specific BH correction.")

    print("\n===== 6. BUILD PRIMARY SCIENTIFIC RESULTS =====")

    primary = results.loc[
        (results["dataset"] == "A1")
        & (results["model"] == "log_odds")
    ].copy()

    primary = primary.merge(
        permutation.loc[
            permutation["dataset"] == "A1",
            [
                "dataset",
                "cell_type",
                "contrast",
                "permutation_p_value",
                "permutation_q_value",
                "permutation_fdr_significant"
            ]
        ],
        on=["dataset", "cell_type", "contrast"],
        validate="one_to_one"
    )

    absolute = results.loc[
        (results["dataset"] == "A1")
        & (results["model"] == "percentage_points"),
        [
            "cell_type",
            "contrast",
            "estimate",
            "ci_lower",
            "ci_upper"
        ]
    ].rename(columns={
        "estimate": "difference_pp",
        "ci_lower": "difference_pp_ci_lower",
        "ci_upper": "difference_pp_ci_upper"
    })

    primary = primary.merge(
        absolute,
        on=["cell_type", "contrast"],
        validate="one_to_one"
    )

    primary["both_tests_fdr_significant"] = (
        primary["fdr_significant"]
        & primary["permutation_fdr_significant"]
    )

    require(
        len(primary) == 18,
        "Incomplete primary result inventory"
    )

    save(
        primary,
        run / "primary_differential_abundance.tsv"
    )

    columns = [
        "cell_type",
        "difference_pp",
        "exponentiated_effect",
        "ci_lower",
        "ci_upper",
        "p_value",
        "q_value",
        "permutation_p_value",
        "permutation_q_value"
    ]

    for contrast in CONTRASTS:

        print("\nPRIMARY:", contrast)

        print(
            primary.loc[
                primary["contrast"] == contrast,
                columns
            ].round(6).to_string(index=False)
        )

    print("\n===== 7. COMPARE WITH REALISED ORACLE =====")

    oracle = results.loc[
        results["dataset"] == "D1",
        [
            "model",
            "cell_type",
            "contrast",
            "estimate",
            "q_value",
            "fdr_significant"
        ]
    ].rename(columns={
        "estimate": "oracle_estimate",
        "q_value": "oracle_q_value",
        "fdr_significant": "oracle_fdr_significant"
    })

    comparison = results.loc[
        results["dataset"] != "D1"
    ].merge(
        oracle,
        on=["model", "cell_type", "contrast"],
        validate="many_to_one"
    )

    require(
        len(comparison) == 324,
        "Unexpected oracle comparison inventory"
    )

    comparison["signed_effect_error"] = (
        comparison["estimate"]
        - comparison["oracle_estimate"]
    )

    comparison["absolute_effect_error"] = (
        comparison["signed_effect_error"].abs()
    )

    comparison["effect_direction_agrees"] = (
        np.sign(comparison["estimate"])
        == np.sign(comparison["oracle_estimate"])
    )

    comparison["fdr_decision_agrees"] = (
        comparison["fdr_significant"]
        == comparison["oracle_fdr_significant"]
    )

    comparison["both_significant"] = (
        comparison["fdr_significant"]
        & comparison["oracle_fdr_significant"]
    )

    comparison["candidate_only_significant"] = (
        comparison["fdr_significant"]
        & ~comparison["oracle_fdr_significant"]
    )

    comparison["oracle_only_significant"] = (
        ~comparison["fdr_significant"]
        & comparison["oracle_fdr_significant"]
    )

    save(
        comparison,
        run / "oracle_effect_comparison.tsv"
    )

    oracle_summary = comparison.groupby(
        ["dataset", "model"],
        sort=False
    ).agg(
        contrasts=("contrast", "size"),
        mean_absolute_effect_error=(
            "absolute_effect_error", "mean"
        ),
        maximum_absolute_effect_error=(
            "absolute_effect_error", "max"
        ),
        direction_agreements=(
            "effect_direction_agrees", "sum"
        ),
        decision_agreements=(
            "fdr_decision_agrees", "sum"
        ),
        both_significant=(
            "both_significant", "sum"
        ),
        candidate_only_significant=(
            "candidate_only_significant", "sum"
        ),
        oracle_only_significant=(
            "oracle_only_significant", "sum"
        )
    ).reset_index()

    save(
        oracle_summary,
        run / "oracle_effect_recovery_summary.tsv"
    )

    print(
        oracle_summary.loc[
            oracle_summary["model"] == "log_odds"
        ].round(6).to_string(index=False)
    )

    print("\n===== 8. VERIFY CLEAN-REFERENCE RECOVERY =====")

    clean = results.loc[
        results["dataset"] == "C1"
    ].drop(columns="dataset").reset_index(drop=True)

    true = results.loc[
        results["dataset"] == "D1"
    ].drop(columns="dataset").reset_index(drop=True)

    pd.testing.assert_frame_equal(
        clean, true, check_exact=True
    )

    clean_perm = permutation.loc[
        permutation["dataset"] == "C1"
    ].drop(columns="dataset").reset_index(drop=True)

    true_perm = permutation.loc[
        permutation["dataset"] == "D1"
    ].drop(columns="dataset").reset_index(drop=True)

    pd.testing.assert_frame_equal(
        clean_perm, true_perm, check_exact=True
    )

    print("PASS: C1 reproduces all D1 regression results.")
    print("PASS: C1 reproduces all D1 permutation results.")

    print("\n===== 9. SUMMARISE MODEL SENSITIVITY =====")

    model_summary = results.groupby(
        ["dataset", "model"]
    ).agg(
        hypotheses=("p_value", "size"),
        fdr_significant=("fdr_significant", "sum"),
        minimum_p_value=("p_value", "min"),
        minimum_q_value=("q_value", "min")
    ).reset_index()

    save(
        model_summary,
        run / "model_significance_summary.tsv"
    )

    print(model_summary.round(6).to_string(index=False))

    primary_diagnostics = diagnostics.loc[
        (diagnostics["dataset"] == "A1")
        & (diagnostics["model"] == "log_odds")
    ]

    print("\nPrimary model diagnostics")

    print(
        primary_diagnostics[
            [
                "cell_type",
                "residual_sd",
                "r_squared",
                "shapiro_p",
                "maximum_cooks_distance"
            ]
        ].round(5).to_string(index=False)
    )

    print("\n===== 10. VERIFY ORIGINAL RESEARCH STATE =====")

    for name, expected in protected.items():

        require(
            sha(pre / name) == expected,
            f"Original composition artifact changed: {name}"
        )

    guard()

    significant_records = []

    for _, row in primary.loc[
        primary["fdr_significant"]
    ].iterrows():

        significant_records.append({
            "cell_type": str(row["cell_type"]),
            "contrast": str(row["contrast"]),
            "log_odds_effect": float(row["estimate"]),
            "relative_odds_ratio": float(
                row["exponentiated_effect"]
            ),
            "odds_ratio_ci_lower": float(
                row["exponentiated_ci_lower"]
            ),
            "odds_ratio_ci_upper": float(
                row["exponentiated_ci_upper"]
            ),
            "difference_pp": float(row["difference_pp"]),
            "q_value": float(row["q_value"]),
            "permutation_q_value": float(
                row["permutation_q_value"]
            )
        })

    summary = {
        "status":
            "single_cell_differential_abundance_review_ready",
        "audit_utc":
            datetime.now(timezone.utc).isoformat(),
        "published_commit": head,
        "synthetic_only": True,
        "independent_donors": 18,
        "regression_design_rank": 4,
        "regression_residual_df": 14,
        "datasets": 7,
        "regression_models": 3,
        "biological_populations": 6,
        "disease_contrasts": 3,
        "regression_estimates": len(results),
        "regression_diagnostics": len(diagnostics),
        "exact_permutation_tests": len(permutation),
        "permutations_per_test": 400,
        "total_permutation_statistics":
            len(permutation) * 400,
        "hypotheses_per_fdr_family": 18,
        "regression_fdr_families": 21,
        "permutation_fdr_families": 7,
        "primary_dataset": "A1",
        "primary_model": "log_odds",
        "primary_hypotheses": len(primary),
        "primary_regression_fdr_significant": int(
            primary["fdr_significant"].sum()
        ),
        "primary_permutation_fdr_significant": int(
            primary["permutation_fdr_significant"].sum()
        ),
        "primary_both_tests_fdr_significant": int(
            primary["both_tests_fdr_significant"].sum()
        ),
        "primary_significant_results":
            significant_records,
        "oracle_comparison_records": len(comparison),
        "clean_reference_matches_oracle_exactly": True,
        "all_donors_equally_weighted": True,
        "pseudocount_used": False,
        "cell_level_pseudoreplication_used": False,
        "historical_composition_inputs_preserved": True,
        "oracle_significance_is_population_truth": False,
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

    print("\n===== FINAL DIFFERENTIAL ABUNDANCE SUMMARY =====")

    print(json.dumps(summary, indent=2))

    print("\nAnalysis checkpoint:", run)

    print("================================================")
    print("DIFFERENTIAL ABUNDANCE ANALYSIS COMPLETED")
    print("18 INDEPENDENT DONORS")
    print("378 REGRESSION ESTIMATES")
    print("126 EXACT PERMUTATION TESTS")
    print("50,400 PERMUTATION STATISTICS")
    print("FDR CORRECTION COMPLETED")
    print("ORACLE EFFECT RECOVERY EVALUATED")
    print("READY FOR QC-INDUCED COMPOSITION BIAS ANALYSIS")
    print("NO COMMIT OR GITHUB PUSH PERFORMED")
    print("================================================")


if __name__ == "__main__":
    main()

