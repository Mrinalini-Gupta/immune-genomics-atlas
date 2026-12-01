#!/usr/bin/env python3

"""Independent validation of the synthetic RNA-seq experiment."""

import csv
import math
import sys
from pathlib import Path


def validate(root):
    def read_tsv(filename):
        with (root / filename).open(newline="") as handle:
            return list(csv.DictReader(handle, delimiter="\t"))

    def close(a, b):
        assert math.isclose(
            float(a),
            float(b),
            rel_tol=1e-9,
            abs_tol=1e-9,
        ), (a, b)

    def sign(x):
        return (x > 0) - (x < 0)

    methods = ["DESeq2", "edgeR", "limma_voom"]

    expected_files = [
        "synthetic_counts.tsv",
        "sample_metadata.tsv",
        "simulation_ground_truth.tsv",
        "DESeq2_results.tsv",
        "edgeR_results.tsv",
        "limma_voom_results.tsv",
        "combined_differential_expression.tsv",
        "method_performance.tsv",
        "jaccard_agreement.tsv",
        "pca_coordinates.tsv",
        "pca.png",
        "volcano_comparison.png",
        "deseq2_ma.png",
        "expression_heatmap.png",
        "method_performance.png",
        "experiment_parameters.txt",
        "session_info.txt",
        "analysis.log",
    ]

    for name in expected_files:
        path = root / name
        assert path.is_file() and path.stat().st_size > 0, name

        if path.suffix == ".png":
            with path.open("rb") as handle:
                assert handle.read(8) == b"\x89PNG\r\n\x1a\n"

    truth_rows = read_tsv("simulation_ground_truth.tsv")

    truth = {
        r["gene"]: float(r["true_log2FC"])
        for r in truth_rows
    }

    assert len(truth_rows) == len(truth) == 2000
    assert sum(v == 2 for v in truth.values()) == 100
    assert sum(v == -2 for v in truth.values()) == 100
    assert sum(v == 0 for v in truth.values()) == 1800

    metadata = read_tsv("sample_metadata.tsv")

    samples = [r["sample"] for r in metadata]

    assert len(samples) == len(set(samples)) == 12
    assert sum(r["condition"] == "control" for r in metadata) == 6
    assert sum(r["condition"] == "disease" for r in metadata) == 6

    counts = read_tsv("synthetic_counts.tsv")

    assert len(counts) == 2000
    assert {r["gene"] for r in counts} == set(truth)

    for row in counts:
        assert set(row) == {"gene", *samples}
        values = [int(row[s]) for s in samples]
        assert all(v >= 0 for v in values)
        assert sum(values) > 0

    metrics = {
        r["method"]: r
        for r in read_tsv("method_performance.tsv")
    }

    assert set(metrics) == set(methods)

    discoveries = {}

    for method in methods:

        rows = read_tsv(f"{method}_results.tsv")

        assert len(rows) == 2000
        assert {r["gene"] for r in rows} == set(truth)

        tp = fp = tn = fn = correct_direction = 0

        squared_errors = []
        selected = set()
        pvalues = []
        adjusted_values = {}

        for row in rows:
            gene = row["gene"]
            actual = truth[gene] != 0

            assert row["method"] == method

            close(row["true_log2FC"], truth[gene])

            p = float(row["p_value"])
            adjusted = float(row["adjusted_p"])
            effect = float(row["log2FC"])

            assert math.isfinite(p) and 0 <= p <= 1
            assert math.isfinite(adjusted) and 0 <= adjusted <= 1
            assert math.isfinite(effect)

            pvalues.append((gene, p))
            adjusted_values[gene] = adjusted

            predicted = adjusted < 0.05

            assert predicted == (row["significant"] == "TRUE")

            if predicted:
                selected.add(gene)

            if actual and predicted:
                tp += 1

                if sign(effect) == sign(truth[gene]):
                    correct_direction += 1

            elif not actual and predicted:
                fp += 1

            elif not actual and not predicted:
                tn += 1

            else:
                fn += 1

            squared_errors.append((effect - truth[gene]) ** 2)

        # Independently reconstruct Benjamini-Hochberg adjustment.
        ordered = sorted(pvalues, key=lambda x: x[1])

        running = 1.0
        m = len(ordered)

        for i in range(m - 1, -1, -1):
            gene, p = ordered[i]
            running = min(running, p * m / (i + 1))
            close(adjusted_values[gene], running)

        calculated = {
            "TP": tp,
            "FP": fp,
            "TN": tn,
            "FN": fn,
            "discoveries": tp + fp,
            "sensitivity": tp / (tp + fn),
            "specificity": tn / (tn + fp),
            "precision": tp / (tp + fp),
            "observed_FDP": fp / max(tp + fp, 1),
            "directional_accuracy": correct_direction / tp,
            "log2FC_RMSE": math.sqrt(
                sum(squared_errors) / len(squared_errors)
            ),
            "missing_adjusted_p": 0,
        }

        for key, value in calculated.items():
            close(metrics[method][key], value)

        assert tp + fn == 200
        assert tn + fp == 1800
        assert tp >= 100

        discoveries[method] = selected

        print(
            f"PASS: {method} | "
            f"TP={tp} FP={fp} TN={tn} FN={fn} | "
            f"FDP={calculated['observed_FDP']:.6f}"
        )

    agreement = {
        r["method"]: r
        for r in read_tsv("jaccard_agreement.tsv")
    }

    for a in methods:
        for b in methods:

            A = discoveries[a]
            B = discoveries[b]

            expected = len(A & B) / len(A | B)

            close(agreement[a][b], expected)

    print("PASS: Independent Jaccard calculations.")
    print("PASS: Independent BH adjustment verification.")
    print("PASS: Fold-change RMSE and directional accuracy.")
    print("PASS: All synthetic RNA-seq regression tests.")


if __name__ == "__main__":
    assert len(sys.argv) == 2, "Supply the experiment output directory."
    validate(Path(sys.argv[1]))
