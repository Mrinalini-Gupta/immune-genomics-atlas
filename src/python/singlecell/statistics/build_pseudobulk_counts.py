#!/usr/bin/env python3
"""Sparse donor-by-population aggregation of raw synthetic RNA counts."""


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

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse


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

ARMS = {
    "A_baseline_qc": ("A", 9001),
    "B_hybrid_qc": ("B", 8321),
    "C_clean_reference": ("C", 9000)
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


def save(frame, path, index=False):

    frame.to_csv(
        path,
        sep="\t",
        index=index,
        float_format="%.15g",
        na_rep="NA"
    )


def git(*args):

    return subprocess.check_output(
        ["git", *args],
        text=True
    ).strip()


def cell_table(path):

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


def integer_csr(matrix, name):

    require(
        sparse.issparse(matrix),
        f"Expected sparse count matrix: {name}"
    )

    result = sparse.csr_matrix(
        matrix, copy=False
    )

    require(
        np.isfinite(result.data).all()
        and np.all(result.data >= 0)
        and np.all(
            result.data == np.floor(result.data)
        ),
        f"Noninteger or invalid raw counts: {name}"
    )

    result = result.astype(
        np.int64, copy=True
    )

    result.sum_duplicates()
    result.eliminate_zeros()
    result.sort_indices()

    return result


def main():

    parser = argparse.ArgumentParser(
        description=__doc__
    )

    for name in [
        "discovery",
        "annotation",
        "independent",
        "composition",
        "bias",
        "publication-preparation",
        "output"
    ]:

        parser.add_argument(
            "--" + name,
            type=Path,
            required=True
        )

    args = parser.parse_args()

    root = Path.cwd().resolve()

    disc = args.discovery.resolve()
    ann = args.annotation.resolve()
    ind = args.independent.resolve()
    comp = args.composition.resolve()
    bias = args.bias.resolve()
    pre = args.publication_preparation.resolve()
    run = args.output.resolve()

    head = git("rev-parse", "HEAD")

    def guard():

        require(
            git("rev-parse", "HEAD") == head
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
    print("CODE 18D.7A")
    print("SPARSE PSEUDOBULK AGGREGATION")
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

    def verify_manifest(folder, name, expected, count):

        manifest_path = folder / name

        protect(manifest_path, expected)

        manifest = read(manifest_path)

        require(
            len(manifest) == count,
            f"Unexpected manifest inventory: {name}"
        )

        for relative, fingerprint in manifest.items():

            path = folder / relative

            require(
                path.is_relative_to(folder),
                "Unsafe manifest path"
            )

            protect(path, fingerprint)

    verify_manifest(
        disc,
        "frozen_discovery_checksums.json",
        _portable_expected('discovery_manifest'),
        41
    )

    verify_manifest(
        ann,
        "frozen_annotation_checksums.json",
        _portable_expected('annotation_manifest'),
        27
    )

    input_manifest = (
        pre / "historical_independent_input_checksums.json"
    )

    protect(
        input_manifest,
        _portable_expected('independent_manifest')
    )

    independent_hashes = read(input_manifest)

    require(
        len(independent_hashes) == 7,
        "Unexpected independent input manifest"
    )

    for name, expected in independent_hashes.items():

        protect(ind / name, expected)

    truth_path = ind / "clean/cell_ground_truth.tsv"

    protect(
        truth_path,
        _portable_expected('clean_truth')
    )

    for folder, status, count in [
        (
            comp,
            "single_cell_donor_composition_review_ready",
            13
        ),
        (
            bias,
            "single_cell_composition_bias_review_ready",
            15
        )
    ]:

        evidence = read(folder / "validation.json")

        require(
            evidence["status"] == status
            and evidence["published_commit"] == head
            and len(evidence["output_checksums"]) == count,
            "Previous analytical stage incomplete"
        )

        for name, expected in (
            evidence["output_checksums"].items()
        ):

            protect(folder / name, expected)

    protect(
        comp / "donor_cell_type_counts.tsv",
        _portable_expected('composition_counts')
    )

    protect(
        bias / "overall_composition_bias_summary.tsv",
        _portable_expected('bias_summary')
    )

    print(
        "PASS:",
        len(protected),
        "protected input files."
    )

    print("\n===== 2. FREEZE PSEUDOBULK CONFIGURATION =====")

    write(
        run / "pseudobulk_configuration.json",
        {
            "synthetic_only": True,
            "biological_replication_unit": "donor",
            "primary_dataset": "A1",
            "oracle_dataset": "D1",
            "aggregation": "sum",
            "input_layer": "counts",
            "input_counts_verified_against_original": True,
            "aggregation_dtype": "int64",
            "biological_cell_types": TYPES,
            "all_original_genes_retained": True,
            "expected_genes": 3000,
            "expected_donors": 18,
            "unclassified_counts_audited_separately": True,
            "normalisation_performed": False,
            "gene_filtering_performed": False,
            "sample_exclusion_performed": False,
            "differential_expression_performed": False,
            "real_data_approved": False
        }
    )

    metadata = pd.read_csv(
        comp / "donor_metadata.tsv",
        sep="\t", dtype=str
    ).set_index("donor_id")

    require(
        len(metadata) == 18
        and metadata.index.is_unique,
        "Unexpected donor inventory"
    )

    donors = list(metadata.index)

    prior_counts = pd.read_csv(
        comp / "donor_cell_type_counts.tsv",
        sep="\t"
    )

    require(
        len(prior_counts) == 126
        and not prior_counts.duplicated(
            ["dataset", "donor_id"]
        ).any(),
        "Invalid historical composition table"
    )

    group_keys = [
        (donor, population)
        for donor in donors
        for population in CATEGORIES
    ]

    group_index = {
        key: j
        for j, key in enumerate(group_keys)
    }

    biological_rows = np.array([
        j for j, (_, population)
        in enumerate(group_keys)
        if population != UNKNOWN
    ])

    unknown_rows = np.array([
        j for j, (_, population)
        in enumerate(group_keys)
        if population == UNKNOWN
    ])

    require(
        len(group_keys) == 126
        and len(biological_rows) == 108
        and len(unknown_rows) == 18,
        "Invalid pseudobulk grouping structure"
    )

    summary = {}
    sample_frames = []

    gene_reference = None
    clean_cluster_counts = None

    def aggregate(dataset, matrix, predictions, label, genes):

        require(
            matrix.shape == (
                len(predictions), 3000
            ),
            "Matrix and prediction dimensions differ"
        )

        require(
            set(predictions[label]).issubset(CATEGORIES)
            and set(predictions["donor_id"]).issubset(donors),
            "Unknown donor or population labels"
        )

        # Construct a one-hot sparse aggregation matrix:
        # 126 donor-category groups x N cells.

        assignments = np.array([
            group_index[(donor, population)]
            for donor, population in zip(
                predictions["donor_id"],
                predictions[label]
            )
        ], dtype=np.int64)

        grouping = sparse.csr_matrix(
            (
                np.ones(
                    len(predictions),
                    dtype=np.int64
                ),
                (
                    assignments,
                    np.arange(len(predictions))
                )
            ),
            shape=(
                len(group_keys),
                len(predictions)
            )
        )

        require(
            np.all(
                np.asarray(
                    grouping.sum(axis=0)
                ).ravel() == 1
            ),
            "Each cell must belong to exactly one group"
        )

        aggregated = sparse.csr_matrix(
            grouping @ matrix
        )

        require(
            aggregated.shape == (126, 3000)
            and aggregated.dtype == np.int64
            and np.all(aggregated.data >= 0),
            "Invalid aggregate count matrix"
        )

        n_cells = np.bincount(
            assignments,
            minlength=126
        )

        # Verify cell inventory against 18D.6A.

        expected = prior_counts.loc[
            prior_counts["dataset"] == dataset
        ].set_index(
            "donor_id"
        ).loc[donors, CATEGORIES]

        require(
            np.array_equal(
                n_cells.reshape(18, 7),
                expected.to_numpy()
            ),
            f"Historical cell counts differ: {dataset}"
        )

        source_gene_totals = np.asarray(
            matrix.sum(axis=0)
        ).ravel()

        aggregate_gene_totals = np.asarray(
            aggregated.sum(axis=0)
        ).ravel()

        require(
            np.array_equal(
                source_gene_totals,
                aggregate_gene_totals
            ),
            f"Per-gene count conservation failed: {dataset}"
        )

        source_cell_libraries = np.asarray(
            matrix.sum(axis=1)
        ).ravel()

        aggregate_libraries = np.asarray(
            aggregated.sum(axis=1)
        ).ravel()

        require(
            np.array_equal(
                np.asarray(
                    grouping @ source_cell_libraries
                ).ravel(),
                aggregate_libraries
            ),
            "Group-specific library conservation failed"
        )

        require(
            int(aggregate_libraries.sum())
            == int(source_gene_totals.sum())
            and int(n_cells.sum()) == len(predictions),
            "Global count conservation failed"
        )

        dense = aggregated.toarray()

        sample_records = []

        for j, (donor, population) in enumerate(group_keys):

            sample_id = (
                donor + "__" + population
            )

            sample_records.append({
                "dataset": dataset,
                "sample_id": sample_id,
                "donor_id": donor,
                "disease_group":
                    metadata.loc[donor, "disease_group"],
                "technical_batch":
                    metadata.loc[donor, "technical_batch"],
                "cell_type": population,
                "n_cells": int(n_cells[j]),
                "library_size": int(
                    aggregate_libraries[j]
                ),
                "detected_genes": int(
                    np.count_nonzero(dense[j])
                ),
                "biological_population":
                    population != UNKNOWN
            })

        samples = pd.DataFrame(sample_records)

        biological_samples = samples.iloc[
            biological_rows
        ].reset_index(drop=True)

        unclassified_samples = samples.iloc[
            unknown_rows
        ].reset_index(drop=True)

        require(
            len(biological_samples) == 108
            and (biological_samples["n_cells"] > 0).all()
            and (biological_samples["library_size"] > 0).all(),
            "Empty biological pseudobulk sample"
        )

        dataset_dir = run / dataset
        dataset_dir.mkdir(exist_ok=False)

        # Gene x donor-population matrices for R.
        # Dense conversion occurs only after aggregation.

        biological_counts = pd.DataFrame(
            dense[biological_rows].T,
            index=pd.Index(
                genes, name="gene_id"
            ),
            columns=biological_samples["sample_id"]
        )

        unknown_counts = pd.DataFrame(
            dense[unknown_rows].T,
            index=pd.Index(
                genes, name="gene_id"
            ),
            columns=unclassified_samples["sample_id"]
        )

        require(
            biological_counts.shape == (3000, 108)
            and unknown_counts.shape == (3000, 18),
            "Unexpected output matrix dimensions"
        )

        require(
            np.array_equal(
                biological_counts.sum(axis=1).to_numpy()
                + unknown_counts.sum(axis=1).to_numpy(),
                source_gene_totals
            ),
            "Biological and unclassified counts do not reconcile"
        )

        save(
            biological_counts,
            dataset_dir / "counts.tsv",
            index=True
        )

        save(
            biological_samples,
            dataset_dir / "sample_metadata.tsv"
        )

        save(
            unknown_counts,
            dataset_dir / "unclassified_counts.tsv",
            index=True
        )

        save(
            unclassified_samples,
            dataset_dir / "unclassified_metadata.tsv"
        )

        # Independently verify written count tables.

        for name, reference in [
            ("counts.tsv", biological_counts),
            ("unclassified_counts.tsv", unknown_counts)
        ]:

            restored = pd.read_csv(
                dataset_dir / name,
                sep="\t",
                index_col=0
            )

            require(
                list(restored.index) == list(reference.index)
                and list(restored.columns)
                == list(reference.columns)
                and np.array_equal(
                    restored.to_numpy(),
                    reference.to_numpy()
                ),
                f"Count-table roundtrip differs: {dataset}/{name}"
            )

        sample_frames.append(samples)

        summary[dataset] = {
            "source_droplets": len(predictions),
            "genes": 3000,
            "biological_pseudobulk_samples": 108,
            "unclassified_audit_columns": 18,
            "biological_droplets": int(
                n_cells[biological_rows].sum()
            ),
            "unclassified_droplets": int(
                n_cells[unknown_rows].sum()
            ),
            "total_raw_counts": int(
                source_gene_totals.sum()
            ),
            "biological_raw_counts": int(
                aggregate_libraries[biological_rows].sum()
            ),
            "unclassified_raw_counts": int(
                aggregate_libraries[unknown_rows].sum()
            ),
            "minimum_cells_per_sample": int(
                biological_samples["n_cells"].min()
            ),
            "median_cells_per_sample": float(
                biological_samples["n_cells"].median()
            ),
            "maximum_cells_per_sample": int(
                biological_samples["n_cells"].max()
            ),
            "minimum_library_size": int(
                biological_samples["library_size"].min()
            ),
            "maximum_library_size": int(
                biological_samples["library_size"].max()
            ),
            "minimum_detected_genes": int(
                biological_samples["detected_genes"].min()
            ),
            "samples_below_20_cells": int(
                (biological_samples["n_cells"] < 20).sum()
            ),
            "samples_below_50_cells": int(
                (biological_samples["n_cells"] < 50).sum()
            ),
            "historical_cell_counts_reproduced": True,
            "per_gene_count_conservation": True,
            "sample_library_conservation": True,
            "written_counts_roundtrip_verified": True
        }

        print(
            "PASS:", dataset,
            "| genes:", 3000,
            "| biological samples:", 108,
            "| droplets:", len(predictions),
            "| raw counts:", int(source_gene_totals.sum()),
            "| cells/sample:",
            summary[dataset]["minimum_cells_per_sample"],
            "-",
            summary[dataset]["maximum_cells_per_sample"]
        )

        return dense.copy()

    print("\n===== 3. VERIFY RAW EXPRESSION AND AGGREGATE =====")

    for arm, (prefix, expected_cells) in ARMS.items():

        print("\nANALYTICAL ARM:", arm)

        processed_path = (
            disc / arm / "discovery_processed.h5ad"
        )

        require(
            processed_path in protected,
            "Processed expression not in frozen manifest"
        )

        processed = ad.read_h5ad(processed_path)

        require(
            processed.shape == (expected_cells, 3000)
            and "counts" in processed.layers
            and processed.obs_names.is_unique
            and processed.var_names.is_unique,
            "Unexpected processed expression structure"
        )

        raw = integer_csr(
            processed.layers["counts"],
            arm
        )

        genes = pd.Index(
            processed.var_names.astype(str)
        )

        cells = pd.Index(
            processed.obs_names.astype(str)
        )

        if gene_reference is None:

            gene_reference = genes.copy()

            save(
                pd.DataFrame({
                    "gene_id": genes
                }),
                run / "gene_inventory.tsv"
            )

        else:

            require(
                genes.equals(gene_reference),
                "Gene order differs between analytical arms"
            )

        # Verify independently against original raw
        # challenge or clean expression, not normalised X.

        source_name = (
            "clean/synthetic_clean.h5ad"
            if prefix == "C"
            else "challenge/synthetic_challenge.h5ad"
        )

        source = ad.read_h5ad(
            ind / source_name
        )

        require(
            source.obs_names.is_unique
            and source.var_names.is_unique
            and cells.isin(source.obs_names).all()
            and genes.isin(source.var_names).all(),
            "Raw source identifiers differ"
        )

        row_index = source.obs_names.get_indexer(cells)
        col_index = source.var_names.get_indexer(genes)

        original_raw = integer_csr(
            source.X,
            source_name
        )

        original_subset = original_raw[
            row_index, :
        ][:, col_index]

        require(
            original_subset.shape == raw.shape
            and (raw != original_subset).nnz == 0,
            "Preserved count layer differs from original counts"
        )

        print(
            "PASS: Raw counts exactly match original expression.",
            "| total:", int(raw.sum())
        )

        del source, original_raw, original_subset

        gc.collect()

        predictions = cell_table(
            ann / arm
            / "frozen_annotation_predictions.tsv"
        )

        require(
            set(predictions.index) == set(cells),
            "Annotation and expression cell identifiers differ"
        )

        predictions = predictions.loc[cells].copy()

        for column in META:

            require(
                column in processed.obs.columns,
                f"Missing expression metadata: {column}"
            )

            require(
                np.array_equal(
                    predictions[column].to_numpy(),
                    processed.obs[column].astype(str).to_numpy()
                ),
                f"Annotation metadata differs: {column}"
            )

        observed_metadata = (
            predictions[META]
            .drop_duplicates()
            .set_index("donor_id")
            .reindex(donors)
        )

        pd.testing.assert_frame_equal(
            observed_metadata,
            metadata[META[1:]]
        )

        for suffix, method in METHODS.items():

            dataset = prefix + suffix

            result = aggregate(
                dataset,
                raw,
                predictions,
                method,
                genes
            )

            if dataset == "C1":

                clean_cluster_counts = result.copy()

        # The oracle is constructed separately using
        # known labels from the original clean cohort.

        if prefix == "C":

            truth = cell_table(truth_path)

            require(
                len(truth) == 9000
                and set(truth.index) == set(cells),
                "Clean oracle cell identities differ"
            )

            truth = truth.loc[cells]

            require(
                np.array_equal(
                    truth["donor_id"].to_numpy(),
                    predictions["donor_id"].to_numpy()
                ),
                "Oracle donor identities differ"
            )

            oracle = predictions[META].copy()

            oracle["true_cell_type"] = (
                truth["true_cell_type"]
            )

            oracle_counts = aggregate(
                "D1",
                raw,
                oracle,
                "true_cell_type",
                genes
            )

            require(
                clean_cluster_counts is not None
                and np.array_equal(
                    clean_cluster_counts,
                    oracle_counts
                ),
                "Clean-reference and oracle pseudobulk differ"
            )

            print(
                "PASS: C1 and D1 pseudobulk counts identical."
            )

        del processed, raw, predictions

        gc.collect()

    print("\n===== 4. VERIFY COMPLETE PSEUDOBULK INVENTORY =====")

    require(
        set(summary) == {
            "A1", "A2", "B1", "B2",
            "C1", "C2", "D1"
        },
        "Unexpected dataset inventory"
    )

    all_samples = pd.concat(
        sample_frames,
        ignore_index=True
    )

    biological_samples = all_samples.loc[
        all_samples["biological_population"]
    ].copy()

    require(
        len(all_samples) == 882
        and len(biological_samples) == 756
        and not all_samples.duplicated(
            ["dataset", "sample_id"]
        ).any(),
        "Pseudobulk sample inventory differs"
    )

    for keys, samples in biological_samples.groupby(
        ["dataset", "cell_type"]
    ):

        require(
            len(samples) == 18
            and samples["donor_id"].nunique() == 18
            and samples["disease_group"]
                .value_counts().to_dict()
                == {"HC": 6, "RA": 6, "PsA": 6},
            f"Incomplete biological replication: {keys}"
        )

    save(
        all_samples,
        run / "all_pseudobulk_sample_metadata.tsv"
    )

    save(
        biological_samples,
        run / "biological_pseudobulk_sample_metadata.tsv"
    )

    dataset_summary = pd.DataFrame([
        {"dataset": dataset, **result}
        for dataset, result in summary.items()
    ])

    save(
        dataset_summary,
        run / "pseudobulk_dataset_summary.tsv"
    )

    print(
        dataset_summary[
            [
                "dataset",
                "source_droplets",
                "biological_pseudobulk_samples",
                "total_raw_counts",
                "unclassified_raw_counts",
                "minimum_cells_per_sample",
                "median_cells_per_sample",
                "maximum_cells_per_sample",
                "samples_below_20_cells",
                "samples_below_50_cells"
            ]
        ].to_string(index=False)
    )

    print("PASS: Seven pseudobulk datasets.")
    print("PASS: 756 biological dataset-sample records.")
    print("PASS: 126 unclassified audit columns.")
    print("PASS: All 42 dataset-population groups have 18 donors.")

    print("\n===== 5. SUMMARISE POPULATION-LEVEL SAMPLE QUALITY =====")

    population_summary = biological_samples.groupby(
        ["dataset", "cell_type"]
    ).agg(
        donors=("donor_id", "nunique"),
        total_cells=("n_cells", "sum"),
        minimum_cells=("n_cells", "min"),
        median_cells=("n_cells", "median"),
        maximum_cells=("n_cells", "max"),
        minimum_library=("library_size", "min"),
        median_library=("library_size", "median"),
        maximum_library=("library_size", "max"),
        minimum_detected_genes=("detected_genes", "min")
    ).reset_index()

    require(
        len(population_summary) == 42
        and (population_summary["donors"] == 18).all(),
        "Population summary inventory differs"
    )

    save(
        population_summary,
        run / "population_pseudobulk_summary.tsv"
    )

    print("\nPRIMARY DATASET A1")

    print(
        population_summary.loc[
            population_summary["dataset"] == "A1"
        ].to_string(index=False)
    )

    print("\n===== 6. VERIFY ORIGINAL RESEARCH STATE =====")

    for path, expected in protected.items():

        require(
            sha(path) == expected,
            f"Frozen input changed: {path.name}"
        )

    guard()

    output_checksums = {
        str(path.relative_to(run)): sha(path)
        for path in sorted(run.rglob("*"))
        if path.is_file()
        and path.suffix in {".py", ".json", ".tsv"}
        and path.name != "validation.json"
    }

    evidence = {
        "status":
            "single_cell_pseudobulk_aggregation_review_ready",
        "audit_utc":
            datetime.now(timezone.utc).isoformat(),
        "published_commit": head,
        "synthetic_only": True,
        "primary_dataset": "A1",
        "oracle_dataset": "D1",
        "biological_replication_unit": "donor",
        "independent_donors": 18,
        "biological_cell_types": 6,
        "genes_preserved": 3000,
        "pseudobulk_datasets": 7,
        "biological_dataset_sample_records": 756,
        "unclassified_audit_columns": 126,
        "dataset_population_groups": 42,
        "all_population_groups_have_18_donors": True,
        "raw_count_layers_verified_against_original": True,
        "integer_count_aggregation": True,
        "sparse_cell_level_aggregation": True,
        "all_raw_counts_conserved": True,
        "all_per_gene_counts_conserved": True,
        "all_sample_library_sizes_conserved": True,
        "historical_cell_type_counts_reproduced": True,
        "all_count_tables_roundtrip_verified": True,
        "clean_reference_equals_oracle": True,
        "unclassified_expression_preserved_separately": True,
        "normalisation_performed": False,
        "gene_filtering_performed": False,
        "donor_exclusion_performed": False,
        "differential_expression_performed": False,
        "dataset_results": summary,
        "protected_input_files": len(protected),
        "original_research_inputs_preserved": True,
        "real_data_approved": False,
        "hybrid_model_approved": False,
        "repository_unchanged": True,
        "git_commit_performed": False,
        "github_push_performed": False,
        "output_checksums": output_checksums
    }

    write(
        run / "validation.json",
        evidence
    )

    print("\n===== FINAL PSEUDOBULK AGGREGATION SUMMARY =====")

    print(json.dumps(evidence, indent=2))

    print("\nPseudobulk checkpoint:", run)

    print("================================================")
    print("SPARSE PSEUDOBULK AGGREGATION COMPLETED")
    print("SEVEN PSEUDOBULK DATASETS")
    print("3,000 ORIGINAL GENES PRESERVED")
    print("756 BIOLOGICAL DATASET-SAMPLE RECORDS")
    print("ALL RAW GENE COUNTS CONSERVED")
    print("ALL 18 DONORS PRESERVED PER POPULATION")
    print("UNCLASSIFIED COUNTS AUDITED")
    print("READY FOR EXPERIMENTAL DESIGN AND GENE FILTERING")
    print("NO COMMIT OR GITHUB PUSH PERFORMED")
    print("================================================")


if __name__ == "__main__":
    main()

