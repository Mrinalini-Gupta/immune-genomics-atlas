import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time

from datetime import datetime, timezone
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

from scipy import sparse
from scipy.stats import hypergeom


CFG = Path(sys.argv[1]).resolve()
STAGE = sys.argv[2]

CONFIG = json.loads(CFG.read_text())

ROOT = Path(CONFIG["root"])
RUN = Path(CONFIG["run"])
SCRATCH = ROOT / "scratch"

HEAD = CONFIG["published_commit"]

SOURCES = {
    name: Path(record["path"])
    for name, record in CONFIG["sources"].items()
}

RTOL = CONFIG["numeric_relative_tolerance"]
ATOL = CONFIG["numeric_absolute_tolerance"]

ARMS = [
    "A1", "A2", "A3",
    "B1", "B2", "B3", "B4", "B5"
]

PRIMARY = [
    "Fibroblast",
    "Endothelial",
    "Myeloid"
]

started = time.monotonic()


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def read(path):
    return json.loads(Path(path).read_text())


def sha(path):

    digest = hashlib.sha256()

    with Path(path).open("rb") as stream:

        for block in iter(
            lambda: stream.read(4194304), b""
        ):
            digest.update(block)

    return digest.hexdigest()


def write(path, obj):

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    temporary = path.with_suffix(
        path.suffix + ".tmp"
    )

    temporary.write_text(
        json.dumps(
            obj,
            indent=2,
            sort_keys=True,
            allow_nan=False
        ) + "\n"
    )

    temporary.replace(path)


def table(path, **kwargs):

    return pd.read_csv(
        path,
        sep="\t",
        low_memory=False,
        **kwargs
    )


def bools(values):

    text = values.astype(str).str.lower()

    require(
        text.isin(["true", "false"]).all(),
        "Invalid Boolean column"
    )

    return text == "true"


def guard():

    def git(*args):

        return subprocess.check_output(
            ["git", *args],
            cwd=ROOT,
            text=True
        ).strip()

    require(
        git("branch", "--show-current") == "main"
        and git("rev-parse", "HEAD") == HEAD
        and git("rev-parse", "origin/main") == HEAD
        and not git("status", "--porcelain"),
        "Repository state changed"
    )


def equal(a, b):

    np.testing.assert_allclose(
        a,
        b,
        rtol=RTOL,
        atol=ATOL,
        equal_nan=True
    )


def manifest(name):

    return read(
        SOURCES[name] / "validation.json"
    )


def receipt(name, **details):

    report = {
        "status": "passed",
        "stage": name,
        "audit_utc": datetime.now(
            timezone.utc
        ).isoformat(),
        "published_commit": HEAD,
        "configuration_sha256": sha(CFG),
        "elapsed_seconds": round(
            time.monotonic()-started, 3
        ),
        **details
    }

    write(
        RUN / "audits" / f"{name}.json",
        report
    )

    print(json.dumps(report, indent=2))


def bh(values, family_size=None):

    p = np.asarray(values, dtype=float)

    require(
        np.all(np.isnan(p) | np.isfinite(p)),
        "Infinite p-values"
    )

    result = np.full(
        p.shape, np.nan
    )

    valid = np.flatnonzero(
        np.isfinite(p)
    )

    if not len(valid):
        return result

    require(
        np.all(
            (p[valid] >= 0) &
            (p[valid] <= 1)
        ),
        "Invalid p-value range"
    )

    order = valid[
        np.argsort(
            p[valid],
            kind="stable"
        )
    ]

    # Match the frozen 18P testing-family policy:
    # include eligible hypotheses with missing p-values
    # in the family size, while preserving their NA results.
    n = (
        len(p)
        if family_size is None
        else family_size
    )

    require(
        n >= len(valid),
        "Invalid testing family"
    )

    q = (
        p[order] * n
        / np.arange(1, len(order)+1)
    )

    q = np.minimum.accumulate(
        q[::-1]
    )[::-1]

    result[order] = np.minimum(
        q, 1.
    )

    return result


equal(
    bh([.01, .04, .03, .002]),
    [.02, .04, .04, .008]
)

equal(
    bh([.01, np.nan, .02], 3),
    [.03, np.nan, .03]
)

guard()


# ============================================================
# RULE 1: VERIFY FROZEN CHECKPOINTS AND HISTORICAL INPUTS
# ============================================================

if STAGE == "sources":

    checked = {}

    def verify(path, expected):

        path = Path(path).resolve()

        require(
            path.is_file()
            and path.is_relative_to(SCRATCH),
            f"Invalid protected source: {path}"
        )

        if path not in checked:
            checked[path] = sha(path)

        require(
            checked[path] == expected,
            f"Checksum mismatch: {path}"
        )

    inventory = []

    for name, folder in SOURCES.items():

        report = manifest(name)

        require(
            report["status"]
                == CONFIG["sources"][name]["expected_status"]
            and report["published_commit"] == HEAD
            and not report.get(
                "human_data_uploaded_to_github", False
            ),
            f"Unexpected source status: {name}"
        )

        files = report["output_checksums"]

        for relative, expected in files.items():

            path = (folder / relative).resolve()

            require(
                path.is_relative_to(folder),
                "Checkpoint output escapes source directory"
            )

            verify(path, expected)

        protected = (
            folder / "protected_input_checksums.json"
        )

        if protected.is_file():

            for relative, expected in read(
                protected
            ).items():

                verify(
                    ROOT / relative,
                    expected
                )

        inventory.append({
            "checkpoint": name,
            "status": report["status"],
            "output_files": len(files),
            "manifest_sha256": sha(
                folder / "validation.json"
            )
        })

        print(
            f"PASS: {name} | "
            f"{len(files)} checkpoint outputs"
        )

    # Verify the scoped historical approvals.

    approval_keys = {
        "abundance":
            "exploratory_abundance_testing_approved",
        "expression":
            "exploratory_expression_approved",
        "pathways":
            "exploratory_pathway_analysis_approved"
    }

    for name, field in approval_keys.items():

        approval = read(
            SOURCES[name] / "approval_review.json"
        )

        require(
            approval[field],
            f"Missing previous approval: {name}"
        )

        require(
            not approval.get(
                "publication_approved", False
            ),
            "Unexpected publication approval"
        )

    pd.DataFrame(inventory).to_csv(
        RUN / "source_checkpoint_inventory.tsv",
        sep="\t",
        index=False
    )

    write(
        RUN / "verified_source_checksums.json",
        {
            str(path.relative_to(ROOT)): digest
            for path, digest in checked.items()
        }
    )

    receipt(
        STAGE,
        checkpoints_verified=len(inventory),
        unique_source_files_verified=len(checked),
        prior_scoped_approvals_verified=3
    )


# ============================================================
# RULE 2: INDEPENDENT DIFFERENTIAL ABUNDANCE REPLAY
# ============================================================

elif STAGE == "abundance":

    POP = SOURCES["populations"]
    DA = SOURCES["abundance"]

    composition = table(
        POP / "sample_population_composition.tsv"
    )

    inventory = table(
        POP / "sample_inventory.tsv"
    )

    results = table(
        DA / "all_differential_abundance_results.tsv"
    )

    permutations = table(
        DA / "complete_permutation_distributions.tsv"
    )

    allocations = table(
        DA / "exact_permutation_allocations.tsv"
    )

    omissions = table(
        DA / "leave_one_sample_out_sensitivity.tsv"
    )

    require(
        len(composition) == 1302
        and len(results) == 42
        and len(permutations) == 5292
        and len(allocations) == 126
        and len(omissions) == 378,
        "Unexpected abundance inventory"
    )

    samples = inventory[
        inventory["disease_group"].isin(
            ["RA", "PsA"]
        )
    ].sort_values("sample_accession")

    names = samples["sample_accession"].tolist()

    observed = (
        samples["disease_group"].to_numpy() == "RA"
    )

    require(
        len(names) == 9
        and observed.sum() == 4,
        "Unexpected patient-associated sample inventory"
    )

    masks = np.zeros(
        (126, 9),
        dtype=bool
    )

    for i, selected in enumerate(
        combinations(range(9), 4)
    ):

        masks[i, list(selected)] = True

    np.testing.assert_array_equal(
        allocations[names].to_numpy(dtype=int),
        masks.astype(int)
    )

    for record in results.itertuples():

        frame = composition[
            (composition["arm"] == record.arm)
            & (
                composition["annotation"]
                == record.annotation
            )
        ].set_index(
            "sample_accession"
        ).loc[names]

        values = frame[
            "within_sample_fraction"
        ].to_numpy(dtype=float)

        delta = 100 * (
            values[observed].mean()
            - values[~observed].mean()
        )

        stats = 100 * (
            masks.astype(float) @ values / 4
            - (~masks).astype(float) @ values / 5
        )

        extreme = int(
            (
                np.abs(stats)
                >= abs(delta)-1e-10
            ).sum()
        )

        pvalue = extreme / 126

        equal(
            delta,
            record.RA_minus_PsA_difference_pp
        )

        equal(
            pvalue,
            record.exact_permutation_pvalue
        )

        require(
            extreme == record.extreme_allocations,
            "Different extreme permutation count"
        )

        saved = permutations[
            (permutations["arm"] == record.arm)
            & (
                permutations["annotation"]
                == record.annotation
            )
        ].sort_values("allocation_id")

        equal(
            stats,
            saved["permuted_effect_pp"]
        )

        saved_omissions = omissions[
            (omissions["arm"] == record.arm)
            & (
                omissions["annotation"]
                == record.annotation
            )
        ].set_index("omitted_sample")

        for j, name in enumerate(names):

            keep = np.arange(9) != j

            effect = 100 * (
                values[keep & observed].mean()
                - values[keep & ~observed].mean()
            )

            equal(
                effect,
                saved_omissions.loc[
                    name, "effect_pp"
                ]
            )

    for _, frame in results.groupby("arm"):

        equal(
            frame["BH_FDR"],
            bh(frame["exact_permutation_pvalue"])
        )

    require(
        int(
            results.loc[
                results["arm"] == "B2",
                "BH_FDR"
            ].lt(.05).sum()
        ) == 0,
        "Primary negative finding changed"
    )

    receipt(
        STAGE,
        independent_permutation_tests_replayed=42,
        permutation_statistics_verified=5292,
        omission_effects_verified=378,
        BH_families_verified=7,
        primary_FDR_discoveries=0
    )


# ============================================================
# RULE 3: RAW-COUNT PSEUDOBULK CONSERVATION AND EXPORT AUDIT
# ============================================================

elif STAGE == "pseudobulk":

    PB = SOURCES["pseudobulk"]
    NORM = SOURCES["normalisation"]

    groups = table(
        PB / "pseudobulk_group_index.tsv"
    ).sort_values("group_index")

    genes = table(
        PB / "gene_inventory.tsv"
    )

    qc = table(
        PB / "pseudobulk_library_QC.tsv"
    )

    inventory = table(
        PB / "expression_design_inventory.tsv"
    )

    sample_inventory = table(
        NORM / "sample_atlas_inventory.tsv"
    ).set_index("sample_accession")

    require(
        len(groups) == 93
        and len(genes) == 33538
        and len(qc) == 1302
        and len(inventory) == 28
        and len(sample_inventory) == 14,
        "Unexpected pseudobulk dimensions"
    )

    group_keys = pd.MultiIndex.from_frame(
        groups[["arm", "annotation"]]
    )

    group_lookup = {
        (row.arm, row.annotation):
            int(row.group_index)
        for row in groups.itertuples()
    }

    exported = {}

    for record in inventory.itertuples():

        counts = table(
            PB / record.matrix_path
        )

        metadata = table(
            PB / record.sample_metadata_path
        )

        require(
            counts["gene_id"].tolist()
                == genes["gene_id"].tolist()
            and counts.columns[1:].tolist()
                == metadata["sample_accession"].tolist(),
            "Exported gene or sample order changed"
        )

        numeric = counts.iloc[:, 1:].to_numpy()

        require(
            np.issubdtype(
                numeric.dtype, np.integer
            )
            and np.all(numeric >= 0),
            "Noninteger or negative pseudobulk counts"
        )

        np.testing.assert_array_equal(
            numeric.sum(axis=0),
            metadata["library_size"]
        )

        exported[record.design_id] = {
            "arm": record.arm,
            "annotation": record.annotation,
            "samples": counts.columns[1:].tolist(),
            "counts": numeric
        }

    s3_total = 0
    s4_total = 0
    verified_columns = 0
    conservation_checks = 0

    for gsm in sorted(sample_inventory.index):

        sample = sample_inventory.loc[gsm]

        raw = sparse.load_npz(
            NORM / sample["raw_matrix"]
        )

        meta = table(
            NORM / "samples" / gsm
            / "S3_cell_metadata.tsv"
        )

        require(
            raw.shape == (len(meta), 33538)
            and np.issubdtype(
                raw.dtype, np.integer
            ),
            "Invalid original raw count matrix"
        )

        np.testing.assert_array_equal(
            meta["S3_matrix_row"].astype(int),
            np.arange(1, len(meta)+1)
        )

        s4 = (
            meta["S4_no_retention"]
            .astype(int).to_numpy() == 1
        )

        original_s3 = np.asarray(
            raw.sum(axis=0, dtype=np.int64)
        ).ravel()

        original_s4 = np.asarray(
            raw[s4].sum(axis=0, dtype=np.int64)
        ).ravel()

        s3_total += int(original_s3.sum())
        s4_total += int(original_s4.sum())

        aggregate_file = (
            PB / "sample_aggregates"
            / f"{gsm}.npz"
        )

        with np.load(
            aggregate_file,
            allow_pickle=False
        ) as saved:

            counts = saved["counts"]
            sizes = saved["profile_counts"]

            require(
                counts.shape == (93, 33538)
                and counts.dtype == np.int64
                and saved["gene_ids"].tolist()
                    == genes["gene_id"].tolist()
                and saved["arms"].tolist()
                    == groups["arm"].tolist()
                and saved["annotations"].tolist()
                    == groups["annotation"].tolist(),
                "Sample aggregate identity differs"
            )

        for arm in ARMS:

            positions = groups.loc[
                groups["arm"] == arm,
                "group_index"
            ].to_numpy(dtype=int)

            expected = (
                original_s3
                if arm.startswith("A")
                else original_s4
            )

            np.testing.assert_array_equal(
                counts[positions].sum(
                    axis=0,
                    dtype=np.int64
                ),
                expected
            )

            conservation_checks += 1

        original_qc = qc[
            qc["sample_accession"] == gsm
        ].set_index(
            ["arm", "annotation"]
        ).loc[group_keys]

        np.testing.assert_array_equal(
            counts.sum(axis=1),
            original_qc["library_size"]
        )

        np.testing.assert_array_equal(
            sizes,
            original_qc["profiles"]
        )

        for design in exported.values():

            if gsm not in design["samples"]:
                continue

            column = design["samples"].index(gsm)

            row = group_lookup[(
                design["arm"],
                design["annotation"]
            )]

            np.testing.assert_array_equal(
                design["counts"][:, column],
                counts[row]
            )

            verified_columns += 1

        print(
            f"PASS: {gsm} | "
            "all eight arms conserve raw counts"
        )

        del raw, counts, original_s3, original_s4

    require(
        s3_total == 394153971
        and s4_total == 318630951
        and conservation_checks == 112
        and verified_columns == 245,
        "Cohort-wide conservation differs"
    )

    receipt(
        STAGE,
        sample_aggregates_verified=14,
        gene_features=33538,
        full_gene_conservation_checks=112,
        pseudobulk_library_records=1302,
        expression_exports_verified=28,
        exact_exported_sample_columns_verified=245,
        original_S3_counts=s3_total,
        original_S4_counts=s4_total
    )


# ============================================================
# RULE 4: DIFFERENTIAL EXPRESSION STATISTICAL AUDIT
# ============================================================

elif STAGE == "expression":

    DE = SOURCES["expression"]

    summary = table(
        DE / "all_expression_fit_summary.tsv"
    )

    require(
        len(summary) == 31
        and summary["job_id"].is_unique,
        "Unexpected expression design inventory"
    )

    methods = [
        "edgeR", "DESeq2", "limma"
    ]

    tested_records = 0
    complete_records = 0
    method_families = 0
    primary_hits = 0

    for record in summary.itertuples():

        folder = DE / "fits" / record.job_id

        frame = table(
            folder / "all_gene_results.tsv.gz"
        )

        require(
            len(frame) == 33538
            and frame["gene_id"].is_unique,
            "Gene result inventory differs"
        )

        keep = bools(
            frame["retained_by_common_filter"]
        ).to_numpy()

        n = int(keep.sum())

        require(
            n == record.retained_genes,
            "Gene filtering inventory differs"
        )

        tested_records += n
        complete_records += len(frame)

        for method in methods:

            p = frame[
                f"{method}_pvalue"
            ].to_numpy(dtype=float)

            q = frame[
                f"{method}_FDR"
            ].to_numpy(dtype=float)

            require(
                np.isnan(p[~keep]).all()
                and np.isnan(q[~keep]).all(),
                "Filtered genes received statistical tests"
            )

            equal(
                q[keep],
                bh(
                    p[keep],
                    family_size=n
                )
            )

            significant = int(
                (
                    frame[f"{method}_FDR"].lt(.05)
                    & frame[
                        f"{method}_log2FC"
                    ].notna()
                ).sum()
            )

            expected = getattr(
                record,
                f"{method}_FDR_below_0_05"
            )

            require(
                significant == expected,
                "Discovery inventory changed"
            )

            method_families += 1

        if str(record.primary).lower() == "true":

            primary_hits += int(
                frame["edgeR_FDR"].lt(.05).sum()
            )

        print(
            f"PASS: {record.job_id} | "
            f"{n} retained genes | "
            "three BH families verified"
        )

    primary = table(
        DE / "primary_all_gene_results.tsv.gz"
    )

    retained = bools(
        primary["retained_by_common_filter"]
    )

    equal(
        primary.loc[
            retained,
            "edgeR_FDR_pooled_three_primary_lineages"
        ],
        bh(
            primary.loc[
                retained,
                "edgeR_pvalue"
            ]
        )
    )

    omissions = table(
        DE / "primary_all_omission_effects.tsv.gz"
    )

    omission_inventory = table(
        DE / "primary_omission_fit_inventory.tsv"
    )

    require(
        len(omission_inventory) == 26
        and not omissions.duplicated([
            "job_id",
            "gene_id",
            "omitted_sample"
        ]).any(),
        "Primary omission inventory differs"
    )

    equal(
        omissions["absolute_log2FC_change"],
        (
            omissions["full_log2FC"]
            - omissions["omitted_log2FC"]
        ).abs()
    )

    np.testing.assert_array_equal(
        bools(omissions["direction_preserved"]),
        np.sign(omissions["full_log2FC"])
        == np.sign(omissions["omitted_log2FC"])
    )

    require(
        tested_records == 307290
        and complete_records == 1039678
        and method_families == 93
        and primary_hits == 35,
        "Final expression inventory differs"
    )

    receipt(
        STAGE,
        expression_designs_verified=31,
        method_specific_BH_families_verified=93,
        pooled_primary_BH_family_verified=True,
        complete_gene_design_records=complete_records,
        edgeR_tested_gene_design_records=tested_records,
        primary_edgeR_discoveries=primary_hits,
        primary_omission_fits_verified=26,
        omission_effect_records_verified=len(omissions),
        expression_models_refitted=False
    )


# ============================================================
# RULE 5: GSEA, ORA AND CAMERA STATISTICAL AUDIT
# ============================================================

elif STAGE == "pathways":

    PE = SOURCES["pathways"]

    gsea = table(
        PE / "all_gsea_results.tsv.gz",
        usecols=[
            "ranking_id",
            "database",
            "term_id",
            "pvalue",
            "FDR",
            "NES"
        ]
    )

    ora = table(
        PE / "all_ORA_results.tsv.gz",
        usecols=[
            "ranking_id",
            "database",
            "direction",
            "term_id",
            "universe_genes",
            "effective_size",
            "selected_genes",
            "overlap_genes",
            "expected_overlap",
            "pvalue",
            "FDR"
        ]
    )

    camera = table(
        PE / "all_CAMERA_results.tsv.gz",
        usecols=[
            "source_job",
            "database",
            "term_id",
            "pvalue",
            "FDR"
        ]
    )

    require(
        len(gsea) == 313707
        and len(ora) == 349044
        and len(camera) == 17462,
        "Pathway result inventory differs"
    )

    def audit_families(frame, keys):

        families = 0

        for _, part in frame.groupby(keys):

            require(
                part["term_id"].is_unique,
                "Duplicate pathway testing record"
            )

            equal(
                part["FDR"],
                bh(part["pvalue"])
            )

            families += 1

        return families

    gsea_families = audit_families(
        gsea,
        ["ranking_id", "database"]
    )

    ora_families = audit_families(
        ora,
        ["ranking_id", "database", "direction"]
    )

    camera_families = audit_families(
        camera,
        ["source_job", "database"]
    )

    require(
        gsea_families == 110
        and ora_families == 124
        and camera_families == 6,
        "Incorrect pathway testing family inventory"
    )

    # Independently recompute every hypergeometric
    # probability from its original count table.

    M = ora["universe_genes"].to_numpy(dtype=int)
    n = ora["effective_size"].to_numpy(dtype=int)
    N = ora["selected_genes"].to_numpy(dtype=int)
    k = ora["overlap_genes"].to_numpy(dtype=int)

    require(
        np.all(M > 0)
        and np.all((n >= 0) & (n <= M))
        and np.all((N >= 0) & (N <= M))
        and np.all(
            (k >= 0) & (k <= np.minimum(n, N))
        ),
        "Invalid hypergeometric count table"
    )

    recomputed = hypergeom.sf(
        k-1,
        M,
        n,
        N
    )

    equal(
        recomputed,
        ora["pvalue"]
    )

    equal(
        N*n/M,
        ora["expected_overlap"]
    )

    primary = table(
        PE / "primary_native_GSEA_results.tsv.gz"
    )

    equal(
        primary["pooled_primary_GSEA_FDR"],
        bh(primary["pvalue"])
    )

    integrated = table(
        PE / "integrated_primary_pathway_evidence.tsv.gz"
    )

    require(
        len(integrated) == 17462
        and int(
            bools(
                integrated[
                    "native_edgeR_GSEA_discovery"
                ]
            ).sum()
        ) == 1274
        and int(
            bools(
                integrated[
                    "multi_evidence_pathway_candidate"
                ]
            ).sum()
        ) == 421,
        "Primary pathway evidence inventory differs"
    )

    receipt(
        STAGE,
        GSEA_rankings_verified=55,
        GSEA_pathway_records_verified=len(gsea),
        GSEA_BH_families_verified=gsea_families,
        ORA_probabilities_independently_recomputed=len(ora),
        ORA_BH_families_verified=ora_families,
        CAMERA_pathway_records_verified=len(camera),
        CAMERA_BH_families_verified=camera_families,
        primary_pooled_GSEA_BH_verified=True,
        primary_GSEA_discoveries=1274,
        multi_evidence_pathway_candidates=421,
        missing_GSEA_pvalues=int(
            gsea["pvalue"].isna().sum()
        ),
        GSEA_models_refitted=False,
        CAMERA_models_refitted=False
    )


# ============================================================
# RULE 6: FRESH BULK-SINGLE-CELL INTEGRATION REPLAY
# ============================================================

elif STAGE == "integration_replay":

    ORIGINAL = SOURCES["integration"]

    source = ORIGINAL / "integrate_transcriptomics.py"

    expected = manifest("integration")[
        "output_checksums"
    ][source.name]

    require(
        sha(source) == expected,
        "Original integration source changed"
    )

    replay = Path(
        tempfile.mkdtemp(
            prefix="integration-replay-",
            dir=RUN
        )
    )

    (replay / "figures").mkdir()

    copied = replay / source.name

    shutil.copy2(source, copied)

    require(
        sha(copied) == expected,
        "Copied source differs"
    )

    environment = os.environ.copy()

    environment.update({
        "OMP_NUM_THREADS": "1",
        "OPENBLAS_NUM_THREADS": "1",
        "MKL_NUM_THREADS": "1",
        "VECLIB_MAXIMUM_THREADS": "1",
        "NUMEXPR_NUM_THREADS": "1",
        "MPLBACKEND": "Agg",
        "MPLCONFIGDIR": str(
            replay / "matplotlib_cache"
        )
    })

    command = [
        CONFIG["analysis_python"],
        "-I",
        "-B",
        "-u",
        str(copied),
        str(replay)
    ]

    print("Fresh integration replay:", replay)

    with (replay/"execution.log").open("w") as log:

        process = subprocess.Popen(
            command,
            cwd=ROOT,
            env=environment,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            bufsize=1
        )

        for line in process.stdout:

            print(line, end="", flush=True)

            log.write(line)
            log.flush()

        status = process.wait()

    require(
        status == 0,
        "Fresh integration replay failed"
    )

    replay_report = read(
        replay / "validation.json"
    )

    require(
        replay_report["status"]
            == manifest("integration")["status"]
        and replay_report["published_commit"] == HEAD,
        "Replay validation status differs"
    )

    receipt(
        STAGE,
        replay_path=str(replay),
        source_program_sha256=expected,
        replay_validation_sha256=sha(
            replay / "validation.json"
        ),
        fresh_integration_execution_completed=True,
        previous_integration_outputs_preserved=True
    )


# ============================================================
# RULE 7: EXACT AND NUMERICAL REPLAY COMPARISON
# ============================================================

elif STAGE == "integration_comparison":

    ORIGINAL = SOURCES["integration"]

    replay_receipt = read(
        RUN / "audits/integration_replay.json"
    )

    REPLAY = Path(
        replay_receipt["replay_path"]
    )

    original_manifest = manifest("integration")

    replay_manifest = read(
        REPLAY / "validation.json"
    )

    require(
        sha(REPLAY / "validation.json")
        == replay_receipt[
            "replay_validation_sha256"
        ],
        "Replay manifest changed"
    )

    fields = [
        "original_bulk_gene_records",
        "harmonised_bulk_gene_records",
        "bulk_tested_genes",
        "bulk_FDR_discoveries",
        "complete_integrated_gene_records",
        "comparable_tested_gene_lineage_records",
        "shared_directional_gene_discoveries",
        "opposite_direction_gene_discoveries",
        "complete_integrated_pathway_records",
        "comparable_pathway_lineage_records",
        "shared_directional_pathways",
        "opposite_direction_pathways",
        "cross_study_multi_evidence_pathway_candidates",
        "reference_redundancy_group_representatives",
        "complete_integrated_leading_edge_records",
        "supported_leading_edge_membership_records",
        "candidate_gene_lineage_direction_records",
        "unique_candidate_genes",
        "stringent_cross_study_gene_candidates",
        "scientific_figures_generated"
    ]

    for field in fields:

        require(
            original_manifest[field]
                == replay_manifest[field],
            f"Replay scalar differs: {field}"
        )

    comparisons = []
    total_rows = 0
    total_cells = 0

    for name, expected in sorted(
        original_manifest["output_checksums"].items()
    ):

        if not name.endswith(
            (".tsv", ".tsv.gz")
        ):
            continue

        original = ORIGINAL / name
        reproduced = REPLAY / name

        require(
            original.is_file()
            and reproduced.is_file()
            and sha(original) == expected,
            f"Missing or changed replay table: {name}"
        )

        require(
            sha(reproduced)
                == replay_manifest[
                    "output_checksums"
                ][name],
            "Replay output differs from manifest"
        )

        a = table(original)
        b = table(reproduced)

        pd.testing.assert_frame_equal(
            a,
            b,
            check_dtype=False,
            check_exact=False,
            rtol=RTOL,
            atol=ATOL
        )

        identical = (
            sha(original)
            == sha(reproduced)
        )

        comparisons.append({
            "artifact": name,
            "rows": len(a),
            "columns": len(a.columns),
            "cells": int(a.size),
            "byte_identical": identical,
            "table_comparison_passed": True,
            "relative_tolerance": RTOL,
            "absolute_tolerance": ATOL
        })

        total_rows += len(a)
        total_cells += int(a.size)

        print(
            f"PASS: {name} | "
            f"{len(a)} rows | "
            f"byte-identical={identical}"
        )

    require(
        len(comparisons) >= 20,
        "Incomplete integration replay table inventory"
    )

    figures_original = sorted(
        p.name for p in (
            ORIGINAL / "figures"
        ).glob("*.png")
    )

    figures_replay = sorted(
        p.name for p in (
            REPLAY / "figures"
        ).glob("*.png")
    )

    require(
        figures_original == figures_replay
        and len(figures_replay) == 6,
        "Replay figure inventory differs"
    )

    for name in figures_replay:

        file = REPLAY / "figures" / name

        require(
            file.stat().st_size > 0
            and sha(file)
                == replay_manifest[
                    "output_checksums"
                ][f"figures/{name}"],
            "Invalid reproduced figure"
        )

    comparison = pd.DataFrame(comparisons)

    comparison.to_csv(
        RUN / "integration_replay_comparisons.tsv",
        sep="\t",
        index=False
    )

    receipt(
        STAGE,
        scalar_metrics_reproduced=len(fields),
        tables_reproduced=len(comparison),
        byte_identical_tables=int(
            comparison["byte_identical"].sum()
        ),
        table_rows_compared=total_rows,
        table_cells_compared=total_cells,
        figures_regenerated=6,
        figure_inventory_verified=True,
        pixel_identity_claimed=False,
        stringent_candidate_genes=0
    )


# ============================================================
# RULE 8: FINAL WORKFLOW RESEARCH INTEGRITY
# ============================================================

elif STAGE == "final":

    required = [
        "sources",
        "abundance",
        "pseudobulk",
        "expression",
        "pathways",
        "integration_replay",
        "integration_comparison"
    ]

    receipts = {}

    for name in required:

        report = read(
            RUN / "audits" / f"{name}.json"
        )

        require(
            report["status"] == "passed"
            and report["published_commit"] == HEAD
            and report["configuration_sha256"]
                == sha(CFG),
            f"Invalid audit receipt: {name}"
        )

        receipts[name] = report

    source_checksums = read(
        RUN / "verified_source_checksums.json"
    )

    for relative, expected in source_checksums.items():

        path = ROOT / relative

        require(
            path.is_file()
            and sha(path) == expected,
            f"Protected source changed: {relative}"
        )

    replay = Path(
        receipts["integration_replay"]["replay_path"]
    )

    replay_report = read(
        replay / "validation.json"
    )

    for relative, expected in replay_report[
        "output_checksums"
    ].items():

        require(
            sha(replay / relative) == expected,
            f"Replayed output changed: {relative}"
        )

    guard()

    stage_rows = []

    for name, report in receipts.items():

        stage_rows.append({
            "stage": name,
            "status": report["status"],
            "elapsed_seconds": report[
                "elapsed_seconds"
            ],
            "receipt_sha256": sha(
                RUN / "audits" / f"{name}.json"
            )
        })

    pd.DataFrame(stage_rows).to_csv(
        RUN / "workflow_stage_summary.tsv",
        sep="\t",
        index=False
    )

    sources_receipt = receipts["sources"]
    abundance_receipt = receipts["abundance"]
    pb_receipt = receipts["pseudobulk"]
    de_receipt = receipts["expression"]
    pe_receipt = receipts["pathways"]
    comparison = receipts["integration_comparison"]

    report = {
        "status":
            "real_synovial_snakemake_reproducibility_ready",

        "audit_utc":
            datetime.now(timezone.utc).isoformat(),

        "published_commit": HEAD,
        "milestone": 5,

        "workflow_scope":
            "verified_checkpoint_replay_and_statistical_audit",

        "source_checkpoints_verified":
            sources_receipt["checkpoints_verified"],

        "unique_protected_sources_verified":
            len(source_checksums),

        "completed_audit_stages":
            len(receipts),

        "abundance_tests_replayed":
            abundance_receipt[
                "independent_permutation_tests_replayed"
            ],

        "abundance_permutation_statistics_verified":
            abundance_receipt[
                "permutation_statistics_verified"
            ],

        "pseudobulk_gene_conservation_checks":
            pb_receipt[
                "full_gene_conservation_checks"
            ],

        "pseudobulk_exported_sample_columns_verified":
            pb_receipt[
                "exact_exported_sample_columns_verified"
            ],

        "expression_BH_families_verified":
            de_receipt[
                "method_specific_BH_families_verified"
            ],

        "expression_gene_design_records_verified":
            de_receipt[
                "complete_gene_design_records"
            ],

        "GSEA_BH_families_verified":
            pe_receipt[
                "GSEA_BH_families_verified"
            ],

        "ORA_probabilities_recomputed":
            pe_receipt[
                "ORA_probabilities_independently_recomputed"
            ],

        "CAMERA_BH_families_verified":
            pe_receipt[
                "CAMERA_BH_families_verified"
            ],

        "integration_scalar_metrics_reproduced":
            comparison[
                "scalar_metrics_reproduced"
            ],

        "integration_tables_reproduced":
            comparison["tables_reproduced"],

        "integration_byte_identical_tables":
            comparison["byte_identical_tables"],

        "integration_table_rows_compared":
            comparison["table_rows_compared"],

        "integration_table_cells_compared":
            comparison["table_cells_compared"],

        "integration_figures_regenerated": 6,

        "integration_fresh_execution_completed":
            True,

        "full_raw_to_atlas_pipeline_reexecuted":
            False,

        "expression_models_refitted":
            False,

        "GSEA_models_refitted":
            False,

        "CAMERA_models_refitted":
            False,

        "negative_findings_preserved":
            True,

        "stringent_cross_study_gene_candidates":
            0,

        "independent_biological_validation_performed":
            False,

        "clinical_donor_independence_certified":
            False,

        "confirmatory_inference_performed":
            False,

        "publication_approved":
            False,

        "human_data_uploaded_to_github":
            False,

        "repository_unchanged":
            True,

        "git_commit_performed":
            False,

        "github_push_performed":
            False,

        "replay_checkpoint":
            str(replay.relative_to(ROOT)),

        "output_checksums": {
            str(path.relative_to(RUN)): sha(path)
            for path in sorted(RUN.rglob("*"))
            if path.is_file()
            and path != RUN/"validation.json"
            and path.name != "execution.log"
            and ".snakemake"
                not in path.relative_to(RUN).parts
            and "matplotlib_cache"
                not in path.relative_to(RUN).parts
        }
    }

    write(
        RUN / "validation.json",
        report
    )

    print("\n===== FINAL REPRODUCIBILITY SUMMARY =====")

    print(json.dumps({
        key: value
        for key, value in report.items()
        if key != "output_checksums"
    }, indent=2))

    print("\nCheckpoint:", RUN)

    print("============================================================")
    print("COMPLETE CODE 18R PASSED")
    print("SNAKEMAKE CHECKPOINT WORKFLOW COMPLETED")
    print("ABUNDANCE TESTS INDEPENDENTLY REPLAYED")
    print("RAW GENE-COUNT CONSERVATION VERIFIED")
    print("EXPRESSION MULTIPLE TESTING VERIFIED")
    print("ORA PROBABILITIES INDEPENDENTLY RECOMPUTED")
    print("PATHWAY MULTIPLE TESTING VERIFIED")
    print("FRESH CROSS-TRANSCRIPTOMIC INTEGRATION REPRODUCED")
    print("ALL ORIGINAL SOURCES PRESERVED")
    print("NO HUMAN DATA UPLOADED TO GITHUB")
    print("READY FOR CODE 18S")
    print("============================================================")

else:

    raise RuntimeError(
        f"Unknown workflow stage: {STAGE}"
    )
