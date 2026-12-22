import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from scipy.stats import spearmanr

ROOT = Path.cwd().resolve()
SCRATCH = ROOT / "scratch"
RUN = Path(sys.argv[1]).resolve()

PB = SCRATCH / "real-synovial-pseudobulk-UmtgnP7x"
DA = SCRATCH / "real-synovial-differential-abundance-QnYVudMo"
DES = SCRATCH / "real-synovial-statistical-design-efQu5mBo"

HEAD = "d5ea58003751d3cc5bc9e145f0b1cdbd21d5f122"

ARMS = ["A1", "A2", "A3", "B1", "B2", "B3", "B4"]
PRIMARY = ["Fibroblast", "Endothelial", "Myeloid"]

METHODS = ["edgeR", "DESeq2", "limma"]

EXPECTED_VERSIONS = {
    "edgeR": "5.0.0",
    "DESeq2": "1.54.0",
    "limma": "4.0.0"
}

NG = 33538
ALPHA = .05
started = time.monotonic()
protected = {}


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(4194304), b""):
            h.update(block)
    return h.hexdigest()


def read(path):
    return json.loads(Path(path).read_text())


def write(path, value):
    path = Path(path)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(
        value, indent=2, sort_keys=True, allow_nan=False
    ) + "\n")
    tmp.replace(path)


def table(path):
    return pd.read_csv(path, sep="\t", low_memory=False)


def save(frame, name):
    frame.to_csv(
        RUN / name, sep="\t", index=False,
        na_rep="NA"
    )


def boolean(values):
    text = values.astype(str).str.lower()
    require(
        text.isin(["true", "false"]).all(),
        "Unexpected Boolean values"
    )
    return text == "true"


def git(*args):
    return subprocess.check_output(
        ["git", *args], text=True
    ).strip()


def guard():
    require(
        git("branch", "--show-current") == "main"
        and git("rev-parse", "HEAD") == HEAD
        and git("rev-parse", "origin/main") == HEAD
        and not git("status", "--porcelain"),
        "Repository state changed"
    )


def checkpoint(folder, expected):
    path = folder / "validation.json"
    obj = read(path)
    require(
        obj["status"] == expected
        and obj["published_commit"] == HEAD,
        f"Unexpected checkpoint: {folder}"
    )
    protected[path] = sha(path)
    return obj


def verified(folder, manifest, name):
    path = folder / name
    require(
        path.is_file()
        and path.resolve() == path
        and path.is_relative_to(folder)
        and sha(path) == manifest["output_checksums"][name],
        f"Protected input differs: {path}"
    )
    protected[path] = sha(path)
    return path


def bh(values, n=None):
    values = np.asarray(values, dtype=float)
    result = np.full(values.shape, np.nan)
    valid = np.flatnonzero(np.isfinite(values))

    require(
        np.all((values[valid] >= 0) & (values[valid] <= 1)),
        "Invalid p-values"
    )

    if len(valid):
        n = len(values) if n is None else n
        require(n >= len(valid), "Invalid testing family size")
        order = valid[np.argsort(values[valid], kind="stable")]
        adjusted = values[order] * n / np.arange(1, len(order)+1)
        adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
        result[order] = np.minimum(adjusted, 1)
    return result


def hits(frame, method):
    return (
        frame[f"{method}_FDR"].lt(ALPHA)
        & frame[f"{method}_log2FC"].notna()
    )


guard()

require(
    RUN.is_relative_to(SCRATCH)
    and not (RUN / "validation.json").exists(),
    "Invalid or completed output checkpoint"
)

print("\n===== 1. VERIFY ALL UPSTREAM EVIDENCE =====")

pe = checkpoint(
    PB, "real_synovial_pseudobulk_review_ready"
)

ae = checkpoint(
    DA, "real_synovial_exploratory_abundance_review_ready"
)

de = checkpoint(
    DES, "real_synovial_statistical_design_review_ready"
)

gate = read(verified(
    PB, pe, "statistical_design_gate.json"
))

old_approval = read(verified(
    DA, ae, "approval_review.json"
))

require(
    pe["eligible_expression_matrices"] == 28
    and pe["primary_expression_matrices"] == 3
    and pe["all_expression_exports_verified"]
    and pe["gene_level_count_conservation_verified"]
    and pe["raw_integer_counts_preserved"]
    and gate["raw_integer_pseudobulk_counts_constructed"]
    and not gate["differential_expression_modelling_approved"]
    and old_approval["exploratory_abundance_testing_approved"]
    and not old_approval["differential_expression_approved"],
    "Unexpected previous scientific or approval state"
)

inventory = table(verified(
    PB, pe, "expression_design_inventory.tsv"
))

genes = table(verified(
    PB, pe, "gene_inventory.tsv"
))

matched = table(verified(
    PB, pe, "matched_sample_sensitivity_memberships.tsv"
))

require(
    len(inventory) == 28
    and inventory["design_id"].is_unique
    and boolean(inventory["primary_candidate"]).sum() == 3
    and len(genes) == NG
    and genes["gene_id"].is_unique
    and not matched.duplicated(
        ["annotation", "sample_accession"]
    ).any(),
    "Unexpected expression design inventory"
)

for folder, manifest in [(PB, pe), (DA, ae), (DES, de)]:

    prior = read(verified(
        folder, manifest, "protected_input_checksums.json"
    ))

    for relative, digest in prior.items():

        path = ROOT / relative

        require(
            path.is_file()
            and path.resolve() == path
            and path.is_relative_to(SCRATCH)
            and sha(path) == digest,
            f"Historical source changed: {relative}"
        )

        protected[path] = digest

print("PASS: Raw counts and historical provenance verified.")

print("\n===== 2. VERIFY INSTALLED R ENVIRONMENT =====")

rscript = os.environ["IGA_RSCRIPT"]
r_library = Path(os.environ["IGA_R_LIB"]).resolve()

require(
    Path(rscript).is_file() and r_library.is_dir(),
    "Existing R runtime or renv library unavailable"
)

r_check = r'''
.libPaths(c(Sys.getenv("IGA_R_LIB"), .libPaths()))
cat("R\t", as.character(getRversion()), "\n", sep="")
for (p in c("edgeR", "DESeq2", "limma", "statmod")) {
    if (!requireNamespace(p, quietly=TRUE)) stop(p, " unavailable")
    cat(p, "\t", as.character(packageVersion(p)), "\n", sep="")
    cat(paste0(p, "_path"), "\t", find.package(p), "\n", sep="")
}
'''

version_output = subprocess.check_output(
    [rscript, "--vanilla", "-e", r_check],
    text=True
)

versions = dict(
    line.split("\t", 1)
    for line in version_output.strip().splitlines()
    if "\t" in line
)

print(version_output)

require(
    versions.get("R") == "4.6.0",
    "Unexpected R version"
)

for package, expected in EXPECTED_VERSIONS.items():

    require(
        versions.get(package) == expected,
        f"Unexpected {package} version: {versions.get(package)}"
    )

    require(
        Path(versions[package + "_path"]).resolve().exists(),
        f"Invalid package installation: {package}"
    )

print("PASS: Existing statistical package versions verified.")

print("\n===== 3. BUILD ALL 31 EXPRESSION JOBS =====")

jobs = []
matched_jobs = []

for record in inventory.itertuples():

    design_id = record.design_id

    counts = verified(
        PB, pe, record.matrix_path
    )

    metadata = verified(
        PB, pe, record.sample_metadata_path
    )

    design_path = verified(
        PB, pe,
        f"expression_designs/{design_id}/design_matrix.tsv"
    )

    meta = table(metadata)
    raw = table(counts)
    design_frame = table(design_path)

    sample_names = meta["sample_accession"].tolist()

    require(
        raw.columns[1:].tolist() == sample_names
        and raw["gene_id"].tolist() == genes["gene_id"].tolist()
        and design_frame["sample_accession"].tolist()
            == sample_names
        and len(sample_names) == record.sample_columns
        and set(meta["disease_group"]) == {"RA", "PsA"}
        and meta["series"].nunique() == 1
        and not boolean(meta["formal_inference_approved"]).any(),
        f"Invalid pseudobulk input: {design_id}"
    )

    numeric = raw[sample_names].to_numpy()

    require(
        np.issubdtype(numeric.dtype, np.integer)
        and np.all(numeric >= 0)
        and np.all(numeric.sum(axis=0) > 0),
        "Raw count export is not a valid integer matrix"
    )

    np.testing.assert_array_equal(
        numeric.sum(axis=0), meta["library_size"]
    )

    np.testing.assert_array_equal(
        (numeric > 0).sum(axis=0), meta["detected_genes"]
    )

    require(
        sha(counts) == record.matrix_sha256,
        "Matrix inventory checksum differs"
    )

    job = {
        "job_id": design_id,
        "source_design": design_id,
        "arm": record.arm,
        "annotation": record.annotation,
        "sample_names": sample_names,
        "counts_path": str(counts),
        "metadata_path": str(metadata),
        "primary": record.arm == "B2"
                   and record.annotation in PRIMARY,
        "fit_scope": "original_eligible_samples"
    }

    jobs.append(job)

    if record.annotation in PRIMARY:

        common = set(matched.loc[
            matched["annotation"] == record.annotation,
            "sample_accession"
        ])

        selected = [
            gsm for gsm in sample_names
            if gsm in common
        ]

        require(
            set(selected) == common,
            "Incomplete matched sample inventory"
        )

        if selected == sample_names:

            matched_id = design_id

        else:

            matched_id = design_id + "__matched"

            extra = dict(job)
            extra.update({
                "job_id": matched_id,
                "sample_names": selected,
                "primary": False,
                "fit_scope": "matched_samples"
            })

            jobs.append(extra)

        matched_jobs.append({
            "annotation": record.annotation,
            "arm": record.arm,
            "matched_job_id": matched_id,
            "samples": len(selected),
            "sample_accessions": ";".join(selected)
        })

    del raw, numeric

require(
    len(jobs) == 31
    and len(matched_jobs) == 21
    and len({j["job_id"] for j in jobs}) == 31
    and sum(j["primary"] for j in jobs) == 3
    and sum(j["fit_scope"] == "matched_samples" for j in jobs) == 3,
    "Unexpected final job inventory"
)

jobs.sort(key=lambda j: (not j["primary"], j["job_id"]))

save(pd.DataFrame([
    {**j, "sample_names": ";".join(j["sample_names"])}
    for j in jobs
]), "expression_job_inventory.tsv")

save(pd.DataFrame(matched_jobs), "matched_fit_inventory.tsv")

print("Original designs: 28")
print("Additional matched designs: 3")
print("Primary designs: 3")
print("Total designs:", len(jobs))

config = {
    "python_source_sha256": sha(Path(__file__)),
    "R_source_sha256": sha(RUN / "fit_expression.R"),
    "source_manifest_sha256": sha(PB / "validation.json"),
    "source_input_checksums": {
        str(p.relative_to(ROOT)): h
        for p, h in protected.items()
    },
    "package_versions": versions,
    "jobs": jobs,
    "analysis_type": "exploratory_secondary_analysis",
    "contrast": "RA_minus_PsA",
    "primary_arm": "B2",
    "primary_lineages": PRIMARY,
    "primary_method": "edgeR_modern_robust_QL",
    "gene_filter": "filterByExpr_per_design_shared_by_methods",
    "edgeR_normalisation": "TMM",
    "DESeq2_normalisation": "poscounts",
    "DESeq2_cooks_filtering": "default_enabled",
    "DESeq2_outlier_replacement": False,
    "DESeq2_independent_filtering": False,
    "limma_normalisation": "TMM_voom",
    "BH_family": "all_retained_genes_within_design_and_method",
    "supplementary_primary_edgeR_BH": "all_three_primary_lineages",
    "alpha": ALPHA,
    "large_effect_review_abs_log2FC": 1,
    "clinical_covariate_adjustment": False,
    "donor_independence_certified": False,
    "HC_formal_comparisons": False,
    "causal_interpretation": False
}

config_path = RUN / "configuration.json"

if config_path.exists():
    require(read(config_path) == config, "Resume configuration differs")
else:
    write(config_path, config)

config_sha = sha(config_path)

print("\n===== 4. SCOPED EXPLORATORY APPROVAL =====")

approval_path = RUN / "approval_review.json"

if approval_path.exists():

    approval = read(approval_path)

    require(
        approval["configuration_sha256"] == config_sha
        and approval["exploratory_expression_approved"],
        "Saved approval differs from current configuration"
    )

    print("PASS: Existing scoped approval reused.")

else:

    print("""
This workflow performs exploratory gene expression testing.

Approval accepts:

- Four RA and five PsA deposited patient-associated samples
  are treated as distinct biological units.
- Independent donor certification remains unavailable.
- Clinical covariates are unverified; models are unadjusted.
- B2 is the exploratory primary representation.
- Fibroblast, endothelial and myeloid are primary populations.
- All other designs are sensitivity or secondary analyses.
- Healthy controls are excluded from formal modelling.
- Library normalisation does not remove biological confounding.
- Statistical discoveries are conditional and noncausal.
- This approval does not authorise publication or redistribution.
""")

    phrase = "APPROVE EXPLORATORY RA PSA EXPRESSION"

    print("Enter exactly:")
    print(phrase)

    with open("/dev/tty", "r") as terminal:
        print("Approval: ", end="", flush=True)
        entered = terminal.readline().strip()

    if entered != phrase:
        print("STOP: Approval not granted. No expression tests performed.")
        sys.exit(2)

    write(approval_path, {
        "status": "operator_approved_conditional_exploratory_expression",
        "approval_utc": datetime.now(timezone.utc).isoformat(),
        "approval_phrase": entered,
        "configuration_sha256": config_sha,
        "exploratory_expression_approved": True,
        "published_patient_replication_assumption_accepted": True,
        "clinical_donor_independence_certified": False,
        "clinical_confounding_limitations_accepted": True,
        "publication_approved": False
    })

print("PASS: Expression-specific approval recorded.")

np.testing.assert_allclose(
    bh([.01, .04, .03, .002]),
    [.02, .04, .04, .008],
    atol=1e-12
)

np.testing.assert_allclose(
    bh([.01, np.nan, .02]),
    [.03, np.nan, .03],
    atol=1e-12,
    equal_nan=True
)

print("\n===== 5. EXECUTE COMPLETE EXPRESSION ANALYSIS =====")

all_results = {}
summaries = []
diagnostics = []
library_tables = []
omission_tables = []
omission_inventories = []

for number, job in enumerate(jobs, 1):

    job_id = job["job_id"]

    folder = RUN / "fits" / job_id
    manifest_path = folder / "validation.json"

    print("\n" + "=" * 65)
    print(f"DESIGN {number}/31: {job_id}")
    print("=" * 65)

    if manifest_path.exists():

        evidence = read(manifest_path)

        require(
            evidence["configuration_sha256"] == config_sha
            and evidence["job"] == job,
            "Completed fit configuration differs"
        )

        for name, digest in evidence["outputs"].items():
            require(
                sha(folder / name) == digest,
                f"Completed fit artifact changed: {job_id}/{name}"
            )

        print("PASS: Completed fit reused.")

    else:

        # Keep failed attempts separate rather than
        # deleting them or silently overwriting evidence.

        if folder.exists():

            archive = RUN / "failed_attempts"
            archive.mkdir(exist_ok=True)

            target = archive / (
                job_id + "_" + str(time.time_ns())
            )

            shutil.move(str(folder), str(target))

        folder.mkdir(parents=True)

        command = [
            rscript, "--vanilla",
            str(RUN / "fit_expression.R"),
            job["counts_path"],
            job["metadata_path"],
            str(folder),
            ";".join(job["sample_names"]),
            "primary" if job["primary"] else "secondary"
        ]

        with (folder / "fit.log").open("w") as log:

            process = subprocess.Popen(
                command,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                bufsize=1
            )

            for line in process.stdout:
                log.write(line)
                log.flush()
                print(line, end="", flush=True)

            status = process.wait()

        require(
            status == 0,
            f"R modelling failed: {job_id}; see {folder/'fit.log'}"
        )

    result = table(folder / "all_gene_results.tsv.gz")
    qc = table(folder / "library_normalisation_QC.tsv")
    diag = table(folder / "fit_diagnostics.tsv")

    require(
        len(result) == NG
        and result["gene_id"].tolist() == genes["gene_id"].tolist()
        and len(diag) == 1
        and qc["sample_accession"].tolist() == job["sample_names"],
        f"Saved fit identity differs: {job_id}"
    )

    keep = boolean(result["retained_by_common_filter"])

    require(
        keep.sum() == int(diag["retained_genes"].iloc[0])
        and keep.sum() >= 50,
        "Invalid common filtering inventory"
    )

    for method in METHODS:

        p = result[f"{method}_pvalue"].to_numpy(dtype=float)
        q = result[f"{method}_FDR"].to_numpy(dtype=float)

        require(
            np.isnan(p[~keep]).all()
            and np.isnan(q[~keep]).all(),
            "Filtered genes incorrectly assigned statistical tests"
        )

        expected = bh(p[keep])

        np.testing.assert_allclose(
            q[keep], expected,
            rtol=1e-10, atol=1e-13,
            equal_nan=True
        )

        if method in ["edgeR", "limma"]:
            require(
                np.isfinite(p[keep]).all(),
                "Unexpected missing primary or voom p-values"
            )

    edge_hit = hits(result, "edgeR")

    d_hit = hits(result, "DESeq2")

    l_hit = hits(result, "limma")

    e_fc = result["edgeR_log2FC"]

    d_fc = result["DESeq2_log2FC"]

    l_fc = result["limma_log2FC"]

    same_ed = (
        e_fc.notna() & d_fc.notna()
        & (np.sign(e_fc) == np.sign(d_fc))
    )

    same_el = (
        e_fc.notna() & l_fc.notna()
        & (np.sign(e_fc) == np.sign(l_fc))
    )

    result["edgeR_supported_by_DESeq2"] = (
        edge_hit & d_hit & same_ed
    )

    result["edgeR_supported_by_limma"] = (
        edge_hit & l_hit & same_el
    )

    result["edgeR_supported_by_either_method"] = (
        result["edgeR_supported_by_DESeq2"]
        | result["edgeR_supported_by_limma"]
    )

    result["all_three_methods_FDR_same_direction"] = (
        edge_hit & d_hit & l_hit & same_ed & same_el
    )

    result["edgeR_FDR_and_large_observed_effect"] = (
        edge_hit & e_fc.abs().ge(1)
    )

    result["edgeR_rank_for_enrichment"] = (
        result["edgeR_signed_rank_statistic"]
    )

    if job["primary"]:

        omitted = table(folder / "omission_effects.tsv.gz")

        om_inventory = table(folder / "omission_inventory.tsv")

        require(
            len(om_inventory) == len(job["sample_names"])
            and set(om_inventory["omitted_sample"])
                == set(job["sample_names"])
            and not omitted.duplicated(
                ["gene_id", "omitted_sample"]
            ).any(),
            "Incomplete primary sample-omission analysis"
        )

        om_summary = omitted.groupby(
            "gene_id", as_index=False
        ).agg(
            omission_fits_gene_retained=("omitted_sample", "size"),
            omission_same_direction_count=("direction_preserved", "sum"),
            maximum_omission_log2FC_change=(
                "absolute_log2FC_change", "max"
            ),
            omission_minimum_log2FC=("omitted_log2FC", "min"),
            omission_maximum_log2FC=("omitted_log2FC", "max")
        )

        result = result.merge(
            om_summary,
            on="gene_id",
            how="left",
            validate="one_to_one",
            sort=False
        )

        result["all_omissions_retained_and_same_direction"] = (
            result["omission_fits_gene_retained"].eq(len(job["sample_names"]))
            & result["omission_same_direction_count"].eq(len(job["sample_names"]))
        )

        omitted.insert(0, "job_id", job_id)
        om_inventory.insert(0, "job_id", job_id)

        omission_tables.append(omitted)
        omission_inventories.append(om_inventory)

    annotated = result.merge(
        genes[["gene_id", "gene_symbol"]],
        on="gene_id",
        how="left",
        validate="one_to_one",
        sort=False
    )

    require(
        annotated["gene_id"].tolist() == genes["gene_id"].tolist(),
        "Gene annotation merge changed order"
    )

    # Deterministic ordering and full gene inventory.

    annotated.to_csv(
        folder / "integrated_gene_results.tsv.gz",
        sep="\t",
        index=False,
        na_rep="NA",
        compression={
            "method": "gzip",
            "compresslevel": 4,
            "mtime": 0
        }
    )

    if not manifest_path.exists():

        write(manifest_path, {
            "status": "expression_fit_verified",
            "configuration_sha256": config_sha,
            "job": job,
            "original_genes": NG,
            "retained_genes": int(keep.sum()),
            "method_specific_fits": 3,
            "outputs": {
                p.name: sha(p)
                for p in sorted(folder.iterdir())
                if p.is_file() and p.name != "validation.json"
            }
        })

    else:

        # The integrated table is deterministically rebuilt
        # from verified R outputs on resume.

        evidence = read(manifest_path)

        for name, digest in evidence["outputs"].items():

            require(
                sha(folder / name) == digest,
                f"Rebuilt fit artifact differs: {job_id}/{name}"
            )

    summary = {
        "job_id": job_id,
        "source_design": job["source_design"],
        "annotation": job["annotation"],
        "arm": job["arm"],
        "primary": job["primary"],
        "fit_scope": job["fit_scope"],
        "samples": len(job["sample_names"]),
        "retained_genes": int(keep.sum()),
        "edgeR_FDR_below_0_05": int(edge_hit.sum()),
        "edgeR_higher_in_RA": int((edge_hit & e_fc.gt(0)).sum()),
        "edgeR_higher_in_PsA": int((edge_hit & e_fc.lt(0)).sum()),
        "DESeq2_FDR_below_0_05": int(d_hit.sum()),
        "limma_FDR_below_0_05": int(l_hit.sum()),
        "edgeR_supported_by_either_method": int(
            annotated["edgeR_supported_by_either_method"].sum()
        ),
        "all_three_methods_FDR_same_direction": int(
            annotated["all_three_methods_FDR_same_direction"].sum()
        ),
        "edgeR_FDR_and_large_observed_effect": int(
            annotated["edgeR_FDR_and_large_observed_effect"].sum()
        ),
        "DESeq2_missing_retained_pvalues": int(
            (keep & annotated["DESeq2_pvalue"].isna()).sum()
        )
    }

    summaries.append(summary)

    qc.insert(0, "job_id", job_id)
    diag.insert(0, "job_id", job_id)

    library_tables.append(qc)
    diagnostics.append(diag)

    # Keep only fields needed for cross-fit comparison.
    all_results[job_id] = annotated[[
        "gene_id", "gene_symbol", "retained_by_common_filter",
        "edgeR_log2FC", "edgeR_pvalue", "edgeR_FDR",
        "DESeq2_log2FC", "DESeq2_pvalue", "DESeq2_FDR",
        "limma_log2FC", "limma_pvalue", "limma_FDR",
        "all_three_methods_FDR_same_direction"
    ]].copy()

    print(json.dumps(summary, indent=2))
    print("PASS: Fit, gene inventory and FDR verified.")

summary = pd.DataFrame(summaries)
diag = pd.concat(diagnostics, ignore_index=True)
library_qc = pd.concat(library_tables, ignore_index=True)

require(
    len(summary) == 31
    and len(diag) == 31
    and summary["primary"].sum() == 3,
    "Incomplete statistical job inventory"
)

save(summary, "all_expression_fit_summary.tsv")
save(diag, "all_fit_diagnostics.tsv")
save(library_qc, "all_library_normalisation_QC.tsv")

omission_inventory = pd.concat(
    omission_inventories, ignore_index=True
)

require(
    len(omission_inventory) == 26,
    "Incomplete primary omission fit inventory"
)

save(omission_inventory, "primary_omission_fit_inventory.tsv")

pd.concat(
    omission_tables, ignore_index=True
).to_csv(
    RUN / "primary_all_omission_effects.tsv.gz",
    sep="\t", index=False, na_rep="NA",
    compression={"method": "gzip", "mtime": 0}
)

print("\n===== 6. PRIMARY GENE-TESTING FAMILY AUDIT =====")

primary_frames = []

for lineage in PRIMARY:

    name = f"B2__{lineage}"

    frame = table(
        RUN / "fits" / name / "integrated_gene_results.tsv.gz"
    )

    frame.insert(0, "annotation", lineage)
    frame.insert(0, "job_id", name)

    primary_frames.append(frame)

primary = pd.concat(primary_frames, ignore_index=True)

retained = boolean(primary["retained_by_common_filter"])

primary["edgeR_FDR_pooled_three_primary_lineages"] = np.nan

primary.loc[
    retained,
    "edgeR_FDR_pooled_three_primary_lineages"
] = bh(
    primary.loc[retained, "edgeR_pvalue"].to_numpy()
)

primary["edgeR_pooled_primary_FDR_below_0_05"] = (
    primary["edgeR_FDR_pooled_three_primary_lineages"].lt(ALPHA)
)

require(
    len(primary) == 3 * NG,
    "Primary complete gene inventory differs"
)

primary.to_csv(
    RUN / "primary_all_gene_results.tsv.gz",
    sep="\t", index=False, na_rep="NA",
    compression={"method": "gzip", "mtime": 0}
)

save(
    primary[
        primary["edgeR_FDR"].lt(ALPHA)
    ].sort_values(
        ["annotation", "edgeR_FDR", "edgeR_pvalue"]
    ),
    "primary_edgeR_discoveries.tsv"
)

save(
    primary[
        primary["all_three_methods_FDR_same_direction"].eq(True)
    ],
    "primary_three_method_consensus.tsv"
)

save(
    primary[
        primary["edgeR_pooled_primary_FDR_below_0_05"]
    ],
    "primary_pooled_family_discoveries.tsv"
)

print("\n===== 7. METHOD CONCORDANCE =====")

method_rows = []

for job_id, frame in all_results.items():

    for method_a, method_b in [
        ("edgeR", "DESeq2"),
        ("edgeR", "limma"),
        ("DESeq2", "limma")
    ]:

        a = frame[f"{method_a}_log2FC"]
        b = frame[f"{method_b}_log2FC"]

        comparable = (
            np.isfinite(a) & np.isfinite(b)
            & frame[f"{method_a}_pvalue"].notna()
            & frame[f"{method_b}_pvalue"].notna()
        )

        hit_a = hits(frame, method_a)
        hit_b = hits(frame, method_b)

        overlap = hit_a & hit_b

        rho = (
            spearmanr(a[comparable], b[comparable]).statistic
            if comparable.sum() >= 3
            else np.nan
        )

        method_rows.append({
            "job_id": job_id,
            "method_A": method_a,
            "method_B": method_b,
            "comparable_tested_genes": int(comparable.sum()),
            "log2FC_spearman": rho,
            "direction_agreement_fraction": (
                float((np.sign(a[comparable]) ==
                       np.sign(b[comparable])).mean())
                if comparable.any() else np.nan
            ),
            "method_A_discoveries": int(hit_a.sum()),
            "method_B_discoveries": int(hit_b.sum()),
            "shared_discoveries": int(overlap.sum()),
            "shared_same_direction_discoveries": int(
                (overlap & (np.sign(a) == np.sign(b))).sum()
            ),
            "independent_validation": False
        })

method_comparison = pd.DataFrame(method_rows)

require(
    len(method_comparison) == 93,
    "Incomplete method comparison inventory"
)

save(method_comparison, "method_concordance.tsv")

print("\n===== 8. MATCHED-SAMPLE ANNOTATION SENSITIVITY =====")

matched_map = {
    (r["annotation"], r["arm"]): r["matched_job_id"]
    for r in matched_jobs
}

cross_arm_rows = []
gene_robustness = []

for lineage in PRIMARY:

    reference_id = matched_map[(lineage, "B2")]

    reference = all_results[reference_id].set_index("gene_id")

    reference_fc = reference["edgeR_log2FC"]

    reference_hit = reference["edgeR_FDR"].lt(ALPHA)

    support = pd.DataFrame(index=reference.index)

    support["gene_symbol"] = reference["gene_symbol"]

    support["annotation"] = lineage

    support["B2_edgeR_log2FC"] = reference_fc

    support["B2_edgeR_FDR"] = reference["edgeR_FDR"]

    support["arms_tested"] = 0

    support["arms_same_direction_as_B2"] = 0

    support["arms_FDR_same_direction_as_B2"] = 0

    for arm in ARMS:

        job_id = matched_map[(lineage, arm)]

        alt = all_results[job_id].set_index(
            "gene_id"
        ).loc[reference.index]

        alt_fc = alt["edgeR_log2FC"]

        comparable = (
            reference["edgeR_pvalue"].notna()
            & alt["edgeR_pvalue"].notna()
        )

        same = (
            comparable
            & (np.sign(reference_fc) == np.sign(alt_fc))
        )

        significant_same = (
            same & alt["edgeR_FDR"].lt(ALPHA)
        )

        support[f"{arm}_log2FC"] = alt_fc

        support[f"{arm}_FDR"] = alt["edgeR_FDR"]

        support["arms_tested"] += comparable.astype(int)

        support["arms_same_direction_as_B2"] += same.astype(int)

        support["arms_FDR_same_direction_as_B2"] += (
            significant_same.astype(int)
        )

        if arm != "B2":

            shared = (
                reference_hit
                & alt["edgeR_FDR"].lt(ALPHA)
            )

            rho = (
                spearmanr(
                    reference_fc[comparable],
                    alt_fc[comparable]
                ).statistic
                if comparable.sum() >= 3 else np.nan
            )

            cross_arm_rows.append({
                "annotation": lineage,
                "reference_job": reference_id,
                "alternative_arm": arm,
                "alternative_job": job_id,
                "common_tested_genes": int(comparable.sum()),
                "log2FC_spearman": rho,
                "same_direction_fraction": (
                    float(same.sum()/comparable.sum())
                    if comparable.any() else np.nan
                ),
                "reference_FDR_discoveries": int(reference_hit.sum()),
                "alternative_FDR_discoveries": int(
                    alt["edgeR_FDR"].lt(ALPHA).sum()
                ),
                "shared_FDR_discoveries": int(shared.sum()),
                "shared_same_direction_discoveries": int(
                    (shared & same).sum()
                )
            })

    support["all_seven_arms_tested_same_direction"] = (
        support["arms_tested"].eq(7)
        & support["arms_same_direction_as_B2"].eq(7)
    )

    support["all_seven_arms_FDR_same_direction"] = (
        support["arms_FDR_same_direction_as_B2"].eq(7)
    )

    gene_robustness.append(support.reset_index())

cross_arm = pd.DataFrame(cross_arm_rows)

robust_genes = pd.concat(
    gene_robustness, ignore_index=True
)

require(
    len(cross_arm) == 18
    and len(robust_genes) == 3 * NG,
    "Incomplete matched-sample sensitivity results"
)

save(cross_arm, "matched_cross_arm_concordance.tsv")

robust_genes.to_csv(
    RUN / "primary_gene_annotation_robustness.tsv.gz",
    sep="\t", index=False, na_rep="NA",
    compression={"method": "gzip", "mtime": 0}
)

save(
    robust_genes[
        robust_genes["B2_edgeR_FDR"].lt(ALPHA)
        & robust_genes["all_seven_arms_tested_same_direction"]
    ],
    "annotation_direction_robust_candidates.tsv"
)

save(
    robust_genes[
        robust_genes["all_seven_arms_FDR_same_direction"]
    ],
    "annotation_FDR_robust_candidates.tsv"
)

# Isolate the effect of removing the additional RA sample
# from A1, B1 and B4 myeloid designs.

sample_set_rows = []

for job in jobs:

    if job["fit_scope"] != "matched_samples":
        continue

    a = all_results[job["source_design"]].set_index("gene_id")
    b = all_results[job["job_id"]].set_index("gene_id")

    common = (
        a["edgeR_pvalue"].notna()
        & b["edgeR_pvalue"].notna()
    )

    shared = (
        a["edgeR_FDR"].lt(ALPHA)
        & b["edgeR_FDR"].lt(ALPHA)
    )

    sample_set_rows.append({
        "source_design": job["source_design"],
        "matched_design": job["job_id"],
        "common_tested_genes": int(common.sum()),
        "log2FC_spearman": spearmanr(
            a.loc[common, "edgeR_log2FC"],
            b.loc[common, "edgeR_log2FC"]
        ).statistic,
        "full_sample_FDR_discoveries": int(a["edgeR_FDR"].lt(ALPHA).sum()),
        "matched_sample_FDR_discoveries": int(b["edgeR_FDR"].lt(ALPHA).sum()),
        "shared_FDR_discoveries": int(shared.sum())
    })

save(
    pd.DataFrame(sample_set_rows),
    "myeloid_sample_set_sensitivity.tsv"
)

print("\n===== 9. GENERATE STATISTICAL FIGURES =====")

for lineage in PRIMARY:

    name = f"B2__{lineage}"

    frame = primary[
        primary["annotation"] == lineage
    ].copy()

    tested = frame["edgeR_pvalue"].notna()

    frame = frame[tested].copy()

    sig = frame["edgeR_FDR"].lt(ALPHA)

    large = sig & frame["edgeR_log2FC"].abs().ge(1)

    # Volcano plot.

    fig, ax = plt.subplots(figsize=(10, 7))

    y = -np.log10(
        np.maximum(
            frame["edgeR_pvalue"].to_numpy(),
            np.finfo(float).tiny
        )
    )

    x = frame["edgeR_log2FC"].to_numpy()

    ax.scatter(
        x[~sig], y[~sig],
        s=7, alpha=.35, color="grey",
        rasterized=True
    )

    ax.scatter(
        x[sig & ~large], y[sig & ~large],
        s=10, alpha=.6, color="#477aa3",
        label="FDR < 0.05"
    )

    ax.scatter(
        x[large], y[large],
        s=12, alpha=.75, color="#b84d43",
        label="FDR < 0.05 and |log2FC| ≥ 1"
    )

    ax.axvline(-1, color="grey", linestyle="--")
    ax.axvline(1, color="grey", linestyle="--")

    for row in frame.nsmallest(8, "edgeR_pvalue").itertuples():

        label = (
            row.gene_symbol
            if pd.notna(row.gene_symbol)
            else row.gene_id
        )

        ax.annotate(
            label,
            (
                row.edgeR_log2FC,
                -np.log10(max(
                    row.edgeR_pvalue,
                    np.finfo(float).tiny
                ))
            ),
            fontsize=7
        )

    ax.set_xlabel("log2 fold change: RA minus PsA")
    ax.set_ylabel("-log10 nominal p-value")
    ax.set_title(f"B2 {lineage}: edgeR exploratory volcano")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(RUN/"figures"/f"{name}_volcano.png", dpi=200)
    plt.close(fig)

    # MA plot.

    fig, ax = plt.subplots(figsize=(10, 7))

    ax.scatter(
        frame.loc[~sig, "edgeR_logCPM"],
        frame.loc[~sig, "edgeR_log2FC"],
        s=7, alpha=.35, color="grey"
    )

    ax.scatter(
        frame.loc[sig, "edgeR_logCPM"],
        frame.loc[sig, "edgeR_log2FC"],
        s=10, alpha=.75, color="#b84d43"
    )

    ax.axhline(0, linestyle="--", color="black")
    ax.set_xlabel("Mean log2 counts per million")
    ax.set_ylabel("RA minus PsA log2 fold change")
    ax.set_title(f"B2 {lineage}: edgeR MA plot")
    fig.tight_layout()
    fig.savefig(RUN/"figures"/f"{name}_MA.png", dpi=200)
    plt.close(fig)

    # Sample PCA based on 500 variable logCPM genes.

    qc = library_qc[library_qc["job_id"] == name]

    fig, ax = plt.subplots(figsize=(9, 7))

    for disease, part in qc.groupby("disease_group"):

        ax.scatter(
            part["PC1"], part["PC2"],
            s=65, label=disease
        )

        for row in part.itertuples():
            ax.annotate(
                row.sample_accession,
                (row.PC1, row.PC2),
                fontsize=7,
                xytext=(3, 3),
                textcoords="offset points"
            )

    ax.set_xlabel(
        f"PC1 ({100*qc['PC1_variance_fraction'].iloc[0]:.1f}%)"
    )

    ax.set_ylabel(
        f"PC2 ({100*qc['PC2_variance_fraction'].iloc[0]:.1f}%)"
    )

    ax.set_title(f"B2 {lineage}: pseudobulk sample PCA")
    ax.legend()
    fig.tight_layout()
    fig.savefig(RUN/"figures"/f"{name}_PCA.png", dpi=200)
    plt.close(fig)

    # Heatmap: top 30 genes by nominal edgeR p-value.
    # This is a descriptive ranked-gene figure, not
    # a claim that all displayed genes are significant.

    heat = table(
        RUN/"fits"/name/"top30_logCPM.tsv"
    ).set_index("gene_id")

    sample_order = qc.sort_values([
        "disease_group", "sample_accession"
    ])["sample_accession"].tolist()

    heat = heat[sample_order]

    values = heat.to_numpy(dtype=float)

    std = values.std(axis=1, ddof=0)

    z = np.divide(
        values-values.mean(axis=1, keepdims=True),
        std[:, None],
        out=np.zeros_like(values),
        where=std[:, None] > 0
    )

    symbol_map = genes.set_index("gene_id")["gene_symbol"]

    labels = [
        str(symbol_map.get(g, g))
        if pd.notna(symbol_map.get(g, g))
        else g
        for g in heat.index
    ]

    fig, ax = plt.subplots(figsize=(10, 12))

    image = ax.imshow(
        z,
        aspect="auto",
        cmap="RdBu_r",
        vmin=-2.5,
        vmax=2.5
    )

    ax.set_xticks(
        range(len(sample_order)),
        sample_order,
        rotation=90,
        fontsize=8
    )

    ax.set_yticks(
        range(len(labels)),
        labels,
        fontsize=8
    )

    ax.set_title(
        f"B2 {lineage}: top-ranked expression genes"
    )

    fig.colorbar(
        image, ax=ax,
        label="Within-gene standardised logCPM"
    )

    fig.tight_layout()
    fig.savefig(RUN/"figures"/f"{name}_heatmap.png", dpi=200)
    plt.close(fig)

    # Method-specific effect comparison.

    fig, axes = plt.subplots(1, 2, figsize=(12, 6))

    for ax, method in zip(axes, ["DESeq2", "limma"]):

        valid = (
            frame["edgeR_log2FC"].notna()
            & frame[f"{method}_log2FC"].notna()
            & frame[f"{method}_pvalue"].notna()
        )

        a = frame.loc[valid, "edgeR_log2FC"]
        b = frame.loc[valid, f"{method}_log2FC"]

        ax.scatter(a, b, s=7, alpha=.25)

        lim = max(1, float(np.abs(np.r_[a, b]).max()))

        ax.plot([-lim, lim], [-lim, lim], "--", color="grey")
        ax.set_xlabel("edgeR log2FC")
        ax.set_ylabel(f"{method} log2FC")
        ax.set_title(method)

    fig.suptitle(f"B2 {lineage}: method concordance")
    fig.tight_layout()
    fig.savefig(RUN/"figures"/f"{name}_method_concordance.png", dpi=200)
    plt.close(fig)


# Cohort-wide discovery inventory.

original_summary = summary[
    summary["fit_scope"] == "original_eligible_samples"
]

fig, ax = plt.subplots(figsize=(12, 13))

position = np.arange(len(original_summary))

for j, method in enumerate(METHODS):

    ax.barh(
        position+(j-1)*.23,
        original_summary[f"{method}_FDR_below_0_05"],
        height=.22,
        label=method
    )

ax.set_yticks(
    position,
    original_summary["job_id"],
    fontsize=8
)

ax.invert_yaxis()
ax.set_xlabel("Genes with within-fit BH FDR < 0.05")
ax.set_title("Discovery sensitivity across expression designs")
ax.legend()

fig.tight_layout()
fig.savefig(RUN/"figures"/"all_design_discoveries.png", dpi=200)
plt.close(fig)

# Primary matched-sample annotation concordance.

fig, ax = plt.subplots(figsize=(10, 5))

matrix = cross_arm.pivot(
    index="annotation",
    columns="alternative_arm",
    values="log2FC_spearman"
).reindex(index=PRIMARY)

image = ax.imshow(
    matrix.to_numpy(),
    cmap="RdBu_r",
    vmin=-1, vmax=1,
    aspect="auto"
)

ax.set_xticks(range(len(matrix.columns)), matrix.columns)
ax.set_yticks(range(len(matrix.index)), matrix.index)

for i in range(len(matrix.index)):
    for j in range(len(matrix.columns)):
        ax.text(
            j, i, f"{matrix.iloc[i,j]:.2f}",
            ha="center", va="center"
        )

fig.colorbar(image, ax=ax, label="Spearman correlation")
ax.set_title("Matched-sample edgeR effect concordance against B2")
fig.tight_layout()
fig.savefig(RUN/"figures"/"matched_annotation_concordance.png", dpi=200)
plt.close(fig)

print("\n===== 10. PREPARE PATHWAY-ANALYSIS INPUTS =====")

rank_dir = RUN / "pathway_rankings"
rank_dir.mkdir(exist_ok=True)

rank_inventory = []

for job in jobs:

    job_id = job["job_id"]

    frame = table(
        RUN/"fits"/job_id/"integrated_gene_results.tsv.gz"
    )

    valid = frame[
        np.isfinite(frame["edgeR_rank_for_enrichment"])
    ].copy()

    valid = valid.sort_values(
        ["edgeR_rank_for_enrichment", "gene_id"],
        ascending=[False, True]
    )

    require(
        valid["gene_id"].is_unique,
        "Duplicate enrichment ranking identifiers"
    )

    filename = f"{job_id}.tsv"

    valid[[
        "gene_id",
        "gene_symbol",
        "edgeR_rank_for_enrichment",
        "edgeR_log2FC",
        "edgeR_pvalue",
        "edgeR_FDR"
    ]].to_csv(
        rank_dir/filename,
        sep="\t",
        index=False,
        na_rep="NA"
    )

    rank_inventory.append({
        "job_id": job_id,
        "ranked_genes": len(valid),
        "ranking_statistic": "sign_log2FC_times_sqrt_QLF",
        "positive_direction": "RA",
        "negative_direction": "PsA",
        "ranking_path": str(
            (rank_dir/filename).relative_to(RUN)
        ),
        "pathway_enrichment_performed": False
    })

save(
    pd.DataFrame(rank_inventory),
    "pathway_ranking_inventory.tsv"
)

print("\n===== 11. FINAL PRIMARY STATISTICAL SUMMARY =====")

primary_summary = summary[
    summary["primary"]
].copy()

pooled_counts = primary.groupby(
    "annotation"
)["edgeR_pooled_primary_FDR_below_0_05"].sum()

primary_summary["pooled_primary_family_discoveries"] = (
    primary_summary["annotation"].map(pooled_counts)
)

robust_counts = robust_genes[
    robust_genes["all_seven_arms_FDR_same_direction"]
].groupby("annotation").size()

primary_summary["all_seven_arms_FDR_same_direction"] = (
    primary_summary["annotation"].map(
        robust_counts
    ).fillna(0).astype(int)
)

omission_stable = primary[
    primary["edgeR_FDR"].lt(ALPHA)
    & primary["all_omissions_retained_and_same_direction"].eq(True)
].groupby("annotation").size()

primary_summary["edgeR_discoveries_stable_across_all_omissions"] = (
    primary_summary["annotation"].map(
        omission_stable
    ).fillna(0).astype(int)
)

save(primary_summary, "primary_expression_summary.tsv")

print(primary_summary[[
    "annotation",
    "samples",
    "retained_genes",
    "edgeR_FDR_below_0_05",
    "DESeq2_FDR_below_0_05",
    "limma_FDR_below_0_05",
    "all_three_methods_FDR_same_direction",
    "pooled_primary_family_discoveries",
    "all_seven_arms_FDR_same_direction",
    "edgeR_discoveries_stable_across_all_omissions"
]].to_string(index=False))

print("\n===== 12. FINAL RESEARCH INTEGRITY =====")

require(
    len(list((RUN/"figures").glob("*.png"))) == 17
    and len(rank_inventory) == 31
    and len(omission_inventory) == 26,
    "Incomplete final output inventory"
)

for path, digest in protected.items():
    require(
        sha(path) == digest,
        f"Protected input changed: {path}"
    )

for job in jobs:

    folder = RUN / "fits" / job["job_id"]

    evidence = read(folder/"validation.json")

    require(
        evidence["configuration_sha256"] == config_sha,
        "Completed fit provenance differs"
    )

    for name, digest in evidence["outputs"].items():
        require(
            sha(folder/name) == digest,
            f"Final fit output differs: {folder/name}"
        )

guard()

write(
    RUN/"protected_input_checksums.json",
    {
        str(path.relative_to(ROOT)): digest
        for path, digest in protected.items()
    }
)

write(
    RUN/"statistical_design_gate.json",
    {
        "status": "conditional_exploratory_expression_completed",
        "exploratory_expression_approval_recorded": True,
        "documentary_patient_assumption_accepted": True,
        "clinical_donor_independence_certified": False,
        "clinical_covariate_adjustment_performed": False,
        "confirmatory_inference_approved": False,
        "HC_formal_comparisons_performed": False,
        "pathway_rankings_prepared": True,
        "pathway_enrichment_performed": False,
        "publication_approved": False
    }
)

report = {
    "status": "real_synovial_exploratory_expression_review_ready",
    "audit_utc": datetime.now(timezone.utc).isoformat(),
    "published_commit": HEAD,
    "milestone": 5,

    "original_expression_designs": 28,
    "additional_matched_sample_designs": 3,
    "total_expression_designs": len(summary),
    "method_specific_analyses": len(summary)*3,
    "primary_omission_edgeR_fits": len(omission_inventory),

    "original_gene_features": NG,
    "complete_design_gene_records": len(summary)*NG,
    "primary_complete_gene_records": len(primary),

    "total_edgeR_tested_gene_design_records": int(
        summary["retained_genes"].sum()
    ),

    "primary_edgeR_FDR_discoveries": int(
        primary["edgeR_FDR"].lt(ALPHA).sum()
    ),

    "primary_pooled_family_FDR_discoveries": int(
        primary["edgeR_pooled_primary_FDR_below_0_05"].sum()
    ),

    "primary_three_method_consensus_gene_records": int(
        primary["all_three_methods_FDR_same_direction"].eq(True).sum()
    ),

    "primary_annotation_FDR_robust_gene_records": int(
        robust_genes["all_seven_arms_FDR_same_direction"].sum()
    ),

    "primary_edgeR_omission_direction_stable_discoveries": int(
        primary_summary[
            "edgeR_discoveries_stable_across_all_omissions"
        ].sum()
    ),

    "method_concordance_records": len(method_comparison),
    "matched_annotation_comparison_records": len(cross_arm),
    "myeloid_sample_set_comparison_records": len(sample_set_rows),
    "pathway_rankings_generated": len(rank_inventory),
    "scientific_figures_generated": 17,

    "common_gene_filter_used_within_each_design": True,
    "DESeq2_outlier_replacement_disabled": True,
    "DESeq2_default_cooks_filter_preserved": True,
    "method_specific_BH_independently_verified": True,
    "raw_count_exports_preserved": True,

    "exploratory_expression_approval_recorded": True,
    "clinical_donor_independence_certified": False,
    "clinical_adjustment_performed": False,
    "independent_validation_performed": False,
    "confirmatory_inference_performed": False,
    "causal_claims_made": False,
    "HC_formal_comparisons_performed": False,
    "pathway_enrichment_performed": False,

    "protected_input_files": len(protected),
    "repository_unchanged": True,
    "human_data_uploaded_to_github": False,
    "git_commit_performed": False,
    "github_push_performed": False,

    "elapsed_seconds": round(time.monotonic()-started, 3),

    "output_checksums": {
        str(p.relative_to(RUN)): sha(p)
        for p in sorted(RUN.rglob("*"))
        if p.is_file()
        and p != RUN/"validation.json"
        and p.name != "execution.log"
        and "matplotlib_cache" not in p.relative_to(RUN).parts
        and "failed_attempts" not in p.relative_to(RUN).parts
    }
}

write(RUN/"validation.json", report)

print("\n===== FINAL DIFFERENTIAL EXPRESSION SUMMARY =====")

print(json.dumps({
    k: v for k, v in report.items()
    if k != "output_checksums"
}, indent=2))

print("\nCheckpoint:", RUN)
print("============================================================")
print("COMPLETE CODE 18O PASSED")
print("ALL 31 EXPRESSION DESIGNS COMPLETED")
print("ALL 93 MAIN METHOD-SPECIFIC FITS COMPLETED")
print("ALL 26 PRIMARY SAMPLE-OMISSION FITS COMPLETED")
print("GENE FILTERING AND MULTIPLE TESTING VERIFIED")
print("MATCHED-SAMPLE ANNOTATION SENSITIVITY COMPLETED")
print("PATHWAY RANKINGS READY FOR CODE 18P")
print("NO CONFIRMATORY OR CAUSAL CLAIMS")
print("NO HUMAN DATA UPLOADED TO GITHUB")
print("============================================================")

