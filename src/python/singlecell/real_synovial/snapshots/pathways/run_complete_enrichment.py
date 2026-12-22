import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import time

from pathlib import Path
from datetime import datetime, timezone

import numpy as np
import pandas as pd

from scipy.stats import hypergeom, spearmanr

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


ROOT = Path.cwd().resolve()
SCRATCH = ROOT / "scratch"
RUN = Path(sys.argv[1]).resolve()

DE = SCRATCH / "real-synovial-differential-expression-juL9l5cR"
PB = SCRATCH / "real-synovial-pseudobulk-UmtgnP7x"

FGSEA_ENV = SCRATCH / "gse89408-gsea.hHNyJR/fgsea-env"

HEAD = "d5ea58003751d3cc5bc9e145f0b1cdbd21d5f122"

DATABASES = ["GO_BP", "Reactome"]

ARMS = ["A1", "A2", "A3", "B1", "B2", "B3", "B4"]

PRIMARY = ["Fibroblast", "Endothelial", "Myeloid"]

NG = 33538
MIN_SIZE = 10
MAX_SIZE = 500
ALPHA = .05
BASE_SEED = 188000

started = time.monotonic()
protected = {}


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def sha(path):
    h = hashlib.sha256()

    with Path(path).open("rb") as stream:
        for block in iter(
            lambda: stream.read(4194304), b""
        ):
            h.update(block)

    return h.hexdigest()


def read(path):
    return json.loads(Path(path).read_text())


def write(path, value):

    path = Path(path)

    tmp = path.with_suffix(path.suffix + ".tmp")

    tmp.write_text(
        json.dumps(
            value,
            indent=2,
            sort_keys=True,
            allow_nan=False
        ) + "\n"
    )

    tmp.replace(path)


def table(path, **kwargs):
    return pd.read_csv(
        path,
        sep="\t",
        low_memory=False,
        **kwargs
    )


def save(frame, path):

    path = Path(path)

    if not path.is_absolute():
        path = RUN / path

    compression = (
        {"method": "gzip", "mtime": 0}
        if path.name.endswith(".gz")
        else None
    )

    frame.to_csv(
        path,
        sep="\t",
        index=False,
        na_rep="NA",
        compression=compression
    )


def git(*args):
    return subprocess.check_output(
        ["git", *args],
        text=True
    ).strip()


def guard():
    require(
        git("branch", "--show-current") == "main"
        and git("rev-parse", "HEAD") == HEAD
        and git("rev-parse", "origin/main") == HEAD
        and not git("status", "--porcelain"),
        "Repository state changed"
    )


def protect(path):

    path = Path(path)

    require(
        path.is_file()
        and path.resolve() == path
        and path.is_relative_to(SCRATCH),
        f"Invalid protected source: {path}"
    )

    protected[path] = sha(path)

    return path


def checkpoint(folder, expected):

    path = protect(folder / "validation.json")
    report = read(path)

    require(
        report["status"] == expected
        and report["published_commit"] == HEAD,
        f"Unexpected source checkpoint: {folder}"
    )

    return report


def verified(folder, report, name):

    path = protect(folder / name)

    require(
        path.is_relative_to(folder)
        and protected[path]
            == report["output_checksums"][name],
        f"Source fingerprint differs: {path}"
    )

    return path


def bh(values):

    p = np.asarray(values, dtype=float)
    result = np.full(p.shape, np.nan)

    require(
        np.all(np.isnan(p) | np.isfinite(p)),
        "Infinite p-value encountered"
    )

    valid = np.flatnonzero(np.isfinite(p))

    require(
        np.all((p[valid] >= 0) & (p[valid] <= 1)),
        "Invalid p-values"
    )

    if len(valid):

        order = valid[
            np.argsort(p[valid], kind="stable")
        ]

        q = (
            p[order]
            * len(p)
            / np.arange(1, len(order)+1)
        )

        q = np.minimum.accumulate(q[::-1])[::-1]

        result[order] = np.minimum(q, 1)

    return result


def grouped_bh(frame, columns):

    frame = frame.copy()

    frame["FDR"] = np.nan

    for _, group in frame.groupby(columns, sort=False):

        frame.loc[group.index, "FDR"] = bh(
            group["pvalue"].to_numpy(dtype=float)
        )

    return frame


def run_command(command, log_path, env=None):

    with Path(log_path).open("w") as log:

        process = subprocess.Popen(
            [str(x) for x in command],
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            env=env,
            bufsize=1
        )

        for line in process.stdout:

            print(line, end="", flush=True)

            log.write(line)
            log.flush()

        status = process.wait()

    require(
        status == 0,
        f"External analysis failed; inspect {log_path}"
    )


def archive_incomplete(folder):

    if folder.exists():

        archive = RUN / "failed_attempts"
        archive.mkdir(exist_ok=True)

        destination = archive / (
            folder.name + "_" + str(time.time_ns())
        )

        shutil.move(
            str(folder),
            str(destination)
        )

    folder.mkdir(parents=True)


def verify_completed(folder, config_sha, job):

    manifest = folder / "validation.json"

    if not manifest.exists():
        return False

    evidence = read(manifest)

    require(
        evidence["configuration_sha256"] == config_sha
        and evidence["job"] == job,
        f"Completed analysis configuration differs: {folder}"
    )

    for name, digest in evidence["outputs"].items():

        require(
            sha(folder / name) == digest,
            f"Completed output differs: {folder/name}"
        )

    return True


def complete(folder, config_sha, job):

    write(
        folder / "validation.json",
        {
            "status": "pathway_analysis_verified",
            "configuration_sha256": config_sha,
            "job": job,
            "outputs": {
                path.name: sha(path)
                for path in sorted(folder.iterdir())
                if path.is_file()
                and path.name != "validation.json"
            }
        }
    )


guard()

require(
    RUN.is_relative_to(SCRATCH)
    and not (RUN/"validation.json").exists(),
    "Invalid or completed checkpoint"
)


print("\n===== 1. VERIFY COMPLETED EXPRESSION ANALYSIS =====")

de = checkpoint(
    DE,
    "real_synovial_exploratory_expression_review_ready"
)

pe = checkpoint(
    PB,
    "real_synovial_pseudobulk_review_ready"
)

gate = read(verified(
    DE, de, "statistical_design_gate.json"
))

approval = read(verified(
    DE, de, "approval_review.json"
))

require(
    de["total_expression_designs"] == 31
    and de["method_specific_analyses"] == 93
    and de["primary_omission_edgeR_fits"] == 26
    and de["pathway_rankings_generated"] == 31
    and de["exploratory_expression_approval_recorded"]
    and gate["exploratory_expression_approval_recorded"]
    and approval["exploratory_expression_approved"]
    and not gate["publication_approved"]
    and not de["pathway_enrichment_performed"],
    "Unexpected expression approval or result inventory"
)

jobs18o = table(verified(
    DE, de, "expression_job_inventory.tsv"
))

rank_inventory = table(verified(
    DE, de, "pathway_ranking_inventory.tsv"
))

matched_inventory = table(verified(
    DE, de, "matched_fit_inventory.tsv"
))

fit_summary = table(verified(
    DE, de, "all_expression_fit_summary.tsv"
))

primary_summary = table(verified(
    DE, de, "primary_expression_summary.tsv"
))

pb_inventory = table(verified(
    PB, pe, "expression_design_inventory.tsv"
))

genes = table(verified(
    PB, pe, "gene_inventory.tsv"
))

require(
    len(jobs18o) == 31
    and jobs18o["job_id"].is_unique
    and len(rank_inventory) == 31
    and rank_inventory["job_id"].is_unique
    and len(matched_inventory) == 21
    and not matched_inventory.duplicated(
        ["annotation", "arm"]
    ).any()
    and len(primary_summary) == 3
    and len(pb_inventory) == 28
    and len(genes) == NG
    and genes["gene_id"].is_unique,
    "Source analysis dimensions differ"
)

gene_ids = set(genes["gene_id"].astype(str))

print("PASS: All 31 expression designs.")
print("PASS: All 93 main statistical analyses.")
print("PASS: Existing exploratory expression approval.")


print("\n===== 2. RECOVER VERIFIED BULK PATHWAY REFERENCE =====")

# The exact historical ORA checkpoint suffix is
# discovered locally rather than guessed.

def contains_digest(value, expected):

    if isinstance(value, str):
        return value.lower() == expected.lower()

    if isinstance(value, dict):
        return any(
            contains_digest(x, expected)
            for x in value.values()
        )

    if isinstance(value, list):
        return any(
            contains_digest(x, expected)
            for x in value
        )

    return False


candidates = []

override = os.environ.get(
    "IGA_BULK_ORA_CHECKPOINT", ""
)

folders = (
    [Path(override).resolve()]
    if override
    else sorted(
        SCRATCH.glob("gse89408-pathway-ora.*")
    )
)

for folder in folders:

    source = folder / "results/pathway_memberships.tsv"

    manifest = folder / "validation.json"

    if not source.is_file() or not manifest.is_file():
        continue

    evidence = read(manifest)

    if evidence.get("status") != "functional_pathway_ora_passed":
        continue

    digest = sha(source)

    recorded = evidence.get(
        "output_sha256",
        evidence.get("output_checksums", {})
    )

    if contains_digest(recorded, digest):

        candidates.append(
            (folder, source, manifest, digest)
        )

    else:

        print(
            "Reference checksum not found in historical manifest:",
            source
        )

require(
    len(candidates) > 0,
    "No checksum-verified historical ORA membership table found"
)

require(
    len({item[3] for item in candidates}) == 1,
    "Multiple different verified bulk references found; "
    "set IGA_BULK_ORA_CHECKPOINT to the intended checkpoint"
)

ORA, membership_source, ora_manifest, membership_sha = (
    candidates[0]
)

protect(membership_source)
protect(ora_manifest)

provenance_source = ORA / "reference_provenance.json"

if provenance_source.is_file():

    protect(provenance_source)

    reference_provenance = read(provenance_source)

else:

    reference_provenance = {
        "status": "historical_reference_provenance_file_unavailable"
    }

membership = table(
    membership_source,
    dtype=str,
    keep_default_na=False
)

required_columns = [
    "database",
    "term_id",
    "term_name",
    "ensembl_gene_id"
]

require(
    set(required_columns).issubset(membership.columns),
    "Historical pathway membership schema differs"
)

membership = membership[required_columns].copy()

membership = membership[
    membership["database"].isin(DATABASES)
]

require(
    set(membership["database"]) == set(DATABASES)
    and not (membership == "").any().any(),
    "Missing pathway reference fields"
)

require(
    membership["ensembl_gene_id"].str.fullmatch(
        r"ENSG[0-9]+"
    ).all(),
    "Reference contains unexpected gene identifier format"
)

original_membership_rows = len(membership)

membership = membership.drop_duplicates()

name_counts = membership.groupby(
    ["database", "term_id"]
)["term_name"].nunique()

require(
    (name_counts == 1).all(),
    "Conflicting names for the same pathway ID"
)

membership = membership.sort_values(
    ["database", "term_id", "ensembl_gene_id"]
).reset_index(drop=True)

reference_path = RUN / "reference_pathway_memberships.tsv"

save(membership, reference_path)

reference_meta = membership.groupby(
    ["database", "term_id", "term_name"],
    as_index=False
).agg(
    reference_size=("ensembl_gene_id", "nunique")
)

save(reference_meta, "reference_pathway_inventory.tsv")

pathway_sets = {}

database_genes = {}

for database in DATABASES:

    frame = membership[
        membership["database"] == database
    ]

    pathway_sets[database] = {
        term: set(part["ensembl_gene_id"])
        for term, part in frame.groupby("term_id")
    }

    database_genes[database] = set(
        frame["ensembl_gene_id"]
    )

reference_review = pd.DataFrame([
    {
        "database": database,
        "reference_pathways": len(pathway_sets[database]),
        "reference_genes": len(database_genes[database]),
        "reference_genes_present_in_atlas": len(
            database_genes[database] & gene_ids
        ),
        "reference_genes_absent_from_atlas": len(
            database_genes[database] - gene_ids
        )
    }
    for database in DATABASES
])

save(reference_review, "reference_database_coverage.tsv")

write(
    RUN/"reference_provenance.json",
    {
        "original_bulk_checkpoint": str(
            ORA.relative_to(ROOT)
        ),
        "original_membership_sha256": membership_sha,
        "canonical_membership_sha256": sha(reference_path),
        "historical_checksum_verified": True,
        "historical_membership_rows_selected":
            original_membership_rows,
        "canonical_membership_rows": len(membership),
        "duplicate_rows_removed":
            original_membership_rows-len(membership),
        "reference_scope":
            "historical_bulk_derived_memberships",
        "full_current_database_coverage_claimed": False,
        "historical_provenance": reference_provenance
    }
)

print("Bulk reference:", ORA)
print("Membership records:", len(membership))
print(reference_review.to_string(index=False))
print("PASS: Historical pathway checksum verified.")


print("\n===== 3. VERIFY EXISTING R ENVIRONMENTS =====")

conda = os.environ.get("CONDA_EXE")

require(
    bool(conda)
    and Path(conda).is_file()
    and FGSEA_ENV.is_dir(),
    "Existing fgsea conda runtime unavailable"
)

rscript = os.environ["IGA_RSCRIPT"]

require(
    Path(rscript).is_file()
    and Path(os.environ["IGA_R_LIB"]).is_dir(),
    "Existing edgeR/limma runtime unavailable"
)

# Keep the conda fgsea environment isolated
# from the native R renv package library.

fg_env = os.environ.copy()

for key in [
    "R_LIBS", "R_LIBS_USER", "R_LIBS_SITE", "R_HOME",
    "R_PROFILE_USER", "R_ENVIRON_USER"
]:

    fg_env.pop(key, None)

fgsea_rscript = FGSEA_ENV / "bin/Rscript"
fgsea_library = FGSEA_ENV / "lib/R/library"

require(
    fgsea_rscript.is_file()
    and (fgsea_library / "fgsea").is_dir()
    and (fgsea_library / "BiocParallel").is_dir(),
    "Existing isolated fgsea installation unavailable"
)

# Remove inherited native R environment variables
# after conda activation and invoke the exact Rscript.

fg_prefix = [
    conda,
    "run",
    "--no-capture-output",
    "-p",
    str(FGSEA_ENV),
    "env",
    "-u", "R_HOME",
    "-u", "R_LIBS",
    "-u", "R_LIBS_USER",
    "-u", "R_LIBS_SITE",
    "-u", "R_PROFILE_USER",
    "-u", "R_ENVIRON_USER",
    "R_LIBS_USER=" + str(fgsea_library),
    "IGA_FGSEA_PREFIX=" + str(FGSEA_ENV),
    str(fgsea_rscript),
    "--vanilla"
]

# Confirm that subsequent pathway jobs will use
# the intended R installation and package library.

fg_runtime_check = r"""
prefix <- normalizePath(
    Sys.getenv("IGA_FGSEA_PREFIX")
)

lib <- normalizePath(
    file.path(prefix, "lib", "R", "library")
)

stopifnot(
    startsWith(
        normalizePath(R.home()),
        paste0(prefix, "/")
    )
)

suppressPackageStartupMessages({
    library(fgsea)
    library(BiocParallel)
})

stopifnot(
    as.character(packageVersion("fgsea")) == "1.36.2",
    startsWith(
        normalizePath(find.package("fgsea")),
        paste0(lib, "/")
    ),
    startsWith(
        normalizePath(find.package("BiocParallel")),
        paste0(lib, "/")
    )
)

cat("PASS: Isolated fgsea package provenance.\\n")
"""

subprocess.run(
    fg_prefix + ["-e", fg_runtime_check],
    env=fg_env,
    check=True
)

fg_versions = subprocess.check_output(
    fg_prefix + [
        "-e",
        (
            'cat("R=",as.character(getRversion()),"\\n",sep="");'
            'cat("fgsea=",as.character(packageVersion("fgsea")),'
            '"\\n",sep="");'
            'cat("BiocParallel=",'
            'as.character(packageVersion("BiocParallel")),'
            '"\\n",sep="")'
        )
    ],
    env=fg_env,
    text=True
)

native_versions = subprocess.check_output(
    [
        rscript,
        "--vanilla",
        "-e",
        (
            '.libPaths(c(Sys.getenv("IGA_R_LIB"),.libPaths()));'
            'cat("R=",as.character(getRversion()),"\\n",sep="");'
            'cat("edgeR=",as.character(packageVersion("edgeR")),'
            '"\\n",sep="");'
            'cat("limma=",as.character(packageVersion("limma")),'
            '"\\n",sep="")'
        )
    ],
    text=True
)

require(
    "fgsea=1.36.2" in fg_versions.splitlines()
    and "R=4.6.0" in native_versions.splitlines()
    and "edgeR=5.0.0" in native_versions.splitlines()
    and "limma=4.0.0" in native_versions.splitlines(),
    "Unexpected statistical package versions"
)

(RUN/"R_environment_versions.txt").write_text(
    "FGSEA ENVIRONMENT\n"
    + fg_versions
    + "\nNATIVE R ENVIRONMENT\n"
    + native_versions
)

print(fg_versions)
print(native_versions)


print("\n===== 4. VERIFY AND BUILD ALL RANKING REPRESENTATIONS =====")

native_ranks = {}
native_effects = {}
source_meta = {}

for record in rank_inventory.itertuples():

    job_id = record.job_id

    rank_path = verified(
        DE, de, record.ranking_path
    )

    frame = table(rank_path)

    require(
        len(frame) == record.ranked_genes
        and frame["gene_id"].is_unique
        and set(frame["gene_id"]).issubset(gene_ids),
        f"Invalid source ranking: {job_id}"
    )

    stats = frame[
        "edgeR_rank_for_enrichment"
    ].to_numpy(dtype=float)

    require(
        np.all(np.isfinite(stats))
        and np.all(
            np.sign(stats)
            == np.sign(frame["edgeR_log2FC"])
        )
        and frame["edgeR_pvalue"].between(0, 1).all()
        and frame["edgeR_FDR"].between(0, 1).all(),
        f"Invalid ranking statistics: {job_id}"
    )

    native_ranks[job_id] = pd.DataFrame({
        "gene_id": frame["gene_id"],
        "statistic": stats
    })

    native_effects[job_id] = frame[[
        "gene_id",
        "edgeR_log2FC",
        "edgeR_FDR"
    ]].copy()

    info = jobs18o[
        jobs18o["job_id"] == job_id
    ]

    require(
        len(info) == 1,
        "Ranking source metadata differs"
    )

    source_meta[job_id] = {
        "annotation": str(info["annotation"].iloc[0]),
        "arm": str(info["arm"].iloc[0]),
        "fit_scope": str(info["fit_scope"].iloc[0])
    }

require(
    set(native_ranks) == set(jobs18o["job_id"]),
    "Incomplete source rankings"
)

rankings = {}
jobs = []

for job_id in sorted(native_ranks):

    identifier = "native__" + job_id

    rankings[identifier] = native_ranks[job_id]

    jobs.append({
        "ranking_id": identifier,
        "source_job": job_id,
        "annotation": source_meta[job_id]["annotation"],
        "arm": source_meta[job_id]["arm"],
        "ranking_type": "native_edgeR",
        "ORA_enabled": True
    })

common_universe_rows = []

for lineage in PRIMARY:

    subset = matched_inventory[
        matched_inventory["annotation"] == lineage
    ].set_index("arm").loc[ARMS]

    selected = subset[
        "matched_job_id"
    ].tolist()

    require(
        len(selected) == 7
        and all(x in native_ranks for x in selected)
        and subset["sample_accessions"].nunique() == 1,
        "Incomplete matched sample reference"
    )

    common = set.intersection(*[
        set(native_ranks[x]["gene_id"])
        for x in selected
    ])

    require(
        len(common) >= 100,
        "Insufficient common tested genes"
    )

    for arm, source_job in zip(ARMS, selected):

        identifier = f"common__{arm}__{lineage}"

        ranks = native_ranks[source_job]

        restricted = ranks[
            ranks["gene_id"].isin(common)
        ].copy()

        require(
            len(restricted) == len(common),
            "Common gene universe differs"
        )

        rankings[identifier] = restricted

        jobs.append({
            "ranking_id": identifier,
            "source_job": source_job,
            "annotation": lineage,
            "arm": arm,
            "ranking_type": "matched_common_edgeR",
            "ORA_enabled": False
        })

        common_universe_rows.append({
            "annotation": lineage,
            "arm": arm,
            "source_job": source_job,
            "original_tested_genes": len(ranks),
            "common_tested_genes": len(common),
            "genes_removed_for_matching":
                len(ranks)-len(common),
            "sample_accessions":
                subset.loc[arm, "sample_accessions"]
        })

for lineage in PRIMARY:

    job_id = f"B2__{lineage}"

    frame = table(verified(
        DE, de,
        f"fits/{job_id}/integrated_gene_results.tsv.gz"
    ))

    require(
        len(frame) == NG
        and frame["gene_id"].is_unique,
        "Primary limma source inventory differs"
    )

    valid = (
        np.isfinite(frame["limma_t"])
        & np.isfinite(frame["limma_pvalue"])
    )

    identifier = "limma__" + job_id

    rankings[identifier] = pd.DataFrame({
        "gene_id": frame.loc[valid, "gene_id"],
        "statistic": frame.loc[valid, "limma_t"]
    })

    jobs.append({
        "ranking_id": identifier,
        "source_job": job_id,
        "annotation": lineage,
        "arm": "B2",
        "ranking_type": "native_limma",
        "ORA_enabled": False
    })

require(
    len(jobs) == 55
    and len(rankings) == 55
    and sum(x["ORA_enabled"] for x in jobs) == 31
    and len(common_universe_rows) == 21,
    "Incomplete pathway analysis plan"
)

for i, job in enumerate(jobs, 1):

    job["seed"] = BASE_SEED + i * 10

save(
    pd.DataFrame(common_universe_rows),
    "matched_common_gene_universes.tsv"
)

save(
    pd.DataFrame(jobs),
    "pathway_analysis_job_inventory.tsv"
)

# Verify all primary CAMERA inputs before approval.

camera_jobs = []

for lineage in PRIMARY:

    design_id = f"B2__{lineage}"

    record = pb_inventory[
        pb_inventory["design_id"] == design_id
    ]

    require(
        len(record) == 1,
        "Missing primary pseudobulk design"
    )

    record = record.iloc[0]

    counts_path = verified(
        PB, pe, record["matrix_path"]
    )

    metadata_path = verified(
        PB, pe, record["sample_metadata_path"]
    )

    source_qc = verified(
        DE, de,
        f"fits/{design_id}/library_normalisation_QC.tsv"
    )

    camera_jobs.append({
        "design_id": design_id,
        "annotation": lineage,
        "counts_path": str(counts_path),
        "metadata_path": str(metadata_path),
        "source_qc_path": str(source_qc)
    })

print("Native edgeR rankings: 31")
print("Matched common-universe rankings: 21")
print("Native primary limma rankings: 3")
print("Total ranking analyses: 55")
print("Primary CAMERA analyses: 3")


print("\n===== 5. FREEZE PATHWAY ANALYSIS CONFIGURATION =====")

config = {
    "python_source_sha256": sha(Path(__file__)),
    "fgsea_source_sha256": sha(RUN/"run_fgsea.R"),
    "camera_source_sha256": sha(RUN/"run_camera.R"),
    "reference_membership_sha256": sha(reference_path),
    "historical_reference_sha256": membership_sha,
    "protected_inputs": {
        str(p.relative_to(ROOT)): h
        for p, h in protected.items()
    },
    "fgsea_versions": fg_versions,
    "native_R_versions": native_versions,
    "jobs": jobs,
    "camera_jobs": camera_jobs,
    "databases": DATABASES,
    "minimum_pathway_size": MIN_SIZE,
    "maximum_pathway_size": MAX_SIZE,
    "reference_background":
        "tested_genes_intersect_database_annotated_genes",
    "gsea_method": "fgseaMultilevel",
    "gsea_sample_size": 101,
    "gsea_nPermSimple": 1000,
    "gsea_eps": 1e-10,
    "gsea_weight": 1,
    "ORA_method": "hypergeometric_upper_tail",
    "ORA_gene_FDR_threshold": ALPHA,
    "ORA_gene_minimum_absolute_log2FC": 1,
    "camera_inter_gene_correlation": .01,
    "multiple_testing":
        "BH_per_analysis_database_and_ORA_direction",
    "supplementary_primary_GSEA_BH":
        "pooled_across_three_lineages_and_two_databases",
    "pathway_FDR_threshold": ALPHA,
    "positive_enrichment_direction": "RA",
    "negative_enrichment_direction": "PsA",
    "clinical_adjustment_performed": False,
    "independent_validation_performed": False,
    "publication_approved": False
}

config_path = RUN / "configuration.json"

if config_path.exists():

    require(
        read(config_path) == config,
        "Resume configuration differs"
    )

else:

    write(config_path, config)

config_sha = sha(config_path)


print("\n===== 6. EXPLICIT PATHWAY ANALYSIS APPROVAL =====")

approval_path = RUN / "approval_review.json"

if approval_path.exists():

    prior = read(approval_path)

    require(
        prior["configuration_sha256"] == config_sha
        and prior["exploratory_pathway_analysis_approved"],
        "Existing pathway approval differs"
    )

    print("PASS: Existing scoped approval reused.")

else:

    print("""
This pathway analysis uses the existing exploratory
RA versus PsA expression results.

The following limitations apply:

1. Patient independence is supported by published
   documentary evidence but not independently certified.

2. Clinical confounding remains unresolved.

3. Gene sets come from the earlier bulk-derived
   reference, not a newly complete pathway database.

4. GSEA and ORA are conditional on the gene universe
   and do not establish causal pathway activation.

5. CAMERA provides complementary correlation-aware
   testing, not independent biological replication.

6. Sensitivity representations use related samples
   and cannot be counted as independent cohorts.

7. Results remain local and publication is not approved.
""")

    phrase = "APPROVE EXPLORATORY RA PSA PATHWAYS"

    print("Enter exactly:")
    print(phrase)

    with open("/dev/tty", "r") as terminal:

        print("Approval: ", end="", flush=True)

        entered = terminal.readline().strip()

    if entered != phrase:

        print("STOP: Pathway approval not granted.")
        print("NO PATHWAY TESTS PERFORMED")

        sys.exit(2)

    write(
        approval_path,
        {
            "status":
                "operator_approved_exploratory_pathways",
            "approval_utc":
                datetime.now(timezone.utc).isoformat(),
            "configuration_sha256": config_sha,
            "approval_phrase": entered,
            "exploratory_pathway_analysis_approved": True,
            "publication_approved": False
        }
    )

print("PASS: Scoped pathway approval recorded.")


print("\n===== 7. VALIDATE STATISTICAL HELPERS =====")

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

# Known numerical hypergeometric example:
# two draws from five objects, two successes.

np.testing.assert_allclose(
    hypergeom.sf(1, 5, 2, 2),
    .1,
    atol=1e-12
)

print("PASS: BH numerical fixtures.")
print("PASS: Hypergeometric numerical fixture.")


def coverage_table(ranked_genes):

    ranked_genes = set(ranked_genes)

    rows = []

    for database in DATABASES:

        universe = ranked_genes & database_genes[database]

        for term_id, members in pathway_sets[database].items():

            size = len(members & universe)

            rows.append({
                "database": database,
                "term_id": term_id,
                "reference_size": len(members),
                "effective_size": size,
                "universe_genes": len(universe),
                "reference_coverage_fraction":
                    size/len(members),
                "eligible_pathway": (
                    MIN_SIZE <= size <= MAX_SIZE
                    and size < len(universe)
                )
            })

    return pd.DataFrame(rows)


def annotate_pathways(frame):

    return frame.merge(
        reference_meta,
        on=["database", "term_id"],
        validate="many_to_one",
        how="left",
        sort=False
    )


def validate_pathway_keys(result, coverage):

    expected = coverage[
        coverage["eligible_pathway"]
    ][[
        "database",
        "term_id",
        "effective_size",
        "universe_genes"
    ]]

    observed = result[[
        "database",
        "term_id",
        "effective_size",
        "universe_genes"
    ]]

    require(
        not observed.duplicated(
            ["database", "term_id"]
        ).any(),
        "Duplicate pathway result"
    )

    keys = ["database", "term_id"]

    expected = expected.sort_values(
        keys
    ).reset_index(drop=True)

    observed = observed.sort_values(
        keys
    ).reset_index(drop=True)

    pd.testing.assert_frame_equal(
        observed,
        expected,
        check_dtype=False
    )


def direction_from_nes(nes):

    return np.select(
        [nes > 0, nes < 0],
        ["RA", "PsA"],
        default="unresolved"
    )


def build_ora(source_job, coverage):

    effects = native_effects[source_job].copy()

    eligible = effects[
        effects["edgeR_FDR"].lt(ALPHA)
        & effects["edgeR_log2FC"].abs().ge(1)
    ]

    rows = []

    for database in DATABASES:

        universe = (
            set(effects["gene_id"])
            & database_genes[database]
        )

        M = len(universe)

        terms = coverage[
            (coverage["database"] == database)
            & coverage["eligible_pathway"]
        ]

        for direction in ["RA", "PsA"]:

            directional = eligible[
                eligible["edgeR_log2FC"].gt(0)
                if direction == "RA"
                else eligible["edgeR_log2FC"].lt(0)
            ]

            selected = (
                set(directional["gene_id"]) & universe
            )

            N = len(selected)

            for record in terms.itertuples():

                members = (
                    pathway_sets[database][record.term_id]
                    & universe
                )

                n = len(members)

                overlap = selected & members
                k = len(overlap)

                require(
                    n == record.effective_size
                    and 0 <= k <= min(n, N),
                    "Invalid ORA count table"
                )

                pvalue = (
                    float(
                        hypergeom.sf(k-1, M, n, N)
                    )
                    if k > 0
                    else 1.0
                )

                expected = N*n/M

                rows.append({
                    "database": database,
                    "term_id": record.term_id,
                    "direction": direction,
                    "universe_genes": M,
                    "effective_size": n,
                    "selected_genes_before_mapping":
                        len(directional),
                    "selected_genes": N,
                    "overlap_genes": k,
                    "expected_overlap": expected,
                    "fold_enrichment": (
                        k/expected
                        if expected > 0
                        else np.nan
                    ),
                    "pvalue": pvalue,
                    "overlap_gene_ids":
                        ";".join(sorted(overlap))
                })

    result = pd.DataFrame(rows)

    require(
        len(result)
        == 2 * int(coverage["eligible_pathway"].sum()),
        "Incomplete directional ORA inventory"
    )

    result = grouped_bh(
        result,
        ["database", "direction"]
    )

    return annotate_pathways(result)


print("\n===== 8. EXECUTE ALL GSEA AND ORA ANALYSES =====")

all_gsea = []
all_ora = []
coverage_rows = []
job_summary_rows = []

for number, job in enumerate(jobs, 1):

    identifier = job["ranking_id"]

    folder = RUN / "jobs" / identifier

    print("\n" + "="*65)
    print(f"PATHWAY ANALYSIS {number}/55: {identifier}")
    print("="*65)

    ranks = rankings[identifier].sort_values(
        ["statistic", "gene_id"],
        ascending=[False, True]
    ).reset_index(drop=True)

    require(
        ranks["gene_id"].is_unique
        and np.isfinite(ranks["statistic"]).all(),
        "Invalid prepared ranking"
    )

    coverage = coverage_table(
        ranks["gene_id"]
    )

    if verify_completed(folder, config_sha, job):

        print("PASS: Completed pathway analysis reused.")

    else:

        archive_incomplete(folder)

        save(ranks, folder/"ranking.tsv")
        save(coverage, folder/"pathway_coverage.tsv.gz")

        run_command(
            fg_prefix + [
                str(RUN/"run_fgsea.R"),
                str(folder/"ranking.tsv"),
                str(reference_path),
                str(folder/"fgsea_raw.tsv"),
                str(job["seed"])
            ],
            folder/"fgsea.log",
            env=fg_env
        )

        result = table(
            folder/"fgsea_raw.tsv"
        )

        validate_pathway_keys(result, coverage)

        result = grouped_bh(result, ["database"])

        result["direction"] = direction_from_nes(
            result["NES"].to_numpy(dtype=float)
        )

        result = annotate_pathways(result)

        result["reference_coverage_fraction"] = (
            result["effective_size"]
            / result["reference_size"]
        )

        result["FDR_below_0_05"] = result["FDR"].lt(ALPHA)

        result["pvalue_at_configured_floor"] = (
            result["pvalue"].le(1e-10)
        )

        leading_counts = []

        for record in result.itertuples():

            leading = (
                set(str(record.leading_edge).split(";"))
                if pd.notna(record.leading_edge)
                and str(record.leading_edge)
                else set()
            )

            require(
                leading.issubset(
                    pathway_sets[record.database][record.term_id]
                )
                and leading.issubset(set(ranks["gene_id"])),
                "Leading-edge identity differs"
            )

            leading_counts.append(len(leading))

        result["leading_edge_genes"] = leading_counts

        save(
            result,
            folder/"gsea_results.tsv.gz"
        )

        if job["ORA_enabled"]:

            ora = build_ora(
                job["source_job"],
                coverage
            )

            save(
                ora,
                folder/"ORA_results.tsv.gz"
            )

        complete(folder, config_sha, job)

    result = table(
        folder/"gsea_results.tsv.gz"
    )

    validate_pathway_keys(result, coverage)

    for database, frame in result.groupby("database"):

        np.testing.assert_allclose(
            frame["FDR"],
            bh(frame["pvalue"]),
            rtol=1e-10,
            atol=1e-13,
            equal_nan=True
        )

    for field in [
        "ranking_id", "source_job", "annotation",
        "arm", "ranking_type"
    ]:

        result[field] = job[field]

    all_gsea.append(result)

    if job["ORA_enabled"]:

        ora = table(
            folder/"ORA_results.tsv.gz"
        )

        for _, frame in ora.groupby(
            ["database", "direction"]
        ):

            np.testing.assert_allclose(
                frame["FDR"],
                bh(frame["pvalue"]),
                rtol=1e-10,
                atol=1e-13,
                equal_nan=True
            )

        for field in [
            "ranking_id", "source_job",
            "annotation", "arm"
        ]:

            ora[field] = job[field]

        all_ora.append(ora)

    for database in DATABASES:

        eligible = coverage[
            coverage["database"] == database
        ]

        tested = result[
            result["database"] == database
        ]

        mapped_genes = len(
            set(ranks["gene_id"])
            & database_genes[database]
        )

        coverage_rows.append({
            "ranking_id": identifier,
            "annotation": job["annotation"],
            "arm": job["arm"],
            "ranking_type": job["ranking_type"],
            "database": database,
            "original_ranked_genes": len(ranks),
            "database_mapped_ranked_genes": mapped_genes,
            "mapping_fraction": mapped_genes/len(ranks),
            "reference_pathways": len(eligible),
            "eligible_pathways": len(tested),
            "pathways_below_minimum_size": int(
                (eligible["effective_size"] < MIN_SIZE).sum()
            ),
            "pathways_above_maximum_size": int(
                (eligible["effective_size"] > MAX_SIZE).sum()
            ),
            "missing_pathway_pvalues":
                int(tested["pvalue"].isna().sum())
        })

        job_summary_rows.append({
            "ranking_id": identifier,
            "source_job": job["source_job"],
            "annotation": job["annotation"],
            "arm": job["arm"],
            "ranking_type": job["ranking_type"],
            "database": database,
            "eligible_pathways": len(tested),
            "finite_pathway_pvalues":
                int(tested["pvalue"].notna().sum()),
            "FDR_below_0_05": int(
                tested["FDR"].lt(ALPHA).sum()
            ),
            "RA_enriched": int(
                (
                    tested["FDR"].lt(ALPHA)
                    & tested["NES"].gt(0)
                ).sum()
            ),
            "PsA_enriched": int(
                (
                    tested["FDR"].lt(ALPHA)
                    & tested["NES"].lt(0)
                ).sum()
            )
        })

    print(
        "GSEA pathways:",
        len(result),
        "| FDR below 0.05:",
        int(result["FDR"].lt(ALPHA).sum())
    )

    print("PASS: Pathway identities and BH values verified.")

gsea = pd.concat(all_gsea, ignore_index=True)
ora = pd.concat(all_ora, ignore_index=True)

del all_gsea, all_ora

coverage_summary = pd.DataFrame(coverage_rows)

job_summary = pd.DataFrame(job_summary_rows)

require(
    gsea["ranking_id"].nunique() == 55
    and ora["ranking_id"].nunique() == 31
    and len(coverage_summary) == 110
    and len(job_summary) == 110,
    "Incomplete GSEA or ORA output inventory"
)

save(gsea, "all_gsea_results.tsv.gz")
save(ora, "all_ORA_results.tsv.gz")
save(coverage_summary, "pathway_coverage_summary.tsv")
save(job_summary, "gsea_job_summary.tsv")

ora_summary = ora.groupby(
    [
        "ranking_id", "source_job", "annotation",
        "arm", "database", "direction"
    ],
    as_index=False
).agg(
    selected_genes=("selected_genes", "first"),
    eligible_pathways=("term_id", "size"),
    significant_pathways=(
        "FDR",
        lambda x: int(x.lt(ALPHA).sum())
    )
)

require(
    len(ora_summary) == 31 * 2 * 2,
    "Incomplete ORA testing families"
)

save(ora_summary, "ORA_job_summary.tsv")


print("\n===== 9. PRIMARY CAMERA CORRELATION-AWARE TESTING =====")

camera_tables = []

for job in camera_jobs:

    design_id = job["design_id"]

    print("\nCAMERA:", design_id)

    folder = RUN/"camera"/design_id

    ranks = native_ranks[design_id]

    coverage = coverage_table(
        ranks["gene_id"]
    )

    if verify_completed(folder, config_sha, job):

        print("PASS: Completed CAMERA result reused.")

    else:

        archive_incomplete(folder)

        retained_file = folder/"retained_genes.tsv"

        save(
            ranks[["gene_id"]],
            retained_file
        )

        run_command(
            [
                rscript,
                "--vanilla",
                RUN/"run_camera.R",
                job["counts_path"],
                job["metadata_path"],
                retained_file,
                reference_path,
                folder/"camera_raw.tsv",
                folder/"camera_normalisation_QC.tsv"
            ],
            folder/"camera.log"
        )

        result = table(
            folder/"camera_raw.tsv"
        )

        validate_pathway_keys(result, coverage)

        result = grouped_bh(
            result,
            ["database"]
        )

        result = annotate_pathways(result)

        result["reference_coverage_fraction"] = (
            result["effective_size"]
            / result["reference_size"]
        )

        original_qc = table(
            job["source_qc_path"]
        )

        new_qc = table(
            folder/"camera_normalisation_QC.tsv"
        )

        require(
            original_qc["sample_accession"].tolist()
            == new_qc["sample_accession"].tolist(),
            "CAMERA sample order differs"
        )

        np.testing.assert_allclose(
            original_qc["TMM_factor"],
            new_qc["TMM_factor"],
            rtol=1e-10,
            atol=1e-12
        )

        np.testing.assert_array_equal(
            original_qc["filtered_library_size"],
            new_qc["filtered_library_size"]
        )

        save(
            result,
            folder/"camera_results.tsv.gz"
        )

        complete(folder, config_sha, job)

    result = table(
        folder/"camera_results.tsv.gz"
    )

    validate_pathway_keys(result, coverage)

    for _, frame in result.groupby("database"):

        np.testing.assert_allclose(
            frame["FDR"],
            bh(frame["pvalue"]),
            rtol=1e-10,
            atol=1e-13,
            equal_nan=True
        )

    result["source_job"] = design_id
    result["annotation"] = job["annotation"]

    camera_tables.append(result)

camera = pd.concat(
    camera_tables,
    ignore_index=True
)

require(
    camera["source_job"].nunique() == 3,
    "Incomplete CAMERA inventory"
)

save(camera, "all_CAMERA_results.tsv.gz")

camera_summary = camera.groupby(
    ["annotation", "database"],
    as_index=False
).agg(
    tested_pathways=("term_id", "size"),
    significant_pathways=(
        "FDR",
        lambda x: int(x.lt(ALPHA).sum())
    )
)

save(camera_summary, "CAMERA_summary.tsv")


print("\n===== 10. PRIMARY PATHWAY TESTING FAMILY AUDIT =====")

primary_native = gsea[
    (gsea["ranking_type"] == "native_edgeR")
    & (gsea["arm"] == "B2")
    & gsea["annotation"].isin(PRIMARY)
].copy()

require(
    primary_native["ranking_id"].nunique() == 3
    and not primary_native.duplicated(
        ["annotation", "database", "term_id"]
    ).any(),
    "Primary pathway family differs"
)

# Supplementary pooled BH adjustment across
# all three primary lineages and both databases.

primary_native["pooled_primary_GSEA_FDR"] = bh(
    primary_native["pvalue"].to_numpy()
)

primary_native["pooled_primary_FDR_below_0_05"] = (
    primary_native["pooled_primary_GSEA_FDR"].lt(ALPHA)
)

save(
    primary_native,
    "primary_native_GSEA_results.tsv.gz"
)

save(
    primary_native[
        primary_native["FDR"].lt(ALPHA)
    ].sort_values(
        ["annotation", "database", "FDR", "pvalue"]
    ),
    "primary_GSEA_discoveries.tsv"
)

save(
    primary_native[
        primary_native["pooled_primary_FDR_below_0_05"]
    ],
    "primary_pooled_GSEA_discoveries.tsv"
)


print("\n===== 11. MATCHED COMMON-UNIVERSE PATHWAY ROBUSTNESS =====")

common = gsea[
    gsea["ranking_type"] == "matched_common_edgeR"
].copy()

robust_rows = []
cross_arm_rows = []

keys = ["database", "term_id"]

for lineage in PRIMARY:

    local = common[
        common["annotation"] == lineage
    ]

    reference = local[
        local["arm"] == "B2"
    ].set_index(keys)

    require(
        reference.index.is_unique,
        "Duplicate common-universe reference pathway"
    )

    support = pd.DataFrame(index=reference.index)

    support["annotation"] = lineage
    support["term_name"] = reference["term_name"]
    support["effective_size"] = reference["effective_size"]
    support["B2_NES"] = reference["NES"]
    support["B2_FDR"] = reference["FDR"]
    support["arms_with_finite_NES_and_pvalue"] = 0
    support["arms_same_direction"] = 0
    support["arms_FDR_same_direction"] = 0

    for arm in ARMS:

        alternative = local[
            local["arm"] == arm
        ].set_index(keys)

        require(
            alternative.index.is_unique
            and set(alternative.index)
                == set(reference.index),
            "Common-universe pathway eligibility differs"
        )

        alternative = alternative.loc[reference.index]

        np.testing.assert_array_equal(
            reference["effective_size"],
            alternative["effective_size"]
        )

        np.testing.assert_array_equal(
            reference["universe_genes"],
            alternative["universe_genes"]
        )

        a = reference["NES"]
        b = alternative["NES"]

        comparable = (
            np.isfinite(a)
            & np.isfinite(b)
            & reference["pvalue"].notna()
            & alternative["pvalue"].notna()
        )

        same = (
            comparable
            & (np.sign(a) == np.sign(b))
            & a.ne(0)
        )

        significant_same = (
            same
            & alternative["FDR"].lt(ALPHA)
        )

        support[f"{arm}_NES"] = b
        support[f"{arm}_FDR"] = alternative["FDR"]

        support["arms_with_finite_NES_and_pvalue"] += (
            comparable.astype(int)
        )

        support["arms_same_direction"] += same.astype(int)

        support["arms_FDR_same_direction"] += (
            significant_same.astype(int)
        )

        if arm != "B2":

            for database in DATABASES:

                dbmask = (
                    reference.index.get_level_values(
                        "database"
                    ) == database
                )

                good = comparable & dbmask

                shared = (
                    reference["FDR"].lt(ALPHA)
                    & alternative["FDR"].lt(ALPHA)
                    & dbmask
                )

                rho = (
                    spearmanr(
                        a[good], b[good]
                    ).statistic
                    if good.sum() >= 3
                    else np.nan
                )

                cross_arm_rows.append({
                    "annotation": lineage,
                    "database": database,
                    "reference_arm": "B2",
                    "alternative_arm": arm,
                    "comparable_pathways": int(good.sum()),
                    "NES_spearman": rho,
                    "same_direction_fraction": (
                        float(
                            (same & dbmask).sum()/good.sum()
                        )
                        if good.any()
                        else np.nan
                    ),
                    "shared_FDR_discoveries":
                        int(shared.sum()),
                    "shared_same_direction_discoveries":
                        int((shared & same).sum())
                })

    support["all_seven_arms_tested_same_direction"] = (
        support["arms_with_finite_NES_and_pvalue"].eq(7)
        & support["arms_same_direction"].eq(7)
    )

    support["all_seven_arms_FDR_same_direction"] = (
        support["arms_FDR_same_direction"].eq(7)
    )

    robust_rows.append(
        support.reset_index()
    )

robust = pd.concat(robust_rows, ignore_index=True)

cross_arm = pd.DataFrame(cross_arm_rows)

require(
    len(cross_arm) == 3 * 6 * 2,
    "Incomplete pathway annotation sensitivity"
)

save(
    robust,
    "common_universe_pathway_robustness.tsv.gz"
)

save(
    cross_arm,
    "matched_cross_arm_pathway_concordance.tsv"
)

save(
    robust[
        robust["B2_FDR"].lt(ALPHA)
        & robust["all_seven_arms_tested_same_direction"]
    ],
    "pathway_direction_robust_candidates.tsv"
)

save(
    robust[
        robust["all_seven_arms_FDR_same_direction"]
    ],
    "pathway_FDR_robust_candidates.tsv"
)


print("\n===== 12. INTEGRATE GSEA, ORA, LIMMA AND CAMERA =====")

join_keys = [
    "annotation", "database", "term_id"
]

limma = gsea[
    gsea["ranking_type"] == "native_limma"
][join_keys + ["NES", "FDR", "pvalue"]].rename(
    columns={
        "NES": "limma_GSEA_NES",
        "FDR": "limma_GSEA_FDR",
        "pvalue": "limma_GSEA_pvalue"
    }
)

camera_join = camera[
    join_keys + ["direction", "FDR", "pvalue"]
].rename(
    columns={
        "direction": "CAMERA_direction",
        "FDR": "CAMERA_FDR",
        "pvalue": "CAMERA_pvalue"
    }
)

primary_ora = ora[
    (ora["arm"] == "B2")
    & ora["annotation"].isin(PRIMARY)
].copy()

ora_join = primary_ora[
    join_keys + [
        "direction", "FDR",
        "selected_genes", "overlap_genes"
    ]
].rename(
    columns={
        "FDR": "directional_ORA_FDR",
        "selected_genes": "directional_ORA_selected_genes",
        "overlap_genes": "directional_ORA_overlap_genes"
    }
)

integrated = primary_native.merge(
    limma,
    on=join_keys,
    how="left",
    validate="one_to_one"
).merge(
    camera_join,
    on=join_keys,
    how="left",
    validate="one_to_one"
).merge(
    ora_join,
    on=join_keys + ["direction"],
    how="left",
    validate="one_to_one"
).merge(
    robust[[
        *join_keys,
        "B2_NES",
        "B2_FDR",
        "arms_same_direction",
        "arms_FDR_same_direction",
        "all_seven_arms_tested_same_direction",
        "all_seven_arms_FDR_same_direction"
    ]].rename(
        columns={
            "B2_NES": "common_B2_NES",
            "B2_FDR": "common_B2_FDR"
        }
    ),
    on=join_keys,
    how="left",
    validate="one_to_one"
)

integrated["native_edgeR_GSEA_discovery"] = (
    integrated["FDR"].lt(ALPHA)
)

integrated["limma_same_direction_support"] = (
    integrated["limma_GSEA_FDR"].lt(ALPHA)
    & (
        np.sign(integrated["NES"])
        == np.sign(integrated["limma_GSEA_NES"])
    )
)

integrated["CAMERA_same_direction_support"] = (
    integrated["CAMERA_FDR"].lt(ALPHA)
    & (
        integrated["direction"]
        == integrated["CAMERA_direction"]
    )
)

integrated["directional_ORA_support"] = (
    integrated["directional_ORA_FDR"].lt(ALPHA)
)

integrated["common_universe_direction_agreement"] = (
    np.sign(integrated["NES"])
    == np.sign(integrated["common_B2_NES"])
)

integrated["annotation_robust_support"] = (
    integrated["all_seven_arms_FDR_same_direction"].eq(True)
    & integrated["common_universe_direction_agreement"]
)

integrated["native_GSEA_and_CAMERA_supported"] = (
    integrated["native_edgeR_GSEA_discovery"]
    & integrated["CAMERA_same_direction_support"]
)

integrated["native_GSEA_limma_and_CAMERA_supported"] = (
    integrated["native_edgeR_GSEA_discovery"]
    & integrated["limma_same_direction_support"]
    & integrated["CAMERA_same_direction_support"]
)

integrated["multi_evidence_pathway_candidate"] = (
    integrated["native_GSEA_limma_and_CAMERA_supported"]
    & integrated["annotation_robust_support"]
)

# No minimum discovery count is imposed.
# A negative result remains a valid result.

require(
    len(integrated) == len(primary_native)
    and not integrated.duplicated(join_keys).any(),
    "Integrated primary pathway identities differ"
)

save(
    integrated,
    "integrated_primary_pathway_evidence.tsv.gz"
)

save(
    integrated[
        integrated["native_GSEA_and_CAMERA_supported"]
    ],
    "GSEA_CAMERA_supported_pathways.tsv"
)

save(
    integrated[
        integrated["native_edgeR_GSEA_discovery"]
        & integrated["directional_ORA_support"]
    ],
    "GSEA_ORA_supported_pathways.tsv"
)

save(
    integrated[
        integrated["multi_evidence_pathway_candidate"]
    ],
    "multi_evidence_pathway_candidates.tsv"
)

integrated_summary = integrated.groupby(
    ["annotation", "database"],
    as_index=False
).agg(
    native_GSEA_tested=("term_id", "size"),
    native_GSEA_discoveries=(
        "native_edgeR_GSEA_discovery", "sum"
    ),
    pooled_GSEA_discoveries=(
        "pooled_primary_FDR_below_0_05", "sum"
    ),
    GSEA_CAMERA_supported=(
        "native_GSEA_and_CAMERA_supported", "sum"
    ),
    GSEA_limma_CAMERA_supported=(
        "native_GSEA_limma_and_CAMERA_supported", "sum"
    ),
    multi_evidence_candidates=(
        "multi_evidence_pathway_candidate", "sum"
    )
)

save(
    integrated_summary,
    "primary_integrated_pathway_summary.tsv"
)

print(integrated_summary.to_string(index=False))


print("\n===== 13. EXTRACT PRIMARY LEADING-EDGE GENES =====")

gene_map = genes.set_index(
    "gene_id"
)["gene_symbol"].to_dict()

leading_rows = []

for record in integrated[
    integrated["native_edgeR_GSEA_discovery"]
].itertuples():

    leading = (
        str(record.leading_edge).split(";")
        if pd.notna(record.leading_edge)
        and str(record.leading_edge)
        else []
    )

    for gene_id in leading:

        leading_rows.append({
            "annotation": record.annotation,
            "database": record.database,
            "term_id": record.term_id,
            "term_name": record.term_name,
            "direction": record.direction,
            "NES": record.NES,
            "pathway_FDR": record.FDR,
            "gene_id": gene_id,
            "gene_symbol": gene_map.get(gene_id, ""),
            "CAMERA_same_direction_support":
                record.CAMERA_same_direction_support,
            "annotation_robust_support":
                record.annotation_robust_support,
            "multi_evidence_pathway_candidate":
                record.multi_evidence_pathway_candidate
        })

leading_columns = [
    "annotation", "database", "term_id", "term_name",
    "direction", "NES", "pathway_FDR", "gene_id",
    "gene_symbol", "CAMERA_same_direction_support",
    "annotation_robust_support",
    "multi_evidence_pathway_candidate"
]

leading = pd.DataFrame(
    leading_rows,
    columns=leading_columns
)

save(
    leading,
    "primary_significant_pathway_leading_edges.tsv.gz"
)

gene_priority = leading.groupby(
    ["annotation", "direction", "gene_id"],
    as_index=False
).agg(
    significant_pathway_memberships=("term_id", "size"),
    CAMERA_supported_pathway_memberships=(
        "CAMERA_same_direction_support", "sum"
    ),
    annotation_robust_pathway_memberships=(
        "annotation_robust_support", "sum"
    ),
    multi_evidence_pathway_memberships=(
        "multi_evidence_pathway_candidate", "sum"
    )
)

gene_priority["gene_symbol"] = (
    gene_priority["gene_id"].map(gene_map)
)

gene_priority = gene_priority.sort_values(
    [
        "multi_evidence_pathway_memberships",
        "CAMERA_supported_pathway_memberships",
        "significant_pathway_memberships"
    ],
    ascending=False
)

save(
    gene_priority,
    "leading_edge_gene_priority.tsv"
)

print("Leading-edge records:", len(leading))
print("Gene-lineage-direction records:", len(gene_priority))


print("\n===== 14. GENERATE FIVE SCIENTIFIC FIGURES =====")

def finish(fig, name):

    fig.tight_layout()

    fig.savefig(
        RUN/"figures"/name,
        dpi=200,
        bbox_inches="tight"
    )

    plt.close(fig)


# FIGURE 1: Top-ranked primary pathways.
# Include non-significant pathways when necessary.

fig, axes = plt.subplots(
    1, 3,
    figsize=(19, 9)
)

for ax, lineage in zip(axes, PRIMARY):

    frame = integrated[
        (integrated["annotation"] == lineage)
        & integrated["NES"].notna()
        & integrated["pvalue"].notna()
    ].sort_values(
        ["FDR", "pvalue"]
    ).head(12).copy()

    if frame.empty:

        ax.text(
            .5, .5,
            "No finite pathway results",
            ha="center", va="center",
            transform=ax.transAxes
        )

    else:

        position = np.arange(len(frame))

        colors = np.where(
            frame["FDR"].lt(ALPHA),
            np.where(
                frame["NES"].gt(0),
                "#b84d43",
                "#4879bd"
            ),
            "#aaaaaa"
        )

        ax.barh(
            position,
            frame["NES"],
            color=colors
        )

        labels = [
            name[:54] + ("…" if len(name) > 54 else "")
            for name in frame["term_name"].astype(str)
        ]

        ax.set_yticks(
            position,
            labels,
            fontsize=7
        )

        ax.invert_yaxis()

    ax.axvline(0, color="black", linewidth=.7)
    ax.set_xlabel("Normalised enrichment score")
    ax.set_title(lineage)

fig.suptitle(
    "Primary B2 GSEA: top-ranked pathways\n"
    "Red/blue: FDR < 0.05; grey: not significant"
)

finish(fig, "primary_GSEA_top_pathways.png")


# FIGURE 2: Significant pathway count across
# matched common-universe representations.

fig, axes = plt.subplots(
    1, 2,
    figsize=(15, 6)
)

for ax, database in zip(axes, DATABASES):

    frame = job_summary[
        (
            job_summary["ranking_type"]
            == "matched_common_edgeR"
        )
        & (job_summary["database"] == database)
    ]

    matrix = frame.pivot(
        index="annotation",
        columns="arm",
        values="FDR_below_0_05"
    ).reindex(
        index=PRIMARY,
        columns=ARMS
    )

    image = ax.imshow(
        matrix.to_numpy(),
        aspect="auto",
        cmap="viridis"
    )

    ax.set_xticks(
        range(len(ARMS)),
        ARMS
    )

    ax.set_yticks(
        range(len(PRIMARY)),
        PRIMARY
    )

    for i in range(len(PRIMARY)):
        for j in range(len(ARMS)):

            ax.text(
                j, i,
                str(int(matrix.iloc[i, j])),
                ha="center",
                va="center",
                fontsize=9,
                color=(
                    "white"
                    if matrix.iloc[i, j]
                    < max(1, matrix.to_numpy().max())*.6
                    else "black"
                )
            )

    fig.colorbar(image, ax=ax)
    ax.set_title(database)

fig.suptitle(
    "Common-universe GSEA discoveries across analytical arms"
)

finish(fig, "common_universe_discovery_sensitivity.png")


# FIGURE 3: Matched NES concordance against B2.

fig, axes = plt.subplots(
    1, 2,
    figsize=(15, 5)
)

alternatives = [
    arm for arm in ARMS if arm != "B2"
]

for ax, database in zip(axes, DATABASES):

    matrix = cross_arm[
        cross_arm["database"] == database
    ].pivot(
        index="annotation",
        columns="alternative_arm",
        values="NES_spearman"
    ).reindex(
        index=PRIMARY,
        columns=alternatives
    )

    image = ax.imshow(
        np.ma.masked_invalid(matrix.to_numpy()),
        cmap="RdBu_r",
        vmin=-1,
        vmax=1,
        aspect="auto"
    )

    ax.set_xticks(
        range(len(alternatives)),
        alternatives
    )

    ax.set_yticks(
        range(len(PRIMARY)),
        PRIMARY
    )

    for i in range(len(PRIMARY)):
        for j in range(len(alternatives)):

            value = matrix.iloc[i, j]

            ax.text(
                j, i,
                f"{value:.2f}" if pd.notna(value) else "NA",
                ha="center",
                va="center"
            )

    fig.colorbar(image, ax=ax)
    ax.set_title(database)

fig.suptitle(
    "Matched-sample pathway effect concordance against B2"
)

finish(fig, "matched_pathway_NES_concordance.png")


# FIGURE 4: Evidence from GSEA and CAMERA.

fig, axes = plt.subplots(
    1, 3,
    figsize=(15, 5)
)

tiny = np.finfo(float).tiny

for ax, lineage in zip(axes, PRIMARY):

    frame = integrated[
        (integrated["annotation"] == lineage)
        & integrated["FDR"].notna()
        & integrated["CAMERA_FDR"].notna()
    ]

    x = -np.log10(
        np.maximum(
            frame["FDR"].to_numpy(dtype=float),
            tiny
        )
    )

    y = -np.log10(
        np.maximum(
            frame["CAMERA_FDR"].to_numpy(dtype=float),
            tiny
        )
    )

    supported = frame[
        "native_GSEA_and_CAMERA_supported"
    ].to_numpy(dtype=bool)

    ax.scatter(
        x[~supported],
        y[~supported],
        s=7,
        alpha=.3,
        color="grey"
    )

    ax.scatter(
        x[supported],
        y[supported],
        s=15,
        alpha=.8,
        color="#4879bd"
    )

    cutoff = -np.log10(ALPHA)

    ax.axvline(cutoff, linestyle="--", color="grey")
    ax.axhline(cutoff, linestyle="--", color="grey")

    ax.set_xlabel("-log10 GSEA FDR")
    ax.set_ylabel("-log10 CAMERA FDR")
    ax.set_title(lineage)

fig.suptitle(
    "Primary competitive pathway-test concordance"
)

finish(fig, "GSEA_CAMERA_concordance.png")


# FIGURE 5: Leading-edge gene recurrence.
# Explicitly handle zero significant pathways.

fig, axes = plt.subplots(
    1, 3,
    figsize=(16, 8)
)

for ax, lineage in zip(axes, PRIMARY):

    frame = gene_priority[
        gene_priority["annotation"] == lineage
    ].head(15).copy()

    if frame.empty:

        ax.text(
            .5, .5,
            "No significant primary GSEA pathways",
            ha="center", va="center",
            transform=ax.transAxes,
            fontsize=9
        )

        ax.set_xticks([])
        ax.set_yticks([])

    else:

        labels = [
            str(row.gene_symbol)
            if pd.notna(row.gene_symbol)
            and str(row.gene_symbol)
            else row.gene_id
            for row in frame.itertuples()
        ]

        y = np.arange(len(frame))

        ax.barh(
            y,
            frame["significant_pathway_memberships"],
            color="#999999"
        )

        ax.barh(
            y,
            frame["CAMERA_supported_pathway_memberships"],
            color="#4879bd"
        )

        ax.set_yticks(
            y,
            labels,
            fontsize=8
        )

        ax.invert_yaxis()

    ax.set_xlabel("Pathway memberships")
    ax.set_title(lineage)

fig.suptitle(
    "Leading-edge gene recurrence\n"
    "Blue: memberships also supported by CAMERA"
)

finish(fig, "primary_leading_edge_genes.png")


print("\n===== 15. FINAL PATHWAY AND RESEARCH AUDIT =====")

require(
    len(list((RUN/"figures").glob("*.png"))) == 5
    and gsea["ranking_id"].nunique() == 55
    and ora["ranking_id"].nunique() == 31
    and camera["source_job"].nunique() == 3
    and len(cross_arm) == 36
    and len(integrated_summary) == 6,
    "Incomplete final analysis inventory"
)

for job in jobs:

    require(
        verify_completed(
            RUN/"jobs"/job["ranking_id"],
            config_sha,
            job
        ),
        "Incomplete final GSEA checkpoint"
    )

for job in camera_jobs:

    require(
        verify_completed(
            RUN/"camera"/job["design_id"],
            config_sha,
            job
        ),
        "Incomplete final CAMERA checkpoint"
    )

for path, digest in protected.items():

    require(
        sha(path) == digest,
        f"Protected source changed: {path}"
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
        "status":
            "conditional_exploratory_pathway_analysis_completed",
        "expression_approval_recorded": True,
        "pathway_approval_recorded": True,
        "clinical_donor_independence_certified": False,
        "clinical_adjustment_performed": False,
        "independent_validation_performed": False,
        "confirmatory_inference_approved": False,
        "cross_transcriptomic_integration_prepared": True,
        "cross_transcriptomic_integration_performed": False,
        "publication_approved": False
    }
)

report = {
    "status":
        "real_synovial_functional_enrichment_review_ready",

    "audit_utc":
        datetime.now(timezone.utc).isoformat(),

    "published_commit": HEAD,

    "milestone": 5,

    "reference_databases": DATABASES,

    "historical_reference_checksum_verified": True,

    "reference_pathway_records": len(reference_meta),

    "reference_membership_records": len(membership),

    "native_edgeR_rankings": 31,

    "matched_common_universe_rankings": 21,

    "alternative_limma_rankings": 3,

    "total_GSEA_rankings": 55,

    "GSEA_testing_families": 110,

    "GSEA_pathway_records": len(gsea),

    "GSEA_finite_pvalue_records":
        int(gsea["pvalue"].notna().sum()),

    "GSEA_missing_pvalue_records":
        int(gsea["pvalue"].isna().sum()),

    "GSEA_records_at_configured_pvalue_floor":
        int(gsea["pvalue_at_configured_floor"].sum()),

    "ORA_expression_designs": 31,

    "ORA_testing_families": 124,

    "ORA_pathway_records": len(ora),

    "CAMERA_primary_designs": 3,

    "CAMERA_testing_families": 6,

    "CAMERA_pathway_records": len(camera),

    "primary_native_GSEA_discoveries": int(
        integrated["native_edgeR_GSEA_discovery"].sum()
    ),

    "primary_pooled_GSEA_discoveries": int(
        integrated["pooled_primary_FDR_below_0_05"].sum()
    ),

    "common_universe_all_seven_arm_FDR_robust_pathways":
        int(
            robust[
                "all_seven_arms_FDR_same_direction"
            ].sum()
        ),

    "primary_native_GSEA_and_CAMERA_supported": int(
        integrated[
            "native_GSEA_and_CAMERA_supported"
        ].sum()
    ),

    "primary_native_GSEA_limma_and_CAMERA_supported": int(
        integrated[
            "native_GSEA_limma_and_CAMERA_supported"
        ].sum()
    ),

    "primary_GSEA_and_ORA_supported": int(
        (
            integrated["native_edgeR_GSEA_discovery"]
            & integrated["directional_ORA_support"]
        ).sum()
    ),

    "multi_evidence_pathway_candidates": int(
        integrated["multi_evidence_pathway_candidate"].sum()
    ),

    "matched_cross_arm_pathway_comparisons":
        len(cross_arm),

    "primary_leading_edge_records": len(leading),

    "leading_edge_gene_lineage_direction_records":
        len(gene_priority),

    "scientific_figures_generated": 5,

    "database_specific_backgrounds_used": True,

    "common_tested_gene_universes_verified": True,

    "CAMERA_TMM_normalisation_reconciled": True,

    "BH_adjustments_independently_verified": True,

    "missing_statistical_results_preserved": True,

    "zero_discovery_results_preserved": True,

    "full_current_pathway_database_coverage_claimed": False,

    "exploratory_pathway_approval_recorded": True,

    "clinical_donor_independence_certified": False,

    "clinical_adjustment_performed": False,

    "independent_validation_performed": False,

    "confirmatory_inference_performed": False,

    "causal_pathway_claims_made": False,

    "cross_transcriptomic_integration_performed": False,

    "human_data_uploaded_to_github": False,

    "protected_input_files": len(protected),

    "repository_unchanged": True,

    "git_commit_performed": False,

    "github_push_performed": False,

    "elapsed_seconds":
        round(time.monotonic()-started, 3),

    "output_checksums": {
        str(path.relative_to(RUN)): sha(path)
        for path in sorted(RUN.rglob("*"))
        if path.is_file()
        and path != RUN/"validation.json"
        and path.name != "execution.log"
        and "matplotlib_cache"
            not in path.relative_to(RUN).parts
        and "failed_attempts"
            not in path.relative_to(RUN).parts
    }
}

write(RUN/"validation.json", report)

print("\n===== FINAL PRIMARY PATHWAY SUMMARY =====")

print(integrated_summary.to_string(index=False))

print("\n===== TOP PRIMARY PATHWAY RESULTS =====")

top = integrated[
    integrated["native_edgeR_GSEA_discovery"]
].sort_values(
    ["annotation", "FDR", "pvalue"]
).groupby(
    "annotation",
    group_keys=False
).head(10)

if len(top):

    print(top[[
        "annotation",
        "database",
        "term_name",
        "NES",
        "FDR",
        "CAMERA_FDR",
        "limma_GSEA_FDR",
        "arms_FDR_same_direction"
    ]].to_string(index=False))

else:

    print("No primary GSEA pathways passed FDR < 0.05.")

print("\n===== FINAL FUNCTIONAL ENRICHMENT SUMMARY =====")

print(json.dumps({
    key: value
    for key, value in report.items()
    if key != "output_checksums"
}, indent=2))

print("\nCheckpoint:", RUN)

print("============================================================")
print("COMPLETE CODE 18P PASSED")
print("ALL 55 GSEA RANKING ANALYSES COMPLETED")
print("ALL 31 DIRECTIONAL ORA DESIGNS COMPLETED")
print("ALL THREE PRIMARY CAMERA DESIGNS COMPLETED")
print("COMMON GENE UNIVERSE SENSITIVITY COMPLETED")
print("MULTIPLE TESTING AND LEADING EDGES VERIFIED")
print("NO CONFIRMATORY OR CAUSAL CLAIMS")
print("NO HUMAN DATA UPLOADED TO GITHUB")
print("READY FOR COMPLETE CODE 18Q")
print("============================================================")

