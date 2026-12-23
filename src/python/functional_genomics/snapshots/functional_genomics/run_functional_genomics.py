import hashlib
import json
import subprocess
import sys
import time

from pathlib import Path
from datetime import datetime, timezone
from itertools import combinations

import numpy as np
import pandas as pd

from scipy.stats import rankdata, spearmanr

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


ROOT = Path.cwd().resolve()
RUN = Path(sys.argv[1]).resolve()
SCRATCH = ROOT / "scratch"

HEAD = "a11a74b478da72941260e9bfd7ae8681bd6416ca"
BASE = "d5ea58003751d3cc5bc9e145f0b1cdbd21d5f122"

DE = SCRATCH / "real-synovial-differential-expression-juL9l5cR"
PB = SCRATCH / "real-synovial-pseudobulk-UmtgnP7x"
INTEGRATION = SCRATCH / "real-synovial-cross-transcriptomic-integration-pfkX8ibE"
RELEASE = SCRATCH / "real-synovial-milestone-release-Lyqm99mF"

PRIMARY = [
    "Fibroblast",
    "Endothelial",
    "Myeloid"
]

ARMS = [
    "A1", "A2", "A3",
    "B1", "B2", "B3", "B4"
]

MIN_TARGETS = 10
ALPHA = .05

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


def write(path, obj):

    path = Path(path)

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


def save(frame, filename):

    path = RUN / filename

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
        "Published repository state differs"
    )


def protect(path, expected=None):

    path = Path(path).resolve()

    require(
        path.is_file()
        and path.is_relative_to(SCRATCH),
        f"Unexpected protected source: {path}"
    )

    digest = sha(path)

    if expected is not None:
        require(
            digest == expected,
            f"Source checksum differs: {path}"
        )

    if path in protected:
        require(
            protected[path] == digest,
            f"Protected source changed: {path}"
        )

    protected[path] = digest

    return path


def checkpoint(folder, status):

    path = protect(folder / "validation.json")

    report = read(path)

    require(
        report["status"] == status
        and report["published_commit"] == BASE,
        f"Unexpected historical checkpoint: {folder}"
    )

    return report


def verified(folder, manifest, relative):

    path = (folder / relative).resolve()

    require(
        path.is_relative_to(folder),
        "Source escapes checkpoint directory"
    )

    return protect(
        path,
        manifest["output_checksums"][relative]
    )


def bools(values):

    text = values.astype(str).str.lower()

    require(
        text.isin(["true", "false"]).all(),
        "Unexpected Boolean field"
    )

    return text.eq("true")


def bh(p):

    p = np.asarray(p, dtype=float)

    require(
        np.isfinite(p).all()
        and np.all((p >= 0) & (p <= 1)),
        "Invalid BH input"
    )

    order = np.argsort(p, kind="stable")

    q = p[order] * len(p) / np.arange(
        1, len(p)+1
    )

    q = np.minimum.accumulate(q[::-1])[::-1]

    result = np.empty_like(p)
    result[order] = np.minimum(q, 1)

    return result


def centered_rank(values):

    values = np.asarray(values, dtype=float)

    require(
        np.isfinite(values).all()
        and len(values) >= 2,
        "Invalid ranking universe"
    )

    return (
        2 * (rankdata(values, method="average") - 1)
        / (len(values)-1)
        - 1
    )


def finite_spearman(a, b):

    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)

    good = np.isfinite(a) & np.isfinite(b)

    if (
        good.sum() < 3
        or np.ptp(a[good]) == 0
        or np.ptp(b[good]) == 0
    ):
        return np.nan

    return float(
        spearmanr(a[good], b[good]).statistic
    )


guard()

require(
    RUN.is_relative_to(SCRATCH)
    and not (RUN/"validation.json").exists(),
    "Unexpected or completed checkpoint"
)


print("\n===== 1. VERIFY MILESTONE V PUBLICATION =====")

publication = read(protect(
    RELEASE / "publication_receipt.json"
))

require(
    publication["status"] == "milestone_V_published"
    and publication["commit"] == HEAD
    and publication["remote_commit"] == HEAD
    and publication["repository_clean"]
    and not publication["human_data_files_published"],
    "Milestone V publication differs"
)

protect(
    RELEASE/"validation.json",
    publication["release_manifest_sha256"]
)

print("PASS: Published Milestone V verified.")


print("\n===== 2. VERIFY UPSTREAM ANALYTICAL SOURCES =====")

de = checkpoint(
    DE,
    "real_synovial_exploratory_expression_review_ready"
)

pb = checkpoint(
    PB,
    "real_synovial_pseudobulk_review_ready"
)

integration = checkpoint(
    INTEGRATION,
    "real_synovial_cross_transcriptomic_integration_review_ready"
)

require(
    de["total_expression_designs"] == 31
    and de["method_specific_analyses"] == 93
    and integration["unique_candidate_genes"] == 458
    and integration["stringent_cross_study_gene_candidates"] == 0,
    "Unexpected previous analysis inventory"
)

genes = table(verified(
    PB, pb, "gene_inventory.tsv"
))

jobs = table(verified(
    DE, de, "expression_job_inventory.tsv"
))

matched = table(verified(
    DE, de, "matched_fit_inventory.tsv"
))

designs = table(verified(
    PB, pb, "expression_design_inventory.tsv"
))

bulk = table(verified(
    INTEGRATION,
    integration,
    "harmonised_bulk_primary_results.tsv.gz"
))

candidates = table(verified(
    INTEGRATION,
    integration,
    "cross_study_candidate_gene_priority.tsv"
))

require(
    len(genes) == 33538
    and genes["gene_id"].is_unique
    and len(jobs) == 31
    and jobs["job_id"].is_unique
    and len(matched) == 21
    and not matched.duplicated(
        ["annotation", "arm"]
    ).any()
    and len(designs) == 28,
    "Unexpected source dimensions"
)

jobs = jobs.set_index("job_id")
designs = designs.set_index("design_id")

print("PASS: All historical statistical inputs verified.")


print("\n===== 3. ACQUIRE FROZEN HUMAN COLLECTRI REFERENCE =====")

reference = RUN / "reference/collectri_human.tsv"
reference_manifest = RUN / "reference/provenance.json"

url = (
    "https://omnipathdb.org/interactions"
    "?datasets=collectri"
    "&organisms=9606"
    "&genesymbols=yes"
    "&fields=sources,references"
    "&loops=yes"
    "&license=academic"
    "&format=tsv"
)

if reference_manifest.exists():

    evidence = read(reference_manifest)

    require(
        evidence["url"] == url
        and sha(reference) == evidence["sha256"],
        "Frozen reference checksum differs"
    )

else:

    temporary = reference.with_suffix(".download")

    subprocess.run(
        [
            "curl",
            "--fail",
            "--location",
            "--retry", "2",
            "--max-time", "180",
            "--silent",
            "--show-error",
            "--output", str(temporary),
            url
        ],
        check=True
    )

    probe = table(temporary)

    required = {
        "source",
        "target",
        "source_genesymbol",
        "target_genesymbol",
        "is_stimulation",
        "is_inhibition"
    }

    require(
        required.issubset(probe.columns)
        and len(probe) >= 1000,
        "Unexpected CollecTRI reference response"
    )

    temporary.replace(reference)

    write(reference_manifest, {
        "resource": "CollecTRI via OmniPath",
        "organism_taxonomy": 9606,
        "url": url,
        "retrieved_utc": datetime.now(
            timezone.utc
        ).isoformat(),
        "sha256": sha(reference),
        "reference_rows": len(probe),
        "reference_citation":
            "10.1093/nar/gkad841",
        "license_query": "academic",
        "redistribution_approved": False
    })

network = table(reference)

print("Reference rows:", len(network))
print("Reference SHA256:", sha(reference))

print("PASS: Human regulatory reference frozen.")


print("\n===== 4. HARMONISE SIGNED REGULATORY INTERACTIONS =====")

mapping = genes[[
    "gene_id",
    "gene_symbol"
]].dropna().copy()

mapping["gene_symbol"] = (
    mapping["gene_symbol"].astype(str).str.strip()
)

mapping = mapping[
    mapping["gene_symbol"].ne("")
]

ambiguous_symbols = set(
    mapping.loc[
        mapping["gene_symbol"].duplicated(
            keep=False
        ),
        "gene_symbol"
    ]
)

mapping = mapping[
    ~mapping["gene_symbol"].isin(
        ambiguous_symbols
    )
].copy()

require(
    mapping["gene_symbol"].is_unique
    and mapping["gene_id"].is_unique,
    "Ambiguous gene symbols remain"
)

symbol_to_gene = mapping.set_index(
    "gene_symbol"
)["gene_id"]

def binary(values):

    text = values.astype(str).str.lower()

    require(
        text.isin([
            "0", "1", "true", "false"
        ]).all(),
        "Unexpected interaction sign encoding"
    )

    return text.isin(["1", "true"])


stim = binary(network["is_stimulation"])
inhib = binary(network["is_inhibition"])

# Retain unambiguous, signed, single-protein
# TF interactions only.
# Complexes and unsigned/conflicting edges
# are deliberately excluded.

edge_review = pd.DataFrame({
    "regulator_id": network["source"],
    "regulator_symbol":
        network["source_genesymbol"],
    "target_symbol":
        network["target_genesymbol"],
    "stimulation": stim,
    "inhibition": inhib,
    "source_complex":
        network["source"].astype(str).str.contains(
            "COMPLEX", case=False
        )
})

edge_review["target_gene_id"] = (
    edge_review["target_symbol"].map(
        symbol_to_gene
    )
)

edge_review["regulator_gene_id"] = (
    edge_review["regulator_symbol"].map(
        symbol_to_gene
    )
)

edge_review["eligible_initial"] = (
    (stim != inhib)
    & ~edge_review["source_complex"]
    & edge_review["target_gene_id"].notna()
    & edge_review["regulator_gene_id"].notna()
    & (
        edge_review["target_gene_id"]
        != edge_review["regulator_gene_id"]
    )
)

edges = edge_review[
    edge_review["eligible_initial"]
].copy()

edges["mor"] = np.where(
    edges["stimulation"], 1, -1
)

edges = edges[[
    "regulator_symbol",
    "regulator_gene_id",
    "target_symbol",
    "target_gene_id",
    "mor"
]].drop_duplicates()

key = [
    "regulator_gene_id",
    "target_gene_id"
]

conflicts = edges.groupby(key)["mor"].nunique()

conflicts = conflicts[conflicts > 1]

conflict_keys = set(conflicts.index)

keep = [
    (a, b) not in conflict_keys
    for a, b in zip(
        edges["regulator_gene_id"],
        edges["target_gene_id"]
    )
]

edges = edges.loc[keep].sort_values(key)

require(
    not edges.duplicated(key).any()
    and len(edges) >= 1000,
    "Insufficient unambiguous signed regulatory edges"
)

save(
    edge_review,
    "reference/interaction_mapping_review.tsv.gz"
)

save(
    edges,
    "reference/eligible_signed_regulatory_edges.tsv.gz"
)

regulons = {
    tf: frame.set_index("target_gene_id")["mor"]
    for tf, frame in edges.groupby(
        "regulator_symbol",
        sort=True
    )
}

reference_summary = {
    "original_interaction_records": len(network),
    "eligible_unique_signed_edges": len(edges),
    "regulators_with_mapped_edges": len(regulons),
    "ambiguous_atlas_gene_symbols_excluded":
        len(ambiguous_symbols),
    "conflicting_signed_pairs_excluded":
        len(conflicts),
    "complex_interactions_excluded": int(
        edge_review["source_complex"].sum()
    ),
    "mapping_policy":
        "exact_unique_atlas_gene_symbol_to_Ensembl"
}

write(
    RUN/"reference_mapping_summary.json",
    reference_summary
)

print(json.dumps(reference_summary, indent=2))


print("\n===== 5. BUILD NATIVE AND MATCHED REGULATORY DESIGNS =====")

source_results = {}
source_counts = {}
source_meta = {}

needed_jobs = sorted(
    set(matched["matched_job_id"])
    | {f"B2__{lineage}" for lineage in PRIMARY}
)

for job_id in needed_jobs:

    result = table(verified(
        DE,
        de,
        f"fits/{job_id}/integrated_gene_results.tsv.gz"
    ))

    require(
        len(result) == 33538
        and result["gene_id"].is_unique
        and result["gene_id"].tolist()
            == genes["gene_id"].tolist(),
        f"Gene inventory differs: {job_id}"
    )

    retained = bools(
        result["retained_by_common_filter"]
    )

    require(
        np.isfinite(
            result.loc[
                retained,
                "edgeR_signed_rank_statistic"
            ]
        ).all()
        and np.isfinite(
            result.loc[
                retained,
                "limma_t"
            ]
        ).all(),
        "Invalid expression ranking"
    )

    source_results[job_id] = (
        result.loc[retained]
        .set_index("gene_id")
    )

    job = jobs.loc[job_id]

    source_design = designs.loc[
        job["source_design"]
    ]

    counts_path = verified(
        PB,
        pb,
        source_design["matrix_path"]
    )

    meta_path = verified(
        PB,
        pb,
        source_design["sample_metadata_path"]
    )

    meta = table(meta_path).set_index(
        "sample_accession"
    )

    samples = str(
        job["sample_names"]
    ).split(";")

    require(
        len(samples) == len(set(samples))
        and set(samples).issubset(meta.index),
        "Invalid selected sample membership"
    )

    raw = table(counts_path)

    require(
        raw["gene_id"].tolist()
            == genes["gene_id"].tolist(),
        "Raw matrix gene identity differs"
    )

    raw = raw.set_index("gene_id")[samples]

    require(
        np.issubdtype(
            raw.to_numpy().dtype,
            np.integer
        )
        and raw.ge(0).all().all(),
        "Invalid raw pseudobulk counts"
    )

    np.testing.assert_array_equal(
        raw.sum(axis=0),
        meta.loc[samples, "library_size"]
    )

    source_counts[job_id] = raw
    source_meta[job_id] = meta.loc[samples]

plans = []

for lineage in PRIMARY:

    primary_id = f"B2__{lineage}"

    plans.append({
        "analysis_id": f"native__{lineage}",
        "annotation": lineage,
        "arm": "B2",
        "scope": "native_primary",
        "source_job": primary_id,
        "universe": sorted(
            source_results[primary_id].index
        )
    })

    local = matched[
        matched["annotation"] == lineage
    ].set_index("arm").loc[ARMS]

    job_ids = local["matched_job_id"].tolist()

    common = set.intersection(*[
        set(source_results[x].index)
        for x in job_ids
    ])

    require(
        len(common) >= 100
        and local["sample_accessions"].nunique() == 1,
        "Matched sample or gene inventory differs"
    )

    for arm, job_id in zip(ARMS, job_ids):

        require(
            list(source_meta[job_id].index)
            == list(
                source_meta[job_ids[0]].index
            ),
            "Matched sample order differs"
        )

        plans.append({
            "analysis_id":
                f"common__{arm}__{lineage}",
            "annotation": lineage,
            "arm": arm,
            "scope": "matched_common",
            "source_job": job_id,
            "universe": sorted(common)
        })

require(
    len(plans) == 24,
    "Unexpected regulatory design inventory"
)

configuration = {
    "published_base_commit": HEAD,
    "source_program_sha256": sha(Path(__file__)),
    "reference_sha256": sha(reference),
    "reference_provenance_sha256":
        sha(reference_manifest),
    "eligible_edges_sha256":
        sha(RUN/"reference/eligible_signed_regulatory_edges.tsv.gz"),
    "protected_inputs": {
        str(p.relative_to(ROOT)): digest
        for p, digest in protected.items()
    },
    "minimum_regulon_targets": MIN_TARGETS,
    "primary_lineages": PRIMARY,
    "plans": plans,
    "sample_score":
        "mean_signed_within_sample_gene_percentile",
    "test":
        "two_sided_exact_sample_label_permutation",
    "statistic":
        "difference_in_equal_sample_mean_regulon_score",
    "multiple_testing":
        "BH_within_each_regulatory_design",
    "primary_supplementary_BH":
        "pooled_across_three_native_designs",
    "clinical_adjustment": False,
    "causal_network_inference": False,
    "direct_TF_binding_established": False
}

config_path = RUN/"configuration.json"

if config_path.exists():

    require(
        read(config_path) == configuration,
        "Resume configuration differs"
    )

else:

    write(config_path, configuration)

config_sha = sha(config_path)

save(
    pd.DataFrame([
        {
            **{
                k: v for k, v in plan.items()
                if k != "universe"
            },
            "universe_genes": len(plan["universe"])
        }
        for plan in plans
    ]),
    "regulatory_design_inventory.tsv"
)

print("PASS: Three native primary designs.")
print("PASS: Twenty-one matched common-universe designs.")


print("\n===== 6. EXPLORATORY REGULATORY ANALYSIS APPROVAL =====")

approval_path = RUN/"approval_review.json"

if approval_path.exists():

    approval = read(approval_path)

    require(
        approval["configuration_sha256"] == config_sha
        and approval["approved"],
        "Existing regulatory approval differs"
    )

else:

    print("""
This workflow estimates relative regulatory signatures.

It does not directly measure transcription-factor activity,
protein abundance, chromatin binding or enhancer activity.

Sample-label tests assume exchangeability and independent
patient-associated samples. These assumptions remain
unverified clinically.

Approval is limited to exploratory RA versus PsA
regulatory-signature analysis.

It does not authorise publication or causal claims.
""")

    phrase = "APPROVE EXPLORATORY REGULATORY ANALYSIS"

    print("Enter exactly:")
    print(phrase)

    with open("/dev/tty", "r") as terminal:
        print("Approval: ", end="", flush=True)
        entered = terminal.readline().strip()

    require(
        entered == phrase,
        "Regulatory analysis not approved"
    )

    write(approval_path, {
        "approved": True,
        "approval_phrase": entered,
        "approval_utc": datetime.now(
            timezone.utc
        ).isoformat(),
        "configuration_sha256": config_sha,
        "publication_approved": False
    })


print("\n===== 7. VALIDATE STATISTICAL HELPERS =====")

np.testing.assert_allclose(
    bh([.01, .04, .03, .002]),
    [.02, .04, .04, .008],
    atol=1e-12
)

np.testing.assert_allclose(
    centered_rank([1, 2, 3]),
    [-1, 0, 1]
)

np.testing.assert_allclose(
    centered_rank([0, 0, 0]),
    [0, 0, 0]
)

print("PASS: BH and rank-scoring fixtures.")


print("\n===== 8. EXECUTE ALL 24 REGULATORY ANALYSES =====")

results = []
sample_scores = []
omission_records = []
coverage_records = []

for ordinal, plan in enumerate(plans, 1):

    identifier = plan["analysis_id"]
    job_id = plan["source_job"]

    universe = plan["universe"]
    universe_set = set(universe)

    raw = source_counts[job_id].loc[universe]
    meta = source_meta[job_id]

    samples = raw.columns.tolist()

    observed = (
        meta["disease_group"].to_numpy() == "RA"
    )

    require(
        set(meta["disease_group"]) == {"RA", "PsA"}
        and observed.sum() >= 3
        and (~observed).sum() >= 3,
        "Unexpected regulatory sample inventory"
    )

    # Rank genes independently within each sample.
    # Positive linear library scaling would not
    # alter these within-sample ranks.
    # Depth and zero-count sensitivity remain.

    rank_matrix = pd.DataFrame(
        np.column_stack([
            centered_rank(raw[sample])
            for sample in samples
        ]),
        index=universe,
        columns=samples
    )

    expression = source_results[
        job_id
    ].loc[universe]

    edge_rank = pd.Series(
        centered_rank(
            expression["edgeR_signed_rank_statistic"]
        ),
        index=universe
    )

    limma_rank = pd.Series(
        centered_rank(expression["limma_t"]),
        index=universe
    )

    allocations = np.zeros(
        (
            len(list(combinations(
                range(len(samples)),
                int(observed.sum())
            ))),
            len(samples)
        ),
        dtype=bool
    )

    for i, allocation in enumerate(
        combinations(
            range(len(samples)),
            int(observed.sum())
        )
    ):

        allocations[i, list(allocation)] = True

    local = []

    for tf, reference_targets in regulons.items():

        targets = sorted(
            set(reference_targets.index)
            & universe_set
        )

        coverage_records.append({
            "analysis_id": identifier,
            "regulator": tf,
            "reference_targets":
                len(reference_targets),
            "represented_targets": len(targets),
            "coverage_fraction":
                len(targets)/len(reference_targets),
            "eligible": len(targets) >= MIN_TARGETS
        })

        if len(targets) < MIN_TARGETS:
            continue

        weights = reference_targets.loc[
            targets
        ].to_numpy(dtype=float)

        require(
            np.all(np.abs(weights) == 1),
            "Invalid signed target weight"
        )

        score = (
            weights
            @ rank_matrix.loc[targets].to_numpy()
            / len(targets)
        )

        effect = float(
            score[observed].mean()
            - score[~observed].mean()
        )

        permuted = (
            allocations.astype(float) @ score
            / observed.sum()
            - (~allocations).astype(float) @ score
            / (~observed).sum()
        )

        pvalue = float(
            np.mean(
                np.abs(permuted)
                >= abs(effect)-1e-12
            )
        )

        edge_score = float(
            weights @ edge_rank.loc[targets]
            / len(targets)
        )

        limma_score = float(
            weights @ limma_rank.loc[targets]
            / len(targets)
        )

        for sample, value in zip(samples, score):

            sample_scores.append({
                "analysis_id": identifier,
                "annotation": plan["annotation"],
                "arm": plan["arm"],
                "scope": plan["scope"],
                "regulator": tf,
                "sample_accession": sample,
                "disease_group":
                    meta.loc[sample, "disease_group"],
                "regulatory_signature_score":
                    float(value)
            })

        omissions = []

        for j, sample in enumerate(samples):

            keep = np.arange(len(samples)) != j

            omitted_effect = float(
                score[keep & observed].mean()
                - score[keep & ~observed].mean()
            )

            omissions.append(omitted_effect)

            omission_records.append({
                "analysis_id": identifier,
                "regulator": tf,
                "omitted_sample": sample,
                "full_effect": effect,
                "omitted_effect": omitted_effect,
                "absolute_change":
                    abs(omitted_effect-effect),
                "direction_preserved":
                    np.sign(effect)
                    == np.sign(omitted_effect)
            })

        local.append({
            "analysis_id": identifier,
            "source_job": job_id,
            "annotation": plan["annotation"],
            "arm": plan["arm"],
            "scope": plan["scope"],
            "regulator": tf,
            "target_count": len(targets),
            "universe_genes": len(universe),
            "RA_samples": int(observed.sum()),
            "PsA_samples": int((~observed).sum()),
            "RA_mean_score":
                float(score[observed].mean()),
            "PsA_mean_score":
                float(score[~observed].mean()),
            "RA_minus_PsA_score": effect,
            "exact_permutation_pvalue": pvalue,
            "permutation_allocations":
                len(allocations),
            "edgeR_signed_rank_support":
                edge_score,
            "limma_signed_rank_support":
                limma_score,
            "all_methods_direction_agree": (
                np.sign(effect)
                == np.sign(edge_score)
                == np.sign(limma_score)
                and effect != 0
            ),
            "minimum_omission_effect":
                min(omissions),
            "maximum_omission_effect":
                max(omissions),
            "maximum_absolute_omission_change":
                max(
                    abs(x-effect)
                    for x in omissions
                ),
            "all_omission_directions_preserved": (
                effect != 0
                and all(
                    np.sign(x) == np.sign(effect)
                    for x in omissions
                )
            )
        })

    local = pd.DataFrame(local)

    require(
        len(local) > 0
        and local["regulator"].is_unique,
        "No eligible regulatory signatures"
    )

    local["FDR"] = bh(
        local["exact_permutation_pvalue"]
    )

    results.append(local)

    print(
        f"PASS: {ordinal}/24 {identifier}"
        f" | regulators={len(local)}"
        f" | FDR<0.05={local['FDR'].lt(ALPHA).sum()}"
    )

results = pd.concat(
    results, ignore_index=True
)

samples = pd.DataFrame(sample_scores)
omissions = pd.DataFrame(omission_records)
coverage = pd.DataFrame(coverage_records)

require(
    results["analysis_id"].nunique() == 24
    and not results.duplicated(
        ["analysis_id", "regulator"]
    ).any(),
    "Incomplete regulatory analysis inventory"
)

for _, frame in results.groupby("analysis_id"):

    np.testing.assert_allclose(
        frame["FDR"],
        bh(frame["exact_permutation_pvalue"]),
        atol=1e-13,
        rtol=1e-10
    )

save(results, "all_regulatory_results.tsv.gz")
save(samples, "sample_regulatory_scores.tsv.gz")
save(omissions, "regulatory_omission_effects.tsv.gz")
save(coverage, "regulatory_reference_coverage.tsv.gz")


print("\n===== 9. PRIMARY MULTIPLE TESTING AND ROBUSTNESS =====")

primary = results[
    results["scope"] == "native_primary"
].copy()

primary["pooled_primary_FDR"] = bh(
    primary["exact_permutation_pvalue"]
)

common = results[
    results["scope"] == "matched_common"
].copy()

robustness_rows = []
concordance_rows = []

for lineage in PRIMARY:

    local = common[
        common["annotation"] == lineage
    ]

    reference_frame = local[
        local["arm"] == "B2"
    ].set_index("regulator")

    wide = local.pivot(
        index="regulator",
        columns="arm",
        values="RA_minus_PsA_score"
    ).reindex(columns=ARMS)

    wide_q = local.pivot(
        index="regulator",
        columns="arm",
        values="FDR"
    ).reindex(columns=ARMS)

    require(
        not wide.isna().any().any()
        and not wide_q.isna().any().any(),
        "Common-universe regulator eligibility differs"
    )

    for tf, record in wide.iterrows():

        ref = record["B2"]

        same = (
            np.sign(record.to_numpy())
            == np.sign(ref)
        ) & (ref != 0)

        robustness_rows.append({
            "annotation": lineage,
            "regulator": tf,
            "common_B2_effect": ref,
            "common_B2_FDR":
                wide_q.loc[tf, "B2"],
            "same_direction_arms": int(
                same.sum()
            ),
            "significant_same_direction_arms": int(
                (
                    same
                    & wide_q.loc[tf].lt(ALPHA)
                    .to_numpy()
                ).sum()
            ),
            "all_seven_directions_agree":
                bool(same.all()),
            "minimum_effect":
                float(record.min()),
            "maximum_effect":
                float(record.max())
        })

    for arm in ARMS:

        if arm == "B2":
            continue

        concordance_rows.append({
            "annotation": lineage,
            "alternative_arm": arm,
            "common_regulators": len(wide),
            "spearman_effect_concordance":
                finite_spearman(
                    wide["B2"],
                    wide[arm]
                ),
            "direction_agreement_fraction":
                float(
                    (
                        np.sign(wide["B2"])
                        == np.sign(wide[arm])
                    ).mean()
                )
        })

robustness = pd.DataFrame(robustness_rows)
concordance = pd.DataFrame(concordance_rows)

require(
    len(concordance) == 18,
    "Incomplete annotation sensitivity"
)

primary = primary.merge(
    robustness,
    on=["annotation", "regulator"],
    how="left",
    validate="one_to_one"
)

primary["native_common_direction_agreement"] = (
    np.sign(primary["RA_minus_PsA_score"])
    == np.sign(primary["common_B2_effect"])
)

primary["direction_robust_signature"] = (
    primary["all_methods_direction_agree"]
    & primary["all_omission_directions_preserved"]
    & primary["all_seven_directions_agree"].eq(True)
    & primary["native_common_direction_agreement"]
)

primary["FDR_supported_robust_signature"] = (
    primary["FDR"].lt(ALPHA)
    & primary["direction_robust_signature"]
)

save(primary, "primary_regulatory_evidence.tsv")
save(robustness, "regulatory_annotation_robustness.tsv")
save(concordance, "regulatory_annotation_concordance.tsv")

save(
    primary[
        primary["FDR_supported_robust_signature"]
    ],
    "FDR_supported_robust_regulators.tsv"
)


print("\n===== 10. BULK-SINGLE-CELL REGULATORY TRIANGULATION =====")

bulk = bulk[
    np.isfinite(bulk["bulk_signed_QLF"])
].set_index("gene_id")

require(
    bulk.index.is_unique,
    "Duplicate bulk stable identifiers"
)

cross_rows = []

for lineage in PRIMARY:

    source = source_results[
        f"B2__{lineage}"
    ]

    common_genes = sorted(
        set(source.index)
        & set(bulk.index)
    )

    require(
        len(common_genes) >= 100,
        "Insufficient shared expression universe"
    )

    bulk_rank = pd.Series(
        centered_rank(
            bulk.loc[
                common_genes,
                "bulk_signed_QLF"
            ]
        ),
        index=common_genes
    )

    sc_rank = pd.Series(
        centered_rank(
            source.loc[
                common_genes,
                "edgeR_signed_rank_statistic"
            ]
        ),
        index=common_genes
    )

    for tf, reference_targets in regulons.items():

        targets = sorted(
            set(reference_targets.index)
            & set(common_genes)
        )

        if len(targets) < MIN_TARGETS:
            continue

        weights = reference_targets.loc[
            targets
        ].to_numpy()

        a = float(
            weights @ bulk_rank.loc[targets]
            / len(targets)
        )

        b = float(
            weights @ sc_rank.loc[targets]
            / len(targets)
        )

        cross_rows.append({
            "annotation": lineage,
            "regulator": tf,
            "common_target_genes": len(targets),
            "common_universe_genes":
                len(common_genes),
            "bulk_RA_HC_signed_rank_score": a,
            "single_cell_RA_PsA_signed_rank_score": b,
            "same_direction": (
                np.sign(a) == np.sign(b)
                and a != 0
            ),
            "same_contrast_replication": False
        })

cross = pd.DataFrame(cross_rows)

require(
    not cross.empty,
    "No shared regulatory signatures"
)

cross_summary = []

for lineage, frame in cross.groupby("annotation"):

    cross_summary.append({
        "annotation": lineage,
        "shared_regulators": len(frame),
        "spearman_concordance":
            finite_spearman(
                frame["bulk_RA_HC_signed_rank_score"],
                frame["single_cell_RA_PsA_signed_rank_score"]
            ),
        "same_direction_fraction":
            float(frame["same_direction"].mean())
    })

cross_summary = pd.DataFrame(cross_summary)

save(cross, "cross_study_regulatory_evidence.tsv")
save(cross_summary, "cross_study_regulatory_summary.tsv")


print("\n===== 11. MAP REGULATORY CONNECTIONS TO CANDIDATE GENES =====")

candidate_edges = candidates.merge(
    edges,
    left_on="gene_id",
    right_on="target_gene_id",
    how="inner",
    validate="many_to_many"
)

candidate_edges = candidate_edges.merge(
    primary[[
        "annotation",
        "regulator",
        "RA_minus_PsA_score",
        "FDR",
        "direction_robust_signature",
        "FDR_supported_robust_signature"
    ]],
    left_on=[
        "annotation",
        "regulator_symbol"
    ],
    right_on=[
        "annotation",
        "regulator"
    ],
    how="inner",
    validate="many_to_one"
)

candidate_edges[
    "predicted_target_direction_agrees"
] = (
    np.sign(
        candidate_edges["mor"]
        * candidate_edges["RA_minus_PsA_score"]
    )
    == np.sign(
        candidate_edges["single_cell_log2FC"]
    )
) & candidate_edges[
    "single_cell_log2FC"
].ne(0)

candidate_edges[
    "direction_robust_regulatory_connection"
] = (
    candidate_edges["direction_robust_signature"]
    & candidate_edges[
        "predicted_target_direction_agrees"
    ]
)

candidate_edges[
    "experimentally_validated_regulation"
] = False

candidate_edges[
    "validated_therapeutic_target"
] = False

save(
    candidate_edges,
    "candidate_gene_regulatory_connections.tsv.gz"
)

save(
    candidate_edges[
        candidate_edges[
            "direction_robust_regulatory_connection"
        ]
    ],
    "direction_robust_candidate_connections.tsv"
)

print("Candidate regulatory connections:",
      len(candidate_edges))

print(
    "Direction-robust candidate connections:",
    int(
        candidate_edges[
            "direction_robust_regulatory_connection"
        ].sum()
    )
)


print("\n===== 12. GENERATE PRIMARY SCIENTIFIC SUMMARY =====")

summary = primary.groupby(
    "annotation",
    as_index=False
).agg(
    regulators_tested=("regulator", "size"),
    FDR_discoveries=(
        "FDR",
        lambda x: int(x.lt(ALPHA).sum())
    ),
    pooled_FDR_discoveries=(
        "pooled_primary_FDR",
        lambda x: int(x.lt(ALPHA).sum())
    ),
    direction_robust_signatures=(
        "direction_robust_signature",
        "sum"
    ),
    FDR_supported_robust_signatures=(
        "FDR_supported_robust_signature",
        "sum"
    )
)

save(summary, "primary_regulatory_summary.tsv")

print(summary.to_string(index=False))
print(cross_summary.to_string(index=False))


print("\n===== 13. GENERATE FIVE SCIENTIFIC FIGURES =====")

def finish(fig, name):

    fig.tight_layout()

    fig.savefig(
        RUN/"figures"/name,
        dpi=200,
        bbox_inches="tight"
    )

    plt.close(fig)


# Figure 1: top native regulatory signatures.

fig, axes = plt.subplots(
    1, 3,
    figsize=(17, 8)
)

for ax, lineage in zip(axes, PRIMARY):

    frame = primary[
        primary["annotation"] == lineage
    ].copy()

    frame["absolute_effect"] = frame[
        "RA_minus_PsA_score"
    ].abs()

    frame = frame.sort_values(
        ["FDR", "absolute_effect"],
        ascending=[True, False]
    ).head(20)

    y = np.arange(len(frame))

    ax.barh(
        y,
        frame["RA_minus_PsA_score"],
        color=np.where(
            frame["FDR"].lt(ALPHA),
            "#4879bd",
            "#aaaaaa"
        )
    )

    ax.set_yticks(
        y,
        frame["regulator"],
        fontsize=8
    )

    ax.invert_yaxis()
    ax.axvline(0, color="black", linewidth=.6)
    ax.set_xlabel("RA minus PsA relative score")
    ax.set_title(lineage)

fig.suptitle(
    "Primary signed regulatory signatures"
)

finish(fig, "primary_regulatory_signatures.png")


# Figure 2: annotation effect concordance.

matrix = concordance.pivot(
    index="annotation",
    columns="alternative_arm",
    values="spearman_effect_concordance"
).reindex(index=PRIMARY)

fig, ax = plt.subplots(figsize=(10, 5))

image = ax.imshow(
    np.ma.masked_invalid(matrix.to_numpy()),
    aspect="auto",
    cmap="RdBu_r",
    vmin=-1,
    vmax=1
)

ax.set_xticks(
    range(len(matrix.columns)),
    matrix.columns
)

ax.set_yticks(
    range(len(matrix.index)),
    matrix.index
)

for i in range(len(matrix.index)):
    for j in range(len(matrix.columns)):

        value = matrix.iloc[i, j]

        ax.text(
            j, i,
            f"{value:.2f}" if pd.notna(value) else "NA",
            ha="center",
            va="center"
        )

fig.colorbar(
    image,
    ax=ax,
    label="Spearman correlation"
)

ax.set_title(
    "Matched annotation regulatory concordance"
)

finish(fig, "regulatory_annotation_concordance.png")


# Figure 3: bulk versus single-cell score.

fig, axes = plt.subplots(
    1, 3,
    figsize=(15, 5)
)

for ax, lineage in zip(axes, PRIMARY):

    frame = cross[
        cross["annotation"] == lineage
    ]

    ax.scatter(
        frame["bulk_RA_HC_signed_rank_score"],
        frame["single_cell_RA_PsA_signed_rank_score"],
        s=9,
        alpha=.35
    )

    ax.axhline(0, color="grey", linestyle="--")
    ax.axvline(0, color="grey", linestyle="--")

    ax.set_xlabel("Bulk RA versus HC")
    ax.set_ylabel("Single-cell RA versus PsA")
    ax.set_title(lineage)

fig.suptitle(
    "Descriptive cross-study regulatory concordance"
)

finish(fig, "cross_study_regulatory_concordance.png")


# Figure 4: primary score heatmap.

selected = primary.copy()

selected["absolute_effect"] = selected[
    "RA_minus_PsA_score"
].abs()

selected = (
    selected.sort_values(
        "absolute_effect",
        ascending=False
    )["regulator"]
    .drop_duplicates()
    .head(30)
    .tolist()
)

matrix = primary.pivot(
    index="regulator",
    columns="annotation",
    values="RA_minus_PsA_score"
).reindex(
    index=selected,
    columns=PRIMARY
)

fig, ax = plt.subplots(figsize=(8, 11))

values = matrix.to_numpy(dtype=float)

finite = np.abs(values[np.isfinite(values)])

vmax = max(
    .001,
    float(finite.max())
)

image = ax.imshow(
    np.ma.masked_invalid(values),
    aspect="auto",
    cmap="RdBu_r",
    vmin=-vmax,
    vmax=vmax
)

ax.set_xticks(
    range(3),
    PRIMARY,
    rotation=30,
    ha="right"
)

ax.set_yticks(
    range(len(selected)),
    selected,
    fontsize=8
)

fig.colorbar(
    image,
    ax=ax,
    label="Relative score difference"
)

ax.set_title(
    "Cross-lineage regulatory signature context"
)

finish(fig, "primary_regulatory_heatmap.png")


# Figure 5: candidate regulatory network inventory.

supported = candidate_edges[
    candidate_edges[
        "direction_robust_regulatory_connection"
    ]
]

counts = supported.groupby(
    "regulator_symbol"
)["target_gene_id"].nunique().sort_values(
    ascending=False
).head(25)

fig, ax = plt.subplots(figsize=(10, 9))

if len(counts):

    ax.barh(
        np.arange(len(counts)),
        counts.to_numpy()
    )

    ax.set_yticks(
        np.arange(len(counts)),
        counts.index
    )

    ax.invert_yaxis()

else:

    ax.text(
        .5, .5,
        "No direction-robust candidate connections",
        transform=ax.transAxes,
        ha="center",
        va="center"
    )

ax.set_xlabel(
    "Unique pathway-supported candidate target genes"
)

ax.set_title(
    "Prior-knowledge regulatory connections"
)

finish(fig, "candidate_regulatory_connections.png")


print("\n===== 14. FINAL RESEARCH INTEGRITY AUDIT =====")

require(
    len(summary) == 3
    and len(cross_summary) == 3
    and len(concordance) == 18
    and len(list(
        (RUN/"figures").glob("*.png")
    )) == 5,
    "Incomplete functional genomics inventory"
)

require(
    len(samples)
    == int(
        (
            results["RA_samples"]
            + results["PsA_samples"]
        ).sum()
    )
    and len(samples) == len(omissions),
    "Incomplete sample score or omission records"
)

require(
    not samples.duplicated([
        "analysis_id",
        "regulator",
        "sample_accession"
    ]).any(),
    "Duplicate sample-level regulatory records"
)

require(
    not omissions.duplicated([
        "analysis_id",
        "regulator",
        "omitted_sample"
    ]).any(),
    "Duplicate omission records"
)

for path, digest in protected.items():

    require(
        sha(path) == digest,
        f"Protected input changed: {path}"
    )

require(
    sha(reference) ==
        configuration["reference_sha256"],
    "Regulatory reference changed"
)

guard()

write(
    RUN/"protected_input_checksums.json",
    {
        str(path.relative_to(ROOT)): digest
        for path, digest in protected.items()
    }
)

report = {
    "status":
        "real_synovial_functional_genomics_review_ready",

    "audit_utc": datetime.now(
        timezone.utc
    ).isoformat(),

    "published_commit": HEAD,

    "historical_analysis_base_commit": BASE,

    "reference_resource": "human_CollecTRI",

    "reference_sha256": sha(reference),

    **reference_summary,

    "native_primary_regulatory_designs": 3,
    "matched_regulatory_designs": 21,
    "total_regulatory_designs": 24,

    "regulator_design_records": len(results),

    "primary_regulator_records": len(primary),

    "sample_score_records": len(samples),

    "sample_omission_records": len(omissions),

    "primary_FDR_discoveries": int(
        primary["FDR"].lt(ALPHA).sum()
    ),

    "primary_pooled_FDR_discoveries": int(
        primary["pooled_primary_FDR"].lt(ALPHA).sum()
    ),

    "primary_direction_robust_signatures": int(
        primary["direction_robust_signature"].sum()
    ),

    "primary_FDR_supported_robust_signatures": int(
        primary[
            "FDR_supported_robust_signature"
        ].sum()
    ),

    "annotation_concordance_comparisons": 18,

    "cross_study_regulator_records": len(cross),

    "candidate_gene_regulatory_connections":
        len(candidate_edges),

    "direction_robust_candidate_connections":
        len(supported),

    "unique_candidate_genes_with_regulatory_connections":
        candidate_edges["gene_id"].nunique(),

    "scientific_figures_generated": 5,

    "protected_input_files": len(protected),

    "exploratory_regulatory_approval_recorded": True,

    "independent_donor_certification": False,

    "clinical_adjustment_performed": False,

    "direct_TF_activity_measured": False,

    "direct_TF_binding_verified": False,

    "de_novo_regulatory_network_inferred": False,

    "chromatin_accessibility_measured": False,

    "causal_regulatory_relationships_established": False,

    "same_contrast_independent_replication": False,

    "validated_therapeutic_targets": False,

    "external_reference_redistribution_approved": False,

    "human_data_uploaded_to_github": False,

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
    }
}

write(RUN/"validation.json", report)

print("\n===== FINAL PRIMARY REGULATORY SUMMARY =====")

print(summary.to_string(index=False))

print("\n===== TOP PRIMARY REGULATORY SIGNATURES =====")

top = primary.sort_values(
    ["annotation", "FDR", "exact_permutation_pvalue"]
).groupby(
    "annotation",
    group_keys=False
).head(10)

print(top[[
    "annotation",
    "regulator",
    "target_count",
    "RA_minus_PsA_score",
    "FDR",
    "pooled_primary_FDR",
    "direction_robust_signature"
]].to_string(index=False))

print("\n===== FINAL FUNCTIONAL GENOMICS SUMMARY =====")

print(json.dumps({
    k: v for k, v in report.items()
    if k != "output_checksums"
}, indent=2))

print("\nCheckpoint:", RUN)

print("============================================================")
print("COMPLETE CODE 19 PASSED")
print("HUMAN SIGNED REGULATORY REFERENCE VERIFIED")
print("ALL 24 REGULATORY DESIGNS COMPLETED")
print("SAMPLE-LEVEL PERMUTATION TESTS COMPLETED")
print("ANNOTATION AND SAMPLE SENSITIVITY COMPLETED")
print("BULK-SINGLE-CELL REGULATORY INTEGRATION COMPLETED")
print("CANDIDATE REGULATORY CONNECTIONS MAPPED")
print("NO CAUSAL OR VALIDATED TARGET CLAIMS")
print("NO HUMAN DATA UPLOADED TO GITHUB")
print("READY FOR CODE 20 - MULTI-OMICS INTEGRATION")
print("============================================================")

