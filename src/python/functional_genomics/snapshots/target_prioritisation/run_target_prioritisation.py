import hashlib
import json
import re
import subprocess
import sys
import time
import urllib.request
import urllib.error

from pathlib import Path
from datetime import datetime, timezone

import numpy as np
import pandas as pd

from scipy.stats import spearmanr

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


ROOT = Path.cwd().resolve()
RUN = Path(sys.argv[1]).resolve()
SCRATCH = ROOT / "scratch"

HEAD = "a11a74b478da72941260e9bfd7ae8681bd6416ca"
BASE = "d5ea58003751d3cc5bc9e145f0b1cdbd21d5f122"

MULTI = SCRATCH / "real-synovial-multiomics-KJ7N2qji"
REG = SCRATCH / "real-synovial-functional-genomics-Smts3YJW"
INTEGRATION = SCRATCH / "real-synovial-cross-transcriptomic-integration-pfkX8ibE"

API = "https://api.2612.platform.opentargets.org/graphql"

DISEASES = {
    "RA": "MONDO_0008383",
    "PsA": "MONDO_0011849"
}

EXPECTED_DISEASE_NAMES = {
    "RA": "rheumatoid arthritis",
    "PsA": "psoriatic arthritis"
}

BATCH_SIZE = 20
PAGE_SIZE = 200
TOP_N = 25

started = time.monotonic()
protected = {}


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def now():
    return datetime.now(timezone.utc).isoformat()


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
        "Repository state changed"
    )


def protect(path, expected=None):

    path = Path(path).resolve()

    require(
        path.is_file()
        and path.is_relative_to(SCRATCH),
        f"Invalid protected input: {path}"
    )

    digest = sha(path)

    if expected is not None:

        require(
            digest == expected,
            f"Input checksum differs: {path}"
        )

    if path in protected:

        require(
            protected[path] == digest,
            f"Protected file changed: {path}"
        )

    protected[path] = digest

    return path


def checkpoint(folder, status, commit):

    manifest = read(
        protect(folder / "validation.json")
    )

    require(
        manifest["status"] == status
        and manifest["published_commit"] == commit,
        f"Unexpected historical checkpoint: {folder}"
    )

    return manifest


def verified(folder, manifest, relative):

    path = (folder / relative).resolve()

    require(
        path.is_relative_to(folder),
        "Checkpoint path escapes source folder"
    )

    return protect(
        path,
        manifest["output_checksums"][relative]
    )


def bools(values):

    text = values.astype(str).str.lower()

    require(
        text.isin(
            ["true", "false", "1", "0"]
        ).all(),
        f"Invalid Boolean column: {values.name}"
    )

    return text.isin(["true", "1"])


guard()

require(
    RUN.is_relative_to(SCRATCH)
    and not (RUN / "validation.json").exists(),
    "Unexpected or completed checkpoint"
)


# ============================================================
# 1. VERIFY ALL COMPLETED UPSTREAM ANALYSES
# ============================================================

print("\n===== 1. VERIFY ALL UPSTREAM EVIDENCE =====")

multi = checkpoint(
    MULTI,
    "real_synovial_multiomics_evidence_review_ready",
    HEAD
)

reg = checkpoint(
    REG,
    "real_synovial_functional_genomics_review_ready",
    HEAD
)

integration = checkpoint(
    INTEGRATION,
    "real_synovial_cross_transcriptomic_integration_review_ready",
    BASE
)

require(
    multi["unique_candidate_genes"] == 458
    and multi["original_candidate_gene_records"] == 540
    and multi["candidate_genes_with_coordinates"] == 458
    and multi["unique_genes_with_all_context_layers"] == 0
    and reg["primary_FDR_discoveries"] == 0
    and integration["stringent_cross_study_gene_candidates"] == 0,
    "Unexpected previous evidence inventory"
)

candidates = table(
    verified(
        MULTI,
        multi,
        "integrated_candidate_multiomics_evidence.tsv"
    )
)

original_candidates = table(
    verified(
        INTEGRATION,
        integration,
        "cross_study_candidate_gene_priority.tsv"
    )
)

regulatory_connections = table(
    verified(
        REG,
        reg,
        "direction_robust_candidate_connections.tsv"
    )
)

keys = [
    "gene_id",
    "annotation",
    "direction"
]

require(
    len(candidates) == 540
    and candidates["gene_id"].nunique() == 458
    and not candidates.duplicated(keys).any()
    and len(regulatory_connections) == 222,
    "Unexpected candidate dimensions"
)

require(
    set(map(tuple, candidates[keys].to_numpy()))
    == set(map(tuple, original_candidates[keys].to_numpy())),
    "Candidate identity changed between checkpoints"
)

genes = sorted(candidates["gene_id"].unique())

require(
    all(
        re.fullmatch(r"ENSG[0-9]+", gene)
        for gene in genes
    ),
    "Invalid stable Ensembl identifiers"
)

print("PASS: All 540 candidate records preserved.")
print("PASS: All 458 stable gene identifiers preserved.")
print("PASS: Negative findings retained.")


# ============================================================
# 2. RELEASE-PINNED OPEN TARGETS API CLIENT
# ============================================================

print("\n===== 2. CONFIGURE OPEN TARGETS 26.12 =====")

cache_dir = RUN / "reference"

cache_dir.mkdir(exist_ok=True)

api_requests = []


def query_graphql(query):

    payload = {
        "query": query,
        "variables": {}
    }

    body = json.dumps(
        payload,
        sort_keys=True
    ).encode()

    key = hashlib.sha256(body).hexdigest()

    cache = cache_dir / f"query_{key}.json"

    checksum = cache.with_suffix(".sha256")

    if cache.exists():

        require(
            checksum.is_file()
            and checksum.read_text().strip() == sha(cache),
            f"Cached API response changed: {cache.name}"
        )

        record = read(cache)

        require(
            record["endpoint"] == API
            and record["request"] == payload,
            "Cached API request mismatch"
        )

    else:

        require(
            not checksum.exists(),
            "Incomplete API cache"
        )

        request = urllib.request.Request(
            API,
            data=body,
            headers={
                "Content-Type": "application/json",
                "Accept": "application/json",
                "User-Agent":
                    "ImmuneGenomicsAtlas-research/1.0"
            },
            method="POST"
        )

        response = None

        for attempt in range(5):

            try:

                with urllib.request.urlopen(
                    request,
                    timeout=90
                ) as stream:

                    response = json.loads(
                        stream.read()
                    )

                break

            except urllib.error.HTTPError as exc:

                details = exc.read().decode(
                    errors="replace"
                )

                if exc.code not in [
                    429, 500, 502, 503, 504
                ]:

                    raise RuntimeError(
                        f"Open Targets HTTP {exc.code}: "
                        f"{details[:2000]}"
                    ) from exc

                print(
                    f"API retry {attempt+1}: "
                    f"HTTP {exc.code}"
                )

            except (
                urllib.error.URLError,
                TimeoutError
            ) as exc:

                print(
                    f"API retry {attempt+1}: {exc}"
                )

            time.sleep(min(30, 2**attempt))

        require(
            response is not None,
            "Open Targets request failed"
        )

        require(
            not response.get("errors")
            and isinstance(
                response.get("data"), dict
            ),
            "GraphQL schema or query error: "
            + json.dumps(response.get("errors"))
        )

        record = {
            "endpoint": API,
            "retrieved_utc": now(),
            "request": payload,
            "response": response
        }

        write(cache, record)

        checksum.write_text(
            sha(cache) + "\n"
        )

        # Respect the shared public API.

        time.sleep(.3)

    response = record["response"]

    require(
        not response.get("errors")
        and isinstance(
            response.get("data"), dict
        ),
        "Invalid cached GraphQL response"
    )

    api_requests.append({
        "file": cache.name,
        "sha256": sha(cache)
    })

    return response["data"]


# Confirm the exact disease identity before using
# any external disease association scores.

for disease, identifier in DISEASES.items():

    query = (
        "{ disease(efoId: "
        + json.dumps(identifier)
        + ") { id name } }"
    )

    data = query_graphql(query)["disease"]

    require(
        data is not None
        and data["id"] == identifier
        and data["name"].lower()
            == EXPECTED_DISEASE_NAMES[disease],
        f"Unexpected disease identity: {disease}: {data}"
    )

    print("PASS:", data)

print("PASS: Release-pinned disease identifiers.")


# ============================================================
# 3. RETRIEVE DIRECT DISEASE ASSOCIATIONS
# ============================================================

print("\n===== 3. RETRIEVE CANDIDATE-SPECIFIC DISEASE ASSOCIATIONS =====")

association_records = []
source_records = []
disease_inventory = []
batch_inventory = []

ASSOCIATION_BATCH_SIZE = 20

# Use exact Ensembl target filters.
# Every requested batch fits on a single page.

for disease, identifier in DISEASES.items():

    seen = set()
    queried = set()
    batch_count = 0

    for start in range(
        0, len(genes), ASSOCIATION_BATCH_SIZE
    ):

        batch = genes[
            start:start+ASSOCIATION_BATCH_SIZE
        ]

        require(
            not queried.intersection(batch),
            "Duplicate candidate query batch"
        )

        query = (
            "{ disease(efoId: "
            + json.dumps(identifier)
            + ") { id name associatedTargets("
            + "Bs: "
            + json.dumps(batch)
            + ", page: {index: 0, size: "
            + str(len(batch))
            + "}, indirectWeight: 0, "
            + 'sort: {key: "score", '
            + "direction: DESCENDING}) "
            + "{ count rows { target { id approvedSymbol } "
            + "score datasourceScores { id score } } } } }"
        )

        result = query_graphql(query)

        disease_data = result["disease"]

        require(
            disease_data is not None
            and disease_data["id"] == identifier
            and disease_data["name"].lower()
                == EXPECTED_DISEASE_NAMES[disease],
            "Unexpected disease identity"
        )

        block = disease_data["associatedTargets"]

        count = int(block["count"])
        rows = block["rows"]

        require(
            count == len(rows)
            and 0 <= count <= len(batch),
            "Incomplete filtered association response"
        )

        batch_seen = set()

        for item in rows:

            target = item["target"]

            gene_id = target["id"]

            score = float(item["score"])

            require(
                gene_id in batch
                and gene_id not in batch_seen
                and gene_id not in seen
                and np.isfinite(score)
                and 0 <= score <= 1,
                f"Invalid filtered association: {gene_id}"
            )

            batch_seen.add(gene_id)
            seen.add(gene_id)

            association_records.append({
                "gene_id": gene_id,
                "disease": disease,
                "disease_id": identifier,
                "approved_symbol":
                    target["approvedSymbol"],
                "association_score": score
            })

            source_ids = set()

            for evidence in (
                item.get("datasourceScores") or []
            ):

                source_id = evidence["id"]
                source_score = float(
                    evidence["score"]
                )

                require(
                    source_id not in source_ids
                    and np.isfinite(source_score)
                    and 0 <= source_score <= 1,
                    "Invalid datasource score"
                )

                source_ids.add(source_id)

                source_records.append({
                    "gene_id": gene_id,
                    "disease": disease,
                    "datasource_id": source_id,
                    "datasource_score": source_score
                })

        queried.update(batch)
        batch_count += 1

        batch_inventory.append({
            "disease": disease,
            "batch": batch_count,
            "requested_genes": len(batch),
            "returned_associations": count,
            "genes_without_returned_association":
                len(batch)-count,
            "complete_filtered_response": True
        })

        print(
            disease,
            "| queried:", len(queried),
            "/", len(genes),
            "| associations:", len(seen),
            flush=True
        )

    require(
        queried == set(genes)
        and len(queried) == 458
        and seen.issubset(queried)
        and len(seen) > 0,
        "Incomplete candidate-specific association inventory"
    )

    disease_inventory.append({
        "disease": disease,
        "ontology_id": identifier,
        "candidate_genes_queried": len(queried),
        "candidate_associations_retrieved": len(seen),
        "candidate_genes_without_returned_association":
            len(queried)-len(seen),
        "indirect_weight": 0,
        "batches_retrieved": batch_count,
        "disease_wide_pagination_used": False
    })

associations = pd.DataFrame(
    association_records,
    columns=[
        "gene_id",
        "disease",
        "disease_id",
        "approved_symbol",
        "association_score"
    ]
)

datasources = pd.DataFrame(
    source_records,
    columns=[
        "gene_id",
        "disease",
        "datasource_id",
        "datasource_score"
    ]
)

require(
    not associations.empty
    and not associations.duplicated(
        ["gene_id", "disease"]
    ).any()
    and not datasources.duplicated(
        ["gene_id", "disease", "datasource_id"]
    ).any(),
    "Duplicate candidate association evidence"
)

# Independently reconcile the new filtered results
# against associations already retrieved during
# the original disease-wide API requests.

historical_records = {}

for cache in sorted(
    cache_dir.glob("query_*.json")
):

    checksum = cache.with_suffix(".sha256")

    require(
        checksum.is_file()
        and checksum.read_text().strip() == sha(cache),
        f"Historical cache checksum differs: {cache.name}"
    )

    record = read(cache)

    require(
        record["endpoint"] == API,
        "Historical API endpoint differs"
    )

    query = record["request"]["query"]

    if (
        "associatedTargets(" not in query
        or "Bs:" in query
    ):
        continue

    data = record["response"].get("data", {})

    disease_data = data.get("disease")

    if not disease_data:
        continue

    disease = next(
        (
            name
            for name, identifier in DISEASES.items()
            if identifier == disease_data["id"]
        ),
        None
    )

    if disease is None:
        continue

    block = disease_data.get("associatedTargets", {})

    for item in block.get("rows", []):

        gene_id = item["target"]["id"]

        if gene_id not in genes:
            continue

        key = (gene_id, disease)
        score = float(item["score"])

        evidence = {
            entry["id"]: float(entry["score"])
            for entry in (
                item.get("datasourceScores") or []
            )
        }

        value = (score, evidence)

        if key in historical_records:

            previous = historical_records[key]

            require(
                np.isclose(
                    previous[0], score,
                    rtol=1e-10, atol=1e-13
                )
                and previous[1].keys() == evidence.keys(),
                "Conflicting historical association scores"
            )

            for source_id in evidence:

                require(
                    np.isclose(
                        previous[1][source_id],
                        evidence[source_id],
                        rtol=1e-10, atol=1e-13
                    ),
                    "Conflicting historical datasource scores"
                )

        historical_records[key] = value

indexed = associations.set_index(
    ["gene_id", "disease"]
)

indexed_sources = {
    key: frame.set_index(
        "datasource_id"
    )["datasource_score"].to_dict()
    for key, frame in datasources.groupby(
        ["gene_id", "disease"]
    )
}

reconciliation = []

for key, (score, evidence) in sorted(
    historical_records.items()
):

    require(
        key in indexed.index,
        f"Previously retrieved candidate missing: {key}"
    )

    new_score = float(
        indexed.loc[key, "association_score"]
    )

    require(
        np.isclose(
            score, new_score,
            rtol=1e-10, atol=1e-13
        ),
        f"Association score changed: {key}"
    )

    new_evidence = indexed_sources.get(key, {})

    require(
        evidence.keys() == new_evidence.keys(),
        f"Datasource inventory changed: {key}"
    )

    for source_id in evidence:

        require(
            np.isclose(
                evidence[source_id],
                new_evidence[source_id],
                rtol=1e-10, atol=1e-13
            ),
            f"Datasource score changed: {key}"
        )

    reconciliation.append({
        "gene_id": key[0],
        "disease": key[1],
        "historical_score": score,
        "filtered_score": new_score,
        "score_agreement": True,
        "datasource_agreement": True
    })

require(
    len(reconciliation) > 0,
    "No historical candidate associations available for reconciliation"
)

save(
    pd.DataFrame(reconciliation),
    "association_retrieval_reconciliation.tsv"
)

save(
    pd.DataFrame(batch_inventory),
    "candidate_association_batch_inventory.tsv"
)

save(
    associations,
    "candidate_disease_associations.tsv"
)

save(
    datasources,
    "candidate_association_datasources.tsv"
)

save(
    pd.DataFrame(disease_inventory),
    "external_disease_inventory.tsv"
)

print(
    "PASS: Historical candidate associations reconciled:",
    len(reconciliation)
)

print("PASS: All 916 gene-disease query combinations covered.")
print("PASS: Disease-wide pagination eliminated.")

print("\n===== 4. RETRIEVE TARGET TRACTABILITY =====")

target_records = []
tractability_records = []

for start in range(0, len(genes), BATCH_SIZE):

    batch = genes[start:start+BATCH_SIZE]

    query = (
        "{ targets(ensemblIds: "
        + json.dumps(batch)
        + ", page: {index: 0, size: "
        + str(BATCH_SIZE)
        + "}) { count rows { id approvedSymbol "
        + "tractability { label modality value } } } }"
    )

    block = query_graphql(query)["targets"]

    rows = block["rows"]

    require(
        int(block["count"]) == len(rows)
        and len(rows) <= len(batch),
        "Incomplete target batch"
    )

    found = set()

    for target in rows:

        gene_id = target["id"]

        require(
            gene_id in batch
            and gene_id not in found,
            "Unexpected target batch identifier"
        )

        found.add(gene_id)

        evidence = target.get("tractability") or []

        target_records.append({
            "gene_id": gene_id,
            "approved_symbol":
                target["approvedSymbol"],
            "external_target_found": True,
            "tractability_records": len(evidence),
            "tractability_assessed":
                bool(evidence)
        })

        for item in evidence:

            require(
                isinstance(
                    item["value"], bool
                ),
                "Unexpected tractability value type"
            )

            tractability_records.append({
                "gene_id": gene_id,
                "modality": item["modality"],
                "label": item["label"],
                "supported": item["value"]
            })

    for missing in sorted(set(batch) - found):

        target_records.append({
            "gene_id": missing,
            "approved_symbol": None,
            "external_target_found": False,
            "tractability_records": 0,
            "tractability_assessed": False
        })

    print(
        f"PASS: {min(start+BATCH_SIZE, len(genes))}"
        f"/{len(genes)} genes queried",
        flush=True
    )

targets = pd.DataFrame(target_records)

tractability = pd.DataFrame(
    tractability_records,
    columns=[
        "gene_id",
        "modality",
        "label",
        "supported"
    ]
)

require(
    len(targets) == 458
    and targets["gene_id"].is_unique
    and set(targets["gene_id"]) == set(genes),
    "Incomplete external target inventory"
)

require(
    not tractability.empty,
    "No tractability evidence returned"
)

save(targets, "external_target_inventory.tsv")

save(
    tractability,
    "candidate_tractability_evidence.tsv"
)

print("Targets found:",
      int(targets["external_target_found"].sum()))

print("Targets assessed:",
      int(targets["tractability_assessed"].sum()))


# ============================================================
# 5. HARMONISE EXTERNAL TARGET ANNOTATIONS
# ============================================================

print("\n===== 5. INTEGRATE EXTERNAL TARGET EVIDENCE =====")

external = targets.copy()

for disease in DISEASES:

    subset = associations[
        associations["disease"] == disease
    ].set_index("gene_id")

    field = f"OT_{disease}_association_score"

    external[field] = external[
        "gene_id"
    ].map(subset["association_score"])

    # Zero means no association in the complete filtered
    # retrieved inventory for an identified target.
    # Unidentified targets remain unknown.

    known = external["external_target_found"]

    external.loc[known, field] = (
        external.loc[known, field]
        .fillna(0.)
    )

    clinical = datasources[
        (datasources["disease"] == disease)
        & datasources["datasource_id"].eq(
            "clinical_precedence"
        )
    ].groupby(
        "gene_id"
    )["datasource_score"].max()

    field = f"OT_{disease}_clinical_precedence"

    external[field] = external[
        "gene_id"
    ].map(clinical)

    external.loc[known, field] = (
        external.loc[known, field]
        .fillna(0.)
    )

positive_tractability = tractability[
    tractability["supported"]
].copy()

modalities = (
    positive_tractability.groupby("gene_id")[
        "modality"
    ]
    .agg(
        lambda x: ";".join(
            sorted(set(map(str, x)))
        )
    )
)

external["supported_tractability_modalities"] = (
    external["gene_id"].map(modalities)
)

known = external["tractability_assessed"]

external.loc[
    known,
    "supported_tractability_modalities"
] = external.loc[
    known,
    "supported_tractability_modalities"
].fillna("")

external["supported_tractability_modality_count"] = (
    external["supported_tractability_modalities"]
    .map(
        lambda x:
            len(x.split(";"))
            if isinstance(x, str) and x
            else (0 if isinstance(x, str) else np.nan)
    )
)

# Tractability is not proof of drug efficacy or safety.

external["clinical_safety_assessed"] = False
external["therapeutic_direction_established"] = False

save(
    external,
    "external_target_evidence_summary.tsv"
)

integrated = candidates.merge(
    external,
    on="gene_id",
    how="left",
    validate="many_to_one"
)

require(
    len(integrated) == 540,
    "Candidate inventory altered during integration"
)


# ============================================================
# 6. CONSTRUCT TRANSPARENT RANKING DIMENSIONS
# ============================================================

print("\n===== 6. CONSTRUCT PRIORITISATION DIMENSIONS =====")

# Each dimension is bounded between zero and one.
# These are review heuristics, not probabilities.

integrated["pathway_support_score"] = (
    integrated["nonredundant_pathway_groups"]
    .rank(method="average", pct=True)
)

integrated["gene_expression_support_score"] = (
    bools(
        integrated["single_cell_gene_discovery"]
    ).astype(float)
)

integrated["expression_direction_stability_score"] = (
    bools(
        integrated["all_omission_directions_stable"]
    )
    & bools(
        integrated["all_annotation_directions_stable"]
    )
).astype(float)

integrated["regulatory_support_score"] = (
    bools(
        integrated["regulatory_direction_support"]
    ).astype(float)
)

# Genetic proximity hierarchy.
# Correlated variants are not counted repeatedly.

genetic_score = np.zeros(
    len(integrated),
    dtype=float
)

for disease in DISEASES:

    body = integrated[
        f"{disease}_gene_body_variants"
    ].gt(0).to_numpy()

    distal = integrated[
        f"{disease}_TSS_100kb_variants"
    ].gt(0).to_numpy()

    near = integrated[
        f"{disease}_TSS_10kb_variants"
    ].gt(0).to_numpy()

    promoter = integrated[
        f"{disease}_promoter_context_variants"
    ].gt(0).to_numpy()

    proximal = integrated[
        f"{disease}_TSS_2kb_variants"
    ].gt(0).to_numpy()

    evidence = np.select(
        [promoter, proximal, near, body | distal],
        [1., .75, .50, .25],
        default=0.
    )

    genetic_score = np.maximum(
        genetic_score,
        evidence
    )

integrated["genetic_context_score"] = genetic_score

integrated["external_disease_score"] = integrated[[
    "OT_RA_association_score",
    "OT_PsA_association_score"
]].max(axis=1, skipna=False)

integrated["tractability_context_available"] = (
    integrated[
        "supported_tractability_modality_count"
    ].gt(0)
)

# Mark broad MHC-region proximity for sensitivity.
# This is an approximate review region, not a
# formal LD-defined interval.

integrated["broad_MHC_context"] = (
    integrated["chromosome"].astype(str).eq("6")
    & integrated["TSS_1based"].between(
        25000000,
        34000000,
        inclusive="both"
    )
)

integrated["genetic_context_MHC_excluded"] = (
    integrated["genetic_context_score"].where(
        ~integrated["broad_MHC_context"],
        0.
    )
)

# External association scores can overlap with
# GWAS and other evidence already used locally.
# They are not treated as independent validation.

SCENARIOS = {
    "local_transcriptomic": {
        "pathway_support_score": .30,
        "gene_expression_support_score": .35,
        "expression_direction_stability_score": .20,
        "regulatory_support_score": .15
    },
    "balanced": {
        "pathway_support_score": .20,
        "gene_expression_support_score": .20,
        "expression_direction_stability_score": .15,
        "regulatory_support_score": .15,
        "genetic_context_score": .15,
        "external_disease_score": .15
    },
    "genetic_emphasis": {
        "pathway_support_score": .10,
        "gene_expression_support_score": .20,
        "expression_direction_stability_score": .10,
        "regulatory_support_score": .10,
        "genetic_context_score": .30,
        "external_disease_score": .20
    },
    "MHC_exclusion": {
        "pathway_support_score": .20,
        "gene_expression_support_score": .20,
        "expression_direction_stability_score": .15,
        "regulatory_support_score": .15,
        "genetic_context_MHC_excluded": .15,
        "external_disease_score": .15
    }
}

for name, weights in SCENARIOS.items():

    require(
        np.isclose(sum(weights.values()), 1),
        f"Invalid scenario weights: {name}"
    )

    for field in weights:

        values = integrated[field].dropna()

        require(
            values.between(0, 1).all(),
            f"Invalid ranking dimension: {field}"
        )

    score = pd.Series(
        0.,
        index=integrated.index
    )

    for field, weight in weights.items():

        score = score + (
            integrated[field] * weight
        )

    integrated[f"score_{name}"] = score

# Keep all negative findings explicit.

integrated["validated_therapeutic_target"] = False
integrated["causal_gene_established"] = False
integrated["clinical_efficacy_established"] = False
integrated["therapeutic_direction_established"] = False
integrated["independent_biological_validation"] = False

save(
    integrated,
    "all_candidate_prioritisation_records.tsv"
)


# ============================================================
# 7. UNIQUE GENE RANKING AND SCENARIO SENSITIVITY
# ============================================================

print("\n===== 7. RANK ALL 458 UNIQUE CANDIDATE GENES =====")

rankings = []
gene_summary = pd.DataFrame({"gene_id": genes})

for name in SCENARIOS:

    field = f"score_{name}"

    # Select the best-supported record for each
    # gene within a scenario. Do not sum support
    # across overlapping cellular populations.

    ranked = integrated.sort_values(
        [field, "gene_id", "annotation", "direction"],
        ascending=[False, True, True, True],
        na_position="last"
    ).drop_duplicates("gene_id").copy()

    ranked["scenario"] = name

    ranked["priority_rank"] = ranked[field].rank(
        ascending=False,
        method="min",
        na_option="keep"
    )

    ranked["top_25_including_ties"] = (
        ranked["priority_rank"].le(TOP_N)
    )

    rankings.append(ranked)

    gene_summary = gene_summary.merge(
        ranked[[
            "gene_id",
            field,
            "priority_rank",
            "annotation"
        ]].rename(columns={
            "priority_rank": f"rank_{name}",
            "annotation": f"best_lineage_{name}"
        }),
        on="gene_id",
        how="left",
        validate="one_to_one"
    )

    print(
        "PASS:", name,
        "| ranked genes:",
        int(ranked["priority_rank"].notna().sum()),
        "| top-set including ties:",
        int(ranked["top_25_including_ties"].sum())
    )

all_rankings = pd.concat(
    rankings,
    ignore_index=True
)

require(
    len(all_rankings) == 458*len(SCENARIOS),
    "Incomplete scenario ranking inventory"
)

save(
    all_rankings,
    "all_weighting_scenario_rankings.tsv.gz"
)

rank_columns = [
    f"rank_{name}"
    for name in SCENARIOS
]

gene_summary["scenarios_ranked"] = (
    gene_summary[rank_columns]
    .notna().sum(axis=1)
)

gene_summary["top_25_scenarios"] = (
    gene_summary[rank_columns]
    .le(TOP_N).sum(axis=1)
)

gene_summary["median_scenario_rank"] = (
    gene_summary[rank_columns]
    .median(axis=1)
)

gene_summary["worst_scenario_rank"] = (
    gene_summary[rank_columns]
    .max(axis=1)
)

gene_summary["robust_top_25_priority"] = (
    gene_summary["scenarios_ranked"].eq(
        len(SCENARIOS)
    )
    & gene_summary["top_25_scenarios"].eq(
        len(SCENARIOS)
    )
)

# Retain the balanced scenario record as the
# principal lineage-specific evidence context.

balanced = all_rankings[
    all_rankings["scenario"] == "balanced"
].copy()

balanced = balanced.drop(
    columns=[
        "scenario",
        "priority_rank",
        "top_25_including_ties"
        ] + [
            f"score_{name}"
            for name in SCENARIOS
        ]
)

gene_summary = gene_summary.merge(
    balanced,
    on="gene_id",
    how="left",
    validate="one_to_one"
)

gene_summary = gene_summary.sort_values(
    [
        "robust_top_25_priority",
        "scenarios_ranked",
        "median_scenario_rank",
        "rank_balanced",
        "gene_id"
    ],
    ascending=[
        False, False, True, True, True
    ],
    na_position="last"
)

require(
    len(gene_summary) == 458
    and gene_summary["gene_id"].is_unique,
    "Final unique gene inventory differs"
)

save(
    gene_summary,
    "final_exploratory_gene_prioritisation.tsv"
)

save(
    gene_summary[
        gene_summary["robust_top_25_priority"]
    ],
    "scenario_robust_priority_candidates.tsv"
)

save(
    gene_summary[
        gene_summary["rank_balanced"].le(TOP_N)
    ],
    "balanced_top_25_review_candidates.tsv"
)


# ============================================================
# 8. EVIDENCE TIERS AND RESEARCH REVIEW
# ============================================================

print("\n===== 8. ASSIGN NONCLINICAL EVIDENCE TIERS =====")

# Evidence tiers describe available annotations.
# No tier is equivalent to a validated target.

genetic = integrated["genetic_context_score"].gt(0)

direct_expression = bools(
    integrated["single_cell_gene_discovery"]
)

regulatory = bools(
    integrated["regulatory_direction_support"]
)

external_association = (
    integrated["external_disease_score"].gt(0)
)

integrated["research_evidence_tier"] = np.select(
    [
        direct_expression & genetic
        & regulatory & external_association,

        direct_expression & (
            genetic | regulatory
        ),

        genetic | regulatory,

        external_association
    ],
    [
        "A_exploratory_multi_context",
        "B_expression_plus_context",
        "C_regulatory_or_genetic_context",
        "D_external_association_context"
    ],
    default="E_pathway_supported_only"
)

integrated.loc[
    ~integrated["external_target_found"]
    & integrated["research_evidence_tier"].eq(
        "E_pathway_supported_only"
    ),
    "research_evidence_tier"
] = "E_pathway_support_external_unknown"

save(
    integrated,
    "candidate_evidence_tiers.tsv"
)

tiers = integrated.groupby(
    ["annotation", "research_evidence_tier"],
    as_index=False
).agg(
    candidate_records=("gene_id", "size"),
    unique_genes=("gene_id", "nunique")
)

save(
    tiers,
    "evidence_tier_summary.tsv"
)

print(tiers.to_string(index=False))


# ============================================================
# 9. RANKING CONCORDANCE
# ============================================================

print("\n===== 9. REVIEW RANKING SENSITIVITY =====")

from itertools import combinations

comparisons = []

for first, second in combinations(
    SCENARIOS, 2
):

    a = gene_summary[
        f"rank_{first}"
    ]

    b = gene_summary[
        f"rank_{second}"
    ]

    valid = a.notna() & b.notna()

    first_set = set(
        gene_summary.loc[
            a.le(TOP_N),
            "gene_id"
        ]
    )

    second_set = set(
        gene_summary.loc[
            b.le(TOP_N),
            "gene_id"
        ]
    )

    union = first_set | second_set

    rho = (
        float(
            spearmanr(
                a[valid],
                b[valid]
            ).statistic
        )
        if valid.sum() >= 3
        and a[valid].nunique() > 1
        and b[valid].nunique() > 1
        else np.nan
    )

    comparisons.append({
        "scenario_1": first,
        "scenario_2": second,
        "common_ranked_genes": int(valid.sum()),
        "spearman_rank_concordance": rho,
        "top_set_1": len(first_set),
        "top_set_2": len(second_set),
        "shared_top_candidates":
            len(first_set & second_set),
        "top_candidate_Jaccard":
            len(first_set & second_set)/len(union)
            if union else np.nan
    })

comparisons = pd.DataFrame(comparisons)

require(
    len(comparisons) == 6,
    "Incomplete ranking sensitivity comparisons"
)

save(
    comparisons,
    "ranking_sensitivity_summary.tsv"
)

print(comparisons.to_string(index=False))


# ============================================================
# 10. GENERATE FIVE SCIENTIFIC FIGURES
# ============================================================

print("\n===== 10. GENERATE SCIENTIFIC FIGURES =====")


def finish(fig, filename):

    fig.tight_layout()

    fig.savefig(
        RUN / "figures" / filename,
        dpi=200,
        bbox_inches="tight"
    )

    plt.close(fig)


# Figure 1: balanced priority scores.

plot = gene_summary.dropna(
    subset=["rank_balanced"]
).sort_values(
    ["rank_balanced", "gene_id"]
).head(25)

require(
    not plot.empty,
    "No balanced ranking available"
)

labels = (
    plot["gene_symbol"].astype(str)
    + " | "
    + plot["annotation"].astype(str)
)

fig, ax = plt.subplots(figsize=(10, 10))

ax.barh(
    np.arange(len(plot)),
    plot["score_balanced"]
)

ax.set_yticks(
    np.arange(len(plot)),
    labels,
    fontsize=8
)

ax.invert_yaxis()
ax.set_xlim(0, 1)
ax.set_xlabel("Heuristic priority score")
ax.set_title("Exploratory research priorities")

finish(fig, "balanced_candidate_priorities.png")


# Figure 2: weighting scenario rank sensitivity.

plot = gene_summary.head(30)

matrix = plot[rank_columns].to_numpy(
    dtype=float
)

fig, ax = plt.subplots(figsize=(10, 11))

image = ax.imshow(
    np.ma.masked_invalid(matrix),
    aspect="auto",
    cmap="viridis_r",
    vmin=1,
    vmax=458
)

ax.set_xticks(
    range(len(rank_columns)),
    list(SCENARIOS),
    rotation=30,
    ha="right"
)

ax.set_yticks(
    range(len(plot)),
    plot["gene_symbol"],
    fontsize=8
)

fig.colorbar(
    image,
    ax=ax,
    label="Priority rank"
)

ax.set_title("Ranking stability across weighting scenarios")

finish(fig, "candidate_rank_sensitivity.png")


# Figure 3: local versus external evidence.

fig, ax = plt.subplots(figsize=(8, 6))

for lineage, frame in gene_summary.groupby(
    "annotation"
):

    ax.scatter(
        frame["score_local_transcriptomic"],
        frame["external_disease_score"],
        label=lineage,
        alpha=.5,
        s=18
    )

ax.set_xlabel("Local transcriptomic priority score")
ax.set_ylabel("External disease association score")
ax.legend()

ax.set_title(
    "Local and external evidence context"
)

finish(fig, "local_external_evidence.png")


# Figure 4: tractability modalities.

modality_counts = (
    positive_tractability.groupby(
        "modality"
    )["gene_id"].nunique()
    .sort_values(ascending=False)
)

fig, ax = plt.subplots(figsize=(9, 5))

if len(modality_counts):

    modality_counts.plot.bar(ax=ax)

else:

    ax.text(
        .5, .5,
        "No positive tractability annotations",
        transform=ax.transAxes,
        ha="center"
    )

ax.set_ylabel("Unique candidate genes")
ax.set_xlabel("")
ax.set_title("Reference therapeutic modality tractability")

finish(fig, "candidate_tractability_modalities.png")


# Figure 5: evidence dimension heatmap.

fields = [
    "pathway_support_score",
    "gene_expression_support_score",
    "expression_direction_stability_score",
    "regulatory_support_score",
    "genetic_context_score",
    "external_disease_score"
]

plot = gene_summary.head(30)

fig, ax = plt.subplots(figsize=(11, 11))

image = ax.imshow(
    np.ma.masked_invalid(
        plot[fields].to_numpy(dtype=float)
    ),
    cmap="Blues",
    aspect="auto",
    vmin=0,
    vmax=1
)

ax.set_xticks(
    range(len(fields)),
    [
        "Pathway",
        "Expression",
        "Stability",
        "Regulation",
        "Genetic context",
        "External disease"
    ],
    rotation=35,
    ha="right"
)

ax.set_yticks(
    range(len(plot)),
    plot["gene_symbol"],
    fontsize=8
)

fig.colorbar(
    image,
    ax=ax,
    label="Evidence dimension score"
)

ax.set_title("Candidate evidence profiles")

finish(fig, "prioritisation_evidence_heatmap.png")


# ============================================================
# 11. FINAL SCIENTIFIC AND GOVERNANCE AUDIT
# ============================================================

print("\n===== 11. FINAL TARGET PRIORITISATION AUDIT =====")

require(
    len(gene_summary) == 458
    and len(integrated) == 540
    and len(all_rankings) == 1832
    and len(comparisons) == 6
    and len(list(
        (RUN / "figures").glob("*.png")
    )) == 5,
    "Unexpected final analysis inventory"
)

require(
    not integrated[
        "validated_therapeutic_target"
    ].any()
    and not integrated[
        "causal_gene_established"
    ].any()
    and not integrated[
        "clinical_efficacy_established"
    ].any(),
    "Unsupported therapeutic claim"
)

for path, digest in protected.items():

    require(
        sha(path) == digest,
        f"Protected input changed: {path}"
    )

for record in api_requests:

    require(
        sha(
            cache_dir / record["file"]
        ) == record["sha256"],
        "External API response changed"
    )

guard()

write(
    RUN / "protected_input_checksums.json",
    {
        str(path.relative_to(ROOT)): digest
        for path, digest in protected.items()
    }
)

write(
    RUN / "reference/reference_manifest.json",
    {
        "resource": "Open Targets Platform",
        "release": "26.12",
        "endpoint": API,
        "disease_identifiers": DISEASES,
        "direct_association_query_indirect_weight": 0,
        "cached_API_responses": api_requests,
        "redistribution_approved": False,
        "clinical_safety_review_performed": False
    }
)

write(
    RUN / "configuration.json",
    {
        "published_commit": HEAD,
        "scenario_weights": SCENARIOS,
        "top_rank_threshold": TOP_N,
        "ties_retained": True,
        "gene_ranking_policy":
            "best_lineage_record_per_scenario",
        "missing_external_scores":
            "unknown_not_zero_for_unidentified_targets",
        "MHC_sensitivity":
            "remove_local_genetic_context_score_only",
        "external_evidence_independent": False,
        "ranking_scores_are_probabilities": False,
        "validated_therapeutic_targets": False
    }
)

report = {
    "status":
        "real_synovial_target_prioritisation_review_ready",

    "audit_utc": now(),

    "published_commit": HEAD,

    "Open_Targets_release": "26.12",

    "original_candidate_gene_lineage_records": 540,

    "unique_candidate_genes": 458,

    "external_target_records_found": int(
        targets["external_target_found"].sum()
    ),

    "external_targets_missing": int(
        (~targets["external_target_found"]).sum()
    ),

    "targets_with_tractability_assessment": int(
        targets["tractability_assessed"].sum()
    ),

    "targets_with_positive_tractability_context":
        int(
            positive_tractability[
                "gene_id"
            ].nunique()
        ),

    "external_RA_associated_candidate_genes":
        int(
            external[
                "OT_RA_association_score"
            ].gt(0).sum()
        ),

    "external_PsA_associated_candidate_genes":
        int(
            external[
                "OT_PsA_association_score"
            ].gt(0).sum()
        ),

    "RA_clinical_precedence_context_genes":
        int(
            external[
                "OT_RA_clinical_precedence"
            ].gt(0).sum()
        ),

    "PsA_clinical_precedence_context_genes":
        int(
            external[
                "OT_PsA_clinical_precedence"
            ].gt(0).sum()
        ),

    "external_candidate_association_records":
        len(associations),

    "external_candidate_datasource_records":
        len(datasources),

    "tractability_annotation_records":
        len(tractability),

    "weighting_scenarios": len(SCENARIOS),

    "gene_scenario_records": len(all_rankings),

    "ranking_sensitivity_comparisons":
        len(comparisons),

    "genes_ranked_in_all_scenarios": int(
        gene_summary["scenarios_ranked"].eq(
            len(SCENARIOS)
        ).sum()
    ),

    "robust_top_25_priority_candidates": int(
        gene_summary[
            "robust_top_25_priority"
        ].sum()
    ),

    "balanced_top_25_including_ties": int(
        gene_summary[
            "rank_balanced"
        ].le(TOP_N).sum()
    ),

    "exploratory_tier_A_records": int(
        integrated[
            "research_evidence_tier"
        ].eq(
            "A_exploratory_multi_context"
        ).sum()
    ),

    "scientific_figures_generated": 5,

    "protected_input_files": len(protected),

    "cached_external_API_responses":
        len(api_requests),

    "previous_stringent_gene_candidates": 0,

    "previous_FDR_regulatory_discoveries": 0,

    "previous_all_layer_multiomics_candidates": 0,

    "negative_findings_preserved": True,

    "novel_target_discovery_validated": False,

    "causal_genes_established": False,

    "therapeutic_direction_established": False,

    "clinical_safety_assessed": False,

    "clinical_efficacy_established": False,

    "validated_therapeutic_targets": 0,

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
        and path != RUN / "validation.json"
        and path.name != "execution.log"
        and "matplotlib_cache"
            not in path.relative_to(RUN).parts
    }
}

write(RUN / "validation.json", report)

print("\n===== TOP EXPLORATORY REVIEW CANDIDATES =====")

print(
    gene_summary[[
        "gene_symbol",
        "annotation",
        "score_balanced",
        "rank_balanced",
        "top_25_scenarios",
        "genetic_context_score",
        "OT_RA_association_score",
        "OT_PsA_association_score",
        "supported_tractability_modalities",
        "robust_top_25_priority"
    ]].head(25).to_string(index=False)
)

print("\n===== FINAL TARGET PRIORITISATION SUMMARY =====")

print(json.dumps({
    key: value
    for key, value in report.items()
    if key != "output_checksums"
}, indent=2))

print("\nCheckpoint:", RUN)

print("============================================================")
print("COMPLETE CODE 21 PASSED")
print("ALL 458 CANDIDATE GENES PRESERVED")
print("EXTERNAL DISEASE EVIDENCE INTEGRATED")
print("THERAPEUTIC MODALITY TRACTABILITY REVIEWED")
print("FOUR WEIGHTING SCENARIOS COMPLETED")
print("RANKING SENSITIVITY COMPLETED")
print("NEGATIVE FINDINGS PRESERVED")
print("NO VALIDATED THERAPEUTIC TARGET CLAIMS")
print("NO HUMAN DATA UPLOADED TO GITHUB")
print("READY FOR CODE 22 - RESEARCH SOFTWARE PACKAGING")
print("============================================================")

