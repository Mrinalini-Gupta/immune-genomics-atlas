import hashlib
import json
import os
import re
import subprocess
import sys
import time

from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

from scipy.stats import spearmanr

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


ROOT = Path.cwd().resolve()
SCRATCH = ROOT / "scratch"
RUN = Path(sys.argv[1]).resolve()

DE = SCRATCH / "real-synovial-differential-expression-juL9l5cR"
PE = SCRATCH / "real-synovial-pathway-enrichment-3NZUQXR7"

BULK_GSEA = SCRATCH / "gse89408-gsea.hHNyJR"
BULK_ORA = SCRATCH / "gse89408-pathway-ora.jZNYLH"
BULK_REPLAY = SCRATCH / "gse89408-full-statistical-munz1o3i"

HEAD = "d5ea58003751d3cc5bc9e145f0b1cdbd21d5f122"

PRIMARY = ["Fibroblast", "Endothelial", "Myeloid"]
DATABASES = ["GO_BP", "Reactome"]

ALPHA = .05
LARGE_EFFECT = 1.0
PATHWAY_REDUNDANCY_JACCARD = .70

started = time.monotonic()
protected = {}
source_inventory = []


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


def save(frame, name):

    path = RUN / name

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

    digest = sha(path)

    if path in protected:

        require(
            protected[path] == digest,
            f"Previously verified source changed: {path}"
        )

    protected[path] = digest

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
        f"Input fingerprint differs: {path}"
    )

    return path


def boolean(values):

    text = values.astype(str).str.lower()

    require(
        text.isin(["true", "false"]).all(),
        "Unexpected Boolean inventory"
    )

    return text == "true"


def correlations(a, b):

    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)

    valid = np.isfinite(a) & np.isfinite(b)

    a = a[valid]
    b = b[valid]

    if len(a) < 3:

        return np.nan, np.nan, np.nan

    rho = (
        float(spearmanr(a, b).statistic)
        if np.ptp(a) > 0 and np.ptp(b) > 0
        else np.nan
    )

    pearson = (
        float(np.corrcoef(a, b)[0, 1])
        if np.ptp(a) > 0 and np.ptp(b) > 0
        else np.nan
    )

    agreement = float(
        (np.sign(a) == np.sign(b)).mean()
    )

    return rho, pearson, agreement


guard()

require(
    RUN.is_relative_to(SCRATCH)
    and not (RUN/"validation.json").exists(),
    "Invalid or completed checkpoint"
)


print("\n===== 1. VERIFY COMPLETED SINGLE-CELL ANALYSES =====")

de = checkpoint(
    DE,
    "real_synovial_exploratory_expression_review_ready"
)

pe = checkpoint(
    PE,
    "real_synovial_functional_enrichment_review_ready"
)

require(
    de["total_expression_designs"] == 31
    and de["method_specific_analyses"] == 93
    and de["primary_complete_gene_records"] == 100614
    and pe["total_GSEA_rankings"] == 55
    and pe["GSEA_pathway_records"] == 313707
    and pe["ORA_pathway_records"] == 349044
    and pe["CAMERA_pathway_records"] == 17462
    and pe["multi_evidence_pathway_candidates"] == 421
    and pe["primary_leading_edge_records"] == 52295
    and pe["exploratory_pathway_approval_recorded"]
    and not pe["confirmatory_inference_performed"]
    and not pe["human_data_uploaded_to_github"],
    "Unexpected single-cell statistical inventory"
)

single = table(verified(
    DE, de,
    "primary_all_gene_results.tsv.gz"
))

gene_robustness = table(verified(
    DE, de,
    "primary_gene_annotation_robustness.tsv.gz"
))

pathways = table(verified(
    PE, pe,
    "integrated_primary_pathway_evidence.tsv.gz"
))

leading = table(verified(
    PE, pe,
    "primary_significant_pathway_leading_edges.tsv.gz"
))

membership = table(verified(
    PE, pe,
    "reference_pathway_memberships.tsv"
))

reference_provenance = read(verified(
    PE, pe,
    "reference_provenance.json"
))

require(
    len(single) == 100614
    and len(gene_robustness) == 100614
    and len(pathways) == 17462
    and len(leading) == 52295
    and len(membership) == 910978
    and not single.duplicated(
        ["annotation", "gene_id"]
    ).any()
    and not pathways.duplicated(
        ["annotation", "database", "term_id"]
    ).any(),
    "Primary integration dimensions differ"
)

require(
    reference_provenance[
        "historical_checksum_verified"
    ],
    "Historical pathway provenance unavailable"
)

print("PASS: Complete primary gene results.")
print("PASS: Complete primary pathway results.")
print("PASS: All 52,295 leading-edge records.")


print("\n===== 2. RECOVER HISTORICAL BULK RESULTS =====")

# Search only relevant bulk checkpoint directories.
# Do not search raw human data or R/Conda libraries.

PRUNED = {
    "fgsea-env", "R_library", "renv",
    ".git", ".snakemake", "matplotlib_cache",
    "__pycache__", "conda-meta", "site-packages",
    "raw", "fastq", "FASTQ"
}

bulk_roots = sorted(
    p for p in SCRATCH.glob("gse89408-*")
    if p.is_dir() and not p.is_symlink()
)

require(
    BULK_GSEA.is_dir()
    and BULK_ORA.is_dir()
    and BULK_REPLAY.is_dir(),
    "Historical bulk checkpoint unavailable"
)

wanted = {
    "M01_primary_results.tsv",
    "M01_primary_results.tsv.gz"
}

bulk_candidates = []
manifest_candidates = set()

for folder in bulk_roots:

    for current, directories, files in os.walk(
        folder, followlinks=False
    ):

        directories[:] = sorted(
            d for d in directories
            if d not in PRUNED
            and not d.endswith("-env")
            and not d.startswith(".")
        )

        parent = Path(current)

        for name in files:

            path = parent / name

            if path.is_symlink():
                continue

            if name in wanted:
                bulk_candidates.append(path)

            if (
                name == "validation.json"
                or (
                    name.endswith(".json")
                    and "validation" in name.lower()
                )
            ):
                manifest_candidates.add(path)

require(
    bool(bulk_candidates),
    "Original M01_primary bulk result not found"
)


def contains_digest(value, digest):

    if isinstance(value, str):
        return value.lower() == digest.lower()

    if isinstance(value, dict):
        return any(
            contains_digest(x, digest)
            for x in value.values()
        )

    if isinstance(value, list):
        return any(
            contains_digest(x, digest)
            for x in value
        )

    return False


def historical_manifest_for(path):

    digest = sha(path)

    nearby = []

    for ancestor in path.parents:

        if not ancestor.is_relative_to(SCRATCH):
            break

        candidate = ancestor / "validation.json"

        if candidate.is_file():
            nearby.append(candidate)

    manifests = list(dict.fromkeys(
        nearby + sorted(manifest_candidates)
    ))

    for manifest in manifests:

        try:
            report = read(manifest)
        except (
            OSError,
            ValueError,
            UnicodeDecodeError
        ):
            continue

        if contains_digest(report, digest):

            return manifest

    return None


def historical_verify(path, role):

    manifest = historical_manifest_for(path)

    require(
        manifest is not None,
        "Historical checksum not recovered for "
        + str(path)
    )

    protect(path)
    protect(manifest)

    source_inventory.append({
        "role": role,
        "source_path": str(path.relative_to(ROOT)),
        "source_sha256": protected[path],
        "historical_manifest": str(
            manifest.relative_to(ROOT)
        ),
        "historical_checksum_verified": True
    })

    return path


eligible = []

for path in sorted(bulk_candidates):

    manifest = historical_manifest_for(path)

    print(
        "Bulk candidate:",
        path.relative_to(ROOT),
        "| verified:", manifest is not None
    )

    if manifest is not None:

        eligible.append(path)

require(
    bool(eligible),
    "No checksum-verified M01 primary result found"
)

override = os.environ.get(
    "IGA_BULK_PRIMARY_RESULTS", ""
)

if override:

    bulk_path = Path(override).resolve()

    require(
        bulk_path in eligible,
        "Selected bulk result lacks historical verification"
    )

else:

    require(
        len({sha(path) for path in eligible}) == 1,
        "Different verified M01 results found. "
        "Select the intended original result with "
        "IGA_BULK_PRIMARY_RESULTS."
    )

    bulk_path = eligible[0]

bulk_path = historical_verify(
    bulk_path,
    "bulk_primary_edgeR"
)

bulk_source = table(bulk_path)

print("Selected bulk result:", bulk_path)

print("Bulk result columns:")

print(bulk_source.columns.tolist())


print("\n===== 3. HARMONISE BULK GENE IDENTIFIERS =====")

# Use explicit Ensembl identifiers only.
# Never silently map gene symbols or Entrez IDs.

def normalised_column(name):

    return re.sub(
        r"[^a-z0-9]",
        "",
        str(name).lower()
    )


def choose_column(frame, aliases, role):

    aliases = {
        normalised_column(x)
        for x in aliases
    }

    candidates = [
        col for col in frame.columns
        if normalised_column(col) in aliases
    ]

    require(
        bool(candidates),
        f"Missing {role}; available columns: "
        + str(frame.columns.tolist())
    )

    if len(candidates) > 1:

        first = frame[candidates[0]]

        for col in candidates[1:]:

            require(
                first.equals(frame[col]),
                f"Ambiguous {role}: {candidates}"
            )

    return candidates[0]


def stable_ids(series):

    values = series.astype(str).str.strip()

    valid = values.str.fullmatch(
        r"ENSG[0-9]+(?:\.[0-9]+)?"
    )

    ids = values.str.replace(
        r"\.[0-9]+$",
        "",
        regex=True
    )

    return ids.where(valid), valid



# Recover historical mappings from the completed
# bulk annotation and enrichment checkpoints.
# Never infer mappings from gene symbols.

print("\n===== RECOVER HISTORICALLY SUPPORTED MAPPINGS =====")

historical_roots = [
    (
        SCRATCH / "gse89408-historical-annotation.kO0NKd",
        "historical_annotation_reconciliation_completed"
    ),
    (
        BULK_ORA,
        "functional_pathway_ora_passed"
    ),
    (
        BULK_GSEA,
        "ranked_gene_set_enrichment_passed"
    ),
    (
        BULK_REPLAY / "stages/historical",
        "historical_annotation_reconciliation_completed"
    )
]

require(
    "feature_id" in bulk_source.columns,
    "Original bulk feature identifier is missing"
)

bulk_features = bulk_source["feature_id"].astype(str)

require(
    bulk_features.is_unique
    and bulk_features.notna().all(),
    "Original bulk feature identifiers are not unique"
)

original_feature_set = set(bulk_features)

def norm(value):

    return re.sub(
        r"[^a-z0-9]",
        "",
        str(value).lower()
    )


def verified_tables(folder, status):

    report_path = folder / "validation.json"

    if not report_path.is_file():
        return

    report = read(report_path)

    require(
        report.get("status") == status,
        f"Unexpected historical annotation status: {folder}"
    )

    inventory = report.get(
        "output_sha256",
        report.get("output_checksums", {})
    )

    require(
        isinstance(inventory, dict),
        "Invalid historical checksum inventory"
    )

    for name, expected in sorted(inventory.items()):

        if not isinstance(expected, str):
            continue

        if not re.fullmatch(
            r"[a-fA-F0-9]{64}",
            expected
        ):
            continue

        if not name.endswith((".tsv", ".tsv.gz", ".csv")):
            continue

        path = (folder / name).resolve()

        if not path.is_relative_to(folder):
            continue

        if not path.is_file():
            continue

        if path.stat().st_size > 100_000_000:
            continue

        require(
            sha(path) == expected.lower(),
            f"Historical table checksum differs: {path}"
        )

        yield path, report_path


def read_mapping_table(path, **kwargs):

    separator = "," if path.name.endswith(".csv") else "\t"

    return pd.read_csv(
        path,
        sep=separator,
        dtype=str,
        keep_default_na=False,
        low_memory=False,
        **kwargs
    )


feature_aliases = {
    "featureid",
    "originalfeatureid",
    "bulkfeatureid",
    "originalid",
    "sourcefeatureid",
    "originalfeature"
}

historical_id_aliases = {
    "ensemblgeneid",
    "ensemblid",
    "geneid",
    "mappedensemblgeneid",
    "mappedensemblid",
    "modernensemblgeneid",
    "modernensemblid",
    "historicalensemblgeneid",
    "historicallysupportedensemblgeneid",
    "strictensemblgeneid",
    "stableensemblgeneid",
    "candidateensemblgeneid",
    "resolvedensemblgeneid",
    "mappedgeneid"
}

strict_statuses = {
    "historicallysupportedunique",
    "historicallysupporteduniquemapping",
    "historicallysupporteduniquegene",
    "stricthistoricallysupportedunique",
    "historicalunique",
    "historicaluniqueconfirmed"
}

strict_boolean_fields = {
    "historicallysupportedunique",
    "historicallysupporteduniquemapping",
    "stricteligible",
    "strictmappingeligible",
    "historicalunique"
}

mapping_candidates = []
mapping_diagnostics = []

seen_paths = set()

for folder, status in historical_roots:

    for path, manifest in verified_tables(folder, status):

        if path in seen_paths:
            continue

        seen_paths.add(path)

        header = read_mapping_table(path, nrows=0)

        feature_columns = [
            column for column in header.columns
            if norm(column) in feature_aliases
        ]

        gene_columns = [
            column for column in header.columns
            if norm(column) in historical_id_aliases
            or "ensembl" in norm(column)
        ]

        if not feature_columns or not gene_columns:
            continue

        frame = read_mapping_table(path)

        diagnostic = {
            "path": str(path.relative_to(ROOT)),
            "rows": len(frame),
            "columns": ";".join(frame.columns),
            "historical_manifest":
                str(manifest.relative_to(ROOT))
        }

        # Identify the original bulk feature key
        # through exact overlap, not row order.

        feature_matches = []

        for column in feature_columns:

            overlap = len(
                set(frame[column]) & original_feature_set
            )

            feature_matches.append((overlap, column))

        feature_matches.sort(
            key=lambda x: (-x[0], x[1])
        )

        overlap, feature_column = feature_matches[0]

        diagnostic["bulk_feature_overlap"] = overlap

        if overlap < 100:
            diagnostic["decision"] = "insufficient_feature_overlap"
            mapping_diagnostics.append(diagnostic)
            continue

        # Establish strict historical support.
        #
        # Accept explicit historical support fields
        # or a verified output specifically labelled
        # as a strict representation in ORA/GSEA.
        #
        # Do not accept expanded or provisional mappings.

        strict_masks = []

        for column in frame.columns:

            key = norm(column)

            if key in strict_boolean_fields:

                mask = frame[column].map(norm).isin(
                    ["true", "1", "yes"]
                )

                if mask.any():

                    strict_masks.append(
                        (column, mask.to_numpy())
                    )

            if (
                "status" in key
                or "mapping" in key
                or "historical" in key
                or "confidence" in key
            ):

                mask = frame[column].map(norm).isin(
                    strict_statuses
                )

                if mask.any():

                    strict_masks.append(
                        (column, mask.to_numpy())
                    )

        if strict_masks:

            evidence_field = strict_masks[0][0]
            strict_mask = strict_masks[0][1]

            require(
                all(
                    np.array_equal(strict_mask, other)
                    for _, other in strict_masks[1:]
                ),
                f"Conflicting strict mapping flags: {path}"
            )

        else:

            tokens = re.split(
                r"[^a-z0-9]+",
                path.name.lower()
            )

            is_strict_output = (
                folder in [BULK_ORA, BULK_GSEA]
                and "strict" in tokens
                and not any(
                    x in tokens
                    for x in [
                        "expanded",
                        "provisional",
                        "alias"
                    ]
                )
            )

            if not is_strict_output:

                diagnostic["decision"] = (
                    "no_explicit_strict_support_field"
                )

                mapping_diagnostics.append(diagnostic)
                continue

            strict_mask = np.ones(
                len(frame), dtype=bool
            )

            evidence_field = (
                "checksum_verified_strict_enrichment_output"
            )

        # Restrict to historically supported records.
        # Keep only syntactically valid Ensembl IDs.

        strict_frame = frame.loc[strict_mask].copy()

        possible_mappings = []

        for column in gene_columns:

            ids, valid_ids = stable_ids(
                strict_frame[column]
            )

            valid_count = int(valid_ids.sum())

            if valid_count < 100:
                continue

            pairs = pd.DataFrame({
                "feature_id":
                    strict_frame.loc[
                        valid_ids,
                        feature_column
                    ].astype(str),

                "gene_id":
                    ids.loc[valid_ids].astype(str)
            })

            pairs = pairs[
                pairs["feature_id"].ne("")
            ].drop_duplicates()

            # Reject every ambiguous feature and every
            # multiply mapped Ensembl ID before restricting
            # to the primary tested feature inventory.
            #
            # No selection by effect size or p-value.

            ambiguous_features = set(
                pairs.loc[
                    pairs["feature_id"].duplicated(
                        keep=False
                    ),
                    "feature_id"
                ]
            )

            ambiguous_genes = set(
                pairs.loc[
                    pairs["gene_id"].duplicated(
                        keep=False
                    ),
                    "gene_id"
                ]
            )

            pairs = pairs[
                ~pairs["feature_id"].isin(
                    ambiguous_features
                )
                & ~pairs["gene_id"].isin(
                    ambiguous_genes
                )
            ].copy()

            pairs = pairs[
                pairs["feature_id"].isin(
                    original_feature_set
                )
            ].sort_values("feature_id")

            require(
                pairs["feature_id"].is_unique
                and pairs["gene_id"].is_unique,
                "Ambiguous identifiers survived filtering"
            )

            if len(pairs) < 100:
                continue

            possible_mappings.append({
                "gene_column": column,
                "pairs": pairs.reset_index(drop=True),
                "ambiguous_features_removed":
                    len(ambiguous_features),
                "ambiguous_genes_removed":
                    len(ambiguous_genes)
            })

        if not possible_mappings:

            diagnostic["decision"] = (
                "no_eligible_one_to_one_mapping"
            )

            mapping_diagnostics.append(diagnostic)
            continue

        possible_mappings.sort(
            key=lambda x: (
                -len(x["pairs"]),
                x["gene_column"]
            )
        )

        selected = possible_mappings[0]

        mapping = selected["pairs"]

        # Multiple Ensembl columns are acceptable
        # only if their overlapping identities agree.

        conflicting = False

        for alternative in possible_mappings[1:]:

            common = mapping.merge(
                alternative["pairs"],
                on="feature_id",
                suffixes=("_a", "_b"),
                validate="one_to_one"
            )

            if not common["gene_id_a"].equals(
                common["gene_id_b"]
            ):

                conflicting = True
                break

        if conflicting:

            diagnostic["decision"] = (
                "conflicting_ensembl_columns"
            )

            mapping_diagnostics.append(diagnostic)
            continue

        diagnostic.update({
            "decision": "candidate_mapping",
            "feature_column": feature_column,
            "gene_column": selected["gene_column"],
            "strict_evidence_field": evidence_field,
            "eligible_one_to_one_features": len(mapping),
            "ambiguous_features_removed":
                selected["ambiguous_features_removed"],
            "ambiguous_genes_removed":
                selected["ambiguous_genes_removed"]
        })

        mapping_diagnostics.append(diagnostic)

        mapping_candidates.append({
            "path": path,
            "manifest": manifest,
            "mapping": mapping,
            "diagnostic": diagnostic
        })

        print(
            "Verified candidate:",
            path.relative_to(ROOT),
            "| one-to-one features:", len(mapping),
            "| evidence:", evidence_field
        )

save(
    pd.DataFrame(mapping_diagnostics),
    "historical_mapping_discovery.tsv"
)

require(
    bool(mapping_candidates),
    "No explicitly supported historical mapping recovered. "
    "Inspect historical_mapping_discovery.tsv."
)

mapping_candidates.sort(
    key=lambda x: (
        -len(x["mapping"]),
        str(x["path"])
    )
)

selected = mapping_candidates[0]

mapping = selected["mapping"]

# Require agreement among recovered historical mappings.
# Prefer the largest supported mapping inventory rather
# than combining potentially different representations.

for alternative in mapping_candidates[1:]:

    common = mapping.merge(
        alternative["mapping"],
        on="feature_id",
        suffixes=("_a", "_b"),
        validate="one_to_one"
    )

    require(
        common["gene_id_a"].equals(
            common["gene_id_b"]
        ),
        "Different historical mapping candidates disagree: "
        + str(alternative["path"])
    )

require(
    len(mapping) >= 10000,
    "Insufficient historically supported primary features"
)

protect(selected["path"])
protect(selected["manifest"])

source_inventory.append({
    "role": "historically_supported_bulk_feature_mapping",

    "source_path":
        str(selected["path"].relative_to(ROOT)),

    "source_sha256":
        protected[selected["path"]],

    "historical_manifest":
        str(selected["manifest"].relative_to(ROOT)),

    "historical_checksum_verified": True
})

mapping_lookup = mapping.set_index(
    "feature_id"
)["gene_id"]

canonical = bulk_features.map(mapping_lookup)

valid = canonical.notna()

id_column = "feature_id"

require(
    canonical[valid].is_unique
    and valid.sum() == len(mapping),
    "Recovered mapping changed original feature identities"
)

save(
    mapping,
    "verified_historical_feature_to_ensembl_mapping.tsv"
)

mapping_review = pd.DataFrame({
    "feature_id": bulk_features,
    "gene_id": canonical,
    "historical_mapping_accepted": valid
})

mapping_review["mapping_status"] = np.where(
    valid,
    "historically_supported_one_to_one",
    "unresolved_or_excluded"
)

save(
    mapping_review,
    "complete_bulk_feature_mapping_review.tsv"
)

mapping_provenance = {
    "status": "historical_identifier_recovery_passed",

    "mapping_source":
        str(selected["path"].relative_to(ROOT)),

    "mapping_source_sha256":
        sha(selected["path"]),

    "historical_manifest":
        str(selected["manifest"].relative_to(ROOT)),

    "historical_manifest_sha256":
        sha(selected["manifest"]),

    "original_bulk_features": len(bulk_source),

    "historically_supported_primary_features":
        int(valid.sum()),

    "unresolved_primary_features":
        int((~valid).sum()),

    "strict_evidence":
        selected["diagnostic"],

    "historical_candidates_reviewed":
        len(mapping_candidates),

    "one_to_one_mapping_verified": True,

    "original_feature_ids_preserved": True,

    "gene_symbol_matching_performed": False,

    "ambiguous_feature_aggregation_performed": False,

    "new_annotation_reference_downloaded": False
}

write(
    RUN/"historical_mapping_provenance.json",
    mapping_provenance
)

print(
    "Selected mapping:",
    selected["path"].relative_to(ROOT)
)

print("Original bulk features:", len(bulk_source))
print("Historically mapped features:", int(valid.sum()))
print("Unresolved features:", int((~valid).sum()))

print("PASS: Historical mapping checksum verified.")
print("PASS: Exact feature-to-Ensembl mapping.")
print("PASS: Ambiguous mappings excluded.")

fc_column = choose_column(
    bulk_source,
    ["logFC", "edgeR_logFC", "edgeR_log2FC",
     "log2FoldChange"],
    "bulk log2 fold change"
)

f_column = choose_column(
    bulk_source,
    ["F", "edgeR_F", "QLF", "QLF_statistic"],
    "bulk QL F statistic"
)

p_column = choose_column(
    bulk_source,
    ["PValue", "pvalue", "edgeR_PValue",
     "edgeR_pvalue"],
    "bulk nominal p-value"
)

q_column = choose_column(
    bulk_source,
    ["FDR", "edgeR_FDR", "padj", "adj.P.Val"],
    "bulk adjusted p-value"
)

bulk = pd.DataFrame({
    "bulk_original_gene_id":
        bulk_source[id_column].astype(str),

    "gene_id": canonical,

    "bulk_log2FC": pd.to_numeric(
        bulk_source[fc_column], errors="raise"
    ),

    "bulk_QLF": pd.to_numeric(
        bulk_source[f_column], errors="raise"
    ),

    "bulk_pvalue": pd.to_numeric(
        bulk_source[p_column], errors="raise"
    ),

    "bulk_FDR": pd.to_numeric(
        bulk_source[q_column], errors="raise"
    )
})

excluded_identifiers = bulk[
    ~valid
].copy()

save(
    excluded_identifiers,
    "bulk_unmapped_identifier_review.tsv"
)

bulk = bulk[valid].copy()

require(
    bulk["gene_id"].is_unique,
    "Duplicate stable Ensembl IDs after version removal. "
    "Do not aggregate ambiguous bulk effects."
)

bulk["bulk_tested"] = (
    np.isfinite(bulk["bulk_log2FC"])
    & np.isfinite(bulk["bulk_QLF"])
    & np.isfinite(bulk["bulk_pvalue"])
    & np.isfinite(bulk["bulk_FDR"])
)

tested = bulk["bulk_tested"]

require(
    bulk.loc[tested, "bulk_QLF"].ge(0).all()
    and bulk.loc[tested, "bulk_pvalue"].between(0, 1).all()
    and bulk.loc[tested, "bulk_FDR"].between(0, 1).all()
    and tested.sum() >= 10000,
    "Invalid bulk statistical inventory"
)

bulk["bulk_signed_QLF"] = (
    np.sign(bulk["bulk_log2FC"])
    * np.sqrt(
        bulk["bulk_QLF"].where(
            bulk["bulk_QLF"] >= 0
        )
    )
)

bulk["bulk_discovery"] = (
    tested
    & bulk["bulk_FDR"].lt(ALPHA)
)

save(
    bulk,
    "harmonised_bulk_primary_results.tsv.gz"
)

print("Original bulk rows:", len(bulk_source))
print("Mapped bulk rows:", len(bulk))
print("Tested bulk genes:", int(tested.sum()))
print("Bulk FDR discoveries:",
      int(bulk["bulk_discovery"].sum()))

print("PASS: Stable Ensembl identifiers are unique.")


print("\n===== 4. RECOVER BULK GSEA PATHWAY RESULTS =====")

bulk_pathway_tables = []

for database in DATABASES:

    filename = f"strict_{database}_edgeR_results.tsv"

    path = BULK_GSEA / "results" / filename

    require(
        path.is_file(),
        f"Historical strict GSEA file missing: {path}"
    )

    historical_verify(
        path,
        f"bulk_strict_GSEA_{database}"
    )

    source = table(path)

    print(
        database,
        "historical columns:",
        source.columns.tolist()
    )

    term_column = choose_column(
        source,
        ["pathway", "term_id", "pathway_id"],
        "bulk pathway identifier"
    )

    nes_column = choose_column(
        source,
        ["NES", "normalised_enrichment_score",
         "normalized_enrichment_score"],
        "bulk NES"
    )

    q_column = choose_column(
        source,
        ["FDR", "padj", "adjusted_pvalue"],
        "bulk GSEA FDR"
    )

    frame = pd.DataFrame({
        "database": database,

        "term_id":
            source[term_column].astype(str),

        "bulk_NES": pd.to_numeric(
            source[nes_column], errors="raise"
        ),

        "bulk_GSEA_FDR": pd.to_numeric(
            source[q_column], errors="raise"
        )
    })

    size_candidates = [
        col for col in source.columns
        if normalised_column(col) in {
            "size", "pathwaysize", "effectivesize"
        }
    ]

    if len(size_candidates) == 1:

        frame["bulk_effective_size"] = pd.to_numeric(
            source[size_candidates[0]],
            errors="raise"
        )

    else:

        frame["bulk_effective_size"] = np.nan

    require(
        frame["term_id"].is_unique
        and frame["bulk_GSEA_FDR"].dropna()
            .between(0, 1).all(),
        "Invalid bulk pathway result inventory"
    )

    bulk_pathway_tables.append(frame)

bulk_pathways = pd.concat(
    bulk_pathway_tables,
    ignore_index=True
)

require(
    not bulk_pathways.duplicated(
        ["database", "term_id"]
    ).any(),
    "Duplicate bulk pathway keys"
)

save(
    bulk_pathways,
    "harmonised_bulk_pathway_results.tsv"
)

# Verify original reference membership consistency.

old_membership = historical_verify(
    BULK_ORA / "results/pathway_memberships.tsv",
    "original_bulk_pathway_memberships"
)

require(
    sha(old_membership)
    == reference_provenance[
        "original_membership_sha256"
    ],
    "Single-cell and bulk reference provenance differs"
)

save(
    pd.DataFrame(source_inventory),
    "historical_bulk_source_inventory.tsv"
)

print("PASS: Bulk GO BP and Reactome results.")
print("PASS: Historical membership provenance reconciled.")


print("\n===== 5. FREEZE INTEGRATION CONFIGURATION =====")

configuration = {
    "source_program_sha256": sha(Path(__file__)),
    "bulk_dataset": "GSE89408",
    "bulk_contrast": "RA_minus_HC",
    "bulk_model": "M01_primary_edgeR_age_sex_adjusted",
    "single_cell_dataset": "GSE200815",
    "single_cell_contrast": "RA_minus_PsA",
    "single_cell_model": "B2_unadjusted_edgeR_pseudobulk",
    "primary_lineages": PRIMARY,
    "databases": DATABASES,
    "gene_mapping": "historically_supported_one_to_one_feature_to_Ensembl",
    "historical_mapping_provenance_sha256":
        sha(RUN/"historical_mapping_provenance.json"),
    "gene_version_removal": True,
    "duplicate_gene_ids_permitted": False,
    "gene_symbol_matching_permitted": False,
    "pathway_mapping": "exact_database_and_term_ID",
    "bulk_GSEA_representation": "strict_edgeR",
    "single_cell_GSEA_representation": "native_B2_edgeR",
    "FDR_review_threshold": ALPHA,
    "large_effect_review_threshold": LARGE_EFFECT,
    "redundancy_Jaccard_threshold":
        PATHWAY_REDUNDANCY_JACCARD,
    "effect_size_meta_analysis": False,
    "pvalue_combination": False,
    "new_hypothesis_tests": False,
    "same_contrast_replication_claimed": False,
    "cross_study_directional_comparison": True,
    "causal_interpretation": False,
    "therapeutic_target_validation": False
}

write(
    RUN/"configuration.json",
    configuration
)

print("PASS: Descriptive cross-study integration only.")


print("\n===== 6. COMPLETE GENE-LEVEL INTEGRATION =====")

gene_keys = ["annotation", "gene_id"]

require(
    single["gene_id"].astype(str).str.fullmatch(
        r"ENSG[0-9]+"
    ).all(),
    "Unexpected single-cell gene identifiers"
)

single["single_cell_tested"] = (
    single["edgeR_pvalue"].notna()
    & np.isfinite(single["edgeR_log2FC"])
)

single["single_cell_discovery"] = (
    single["single_cell_tested"]
    & single["edgeR_FDR"].lt(ALPHA)
)

# Preserve all original single-cell gene-lineage
# records, including unmapped and untested genes.

integrated_genes = single.merge(
    bulk,
    on="gene_id",
    how="left",
    validate="many_to_one",
    sort=False,
    indicator="bulk_mapping_status"
)

integrated_genes = integrated_genes.merge(
    gene_robustness[[
        *gene_keys,
        "arms_tested",
        "arms_same_direction_as_B2",
        "arms_FDR_same_direction_as_B2",
        "all_seven_arms_tested_same_direction",
        "all_seven_arms_FDR_same_direction"
    ]],
    on=gene_keys,
    how="left",
    validate="one_to_one"
)

require(
    len(integrated_genes) == 100614,
    "Gene integration altered the original inventory"
)

integrated_genes["comparable_tested_gene"] = (
    integrated_genes["single_cell_tested"]
    & integrated_genes["bulk_tested"].eq(True)
)

integrated_genes["same_expression_direction"] = (
    integrated_genes["comparable_tested_gene"]
    & (
        np.sign(integrated_genes["edgeR_log2FC"])
        == np.sign(integrated_genes["bulk_log2FC"])
    )
    & integrated_genes["edgeR_log2FC"].ne(0)
)

integrated_genes["both_studies_FDR_below_0_05"] = (
    integrated_genes["single_cell_discovery"]
    & integrated_genes["bulk_discovery"].eq(True)
)

integrated_genes["shared_directional_discovery"] = (
    integrated_genes["both_studies_FDR_below_0_05"]
    & integrated_genes["same_expression_direction"]
)

integrated_genes["opposite_direction_discovery"] = (
    integrated_genes["both_studies_FDR_below_0_05"]
    & (
        integrated_genes["edgeR_log2FC"]
        * integrated_genes["bulk_log2FC"] < 0
    )
)

integrated_genes["same_direction_large_effect_both"] = (
    integrated_genes["shared_directional_discovery"]
    & integrated_genes["edgeR_log2FC"].abs().ge(
        LARGE_EFFECT
    )
    & integrated_genes["bulk_log2FC"].abs().ge(
        LARGE_EFFECT
    )
)

gene_summary_rows = []

for lineage in PRIMARY:

    frame = integrated_genes[
        integrated_genes["annotation"] == lineage
    ]

    comparable = frame[
        frame["comparable_tested_gene"]
    ]

    require(
        len(frame) == 33538
        and len(comparable) >= 100,
        "Insufficient gene-level integration coverage"
    )

    rho, pearson, direction = correlations(
        comparable["bulk_log2FC"],
        comparable["edgeR_log2FC"]
    )

    rank_rho, _, _ = correlations(
        comparable["bulk_signed_QLF"],
        comparable["edgeR_signed_rank_statistic"]
    )

    gene_summary_rows.append({
        "annotation": lineage,

        "original_single_cell_genes": len(frame),

        "single_cell_tested_genes": int(
            frame["single_cell_tested"].sum()
        ),

        "comparable_tested_genes": len(comparable),

        "single_cell_tested_without_comparable_bulk":
            int(frame["single_cell_tested"].sum())
            - len(comparable),

        "log2FC_spearman": rho,

        "log2FC_pearson": pearson,

        "signed_QLF_spearman": rank_rho,

        "same_direction_fraction": direction,

        "single_cell_discoveries": int(
            frame["single_cell_discovery"].sum()
        ),

        "both_studies_discoveries": int(
            frame["both_studies_FDR_below_0_05"].sum()
        ),

        "shared_directional_discoveries": int(
            frame["shared_directional_discovery"].sum()
        ),

        "opposite_direction_discoveries": int(
            frame["opposite_direction_discovery"].sum()
        ),

        "same_direction_large_effect_both": int(
            frame["same_direction_large_effect_both"].sum()
        ),

        "same_contrast_independent_replication": False
    })

gene_summary = pd.DataFrame(gene_summary_rows)

save(
    integrated_genes,
    "integrated_bulk_single_cell_gene_evidence.tsv.gz"
)

save(
    gene_summary,
    "cross_study_gene_concordance.tsv"
)

save(
    integrated_genes[
        integrated_genes["shared_directional_discovery"]
    ],
    "shared_directional_gene_candidates.tsv"
)

save(
    integrated_genes[
        integrated_genes["opposite_direction_discovery"]
    ],
    "opposite_direction_gene_candidates.tsv"
)

print(gene_summary.to_string(index=False))


print("\n===== 7. COMPLETE PATHWAY-LEVEL INTEGRATION =====")

pathway_keys = [
    "annotation", "database", "term_id"
]

integrated_pathways = pathways.merge(
    bulk_pathways,
    on=["database", "term_id"],
    how="left",
    validate="many_to_one",
    sort=False,
    indicator="bulk_pathway_mapping_status"
)

require(
    len(integrated_pathways) == 17462,
    "Pathway integration altered original inventory"
)

integrated_pathways["comparable_pathway"] = (
    np.isfinite(integrated_pathways["NES"])
    & np.isfinite(integrated_pathways["bulk_NES"])
    & integrated_pathways["FDR"].notna()
    & integrated_pathways["bulk_GSEA_FDR"].notna()
)

integrated_pathways["same_enrichment_direction"] = (
    integrated_pathways["comparable_pathway"]
    & (
        np.sign(integrated_pathways["NES"])
        == np.sign(integrated_pathways["bulk_NES"])
    )
    & integrated_pathways["NES"].ne(0)
)

integrated_pathways["bulk_GSEA_discovery"] = (
    integrated_pathways["bulk_GSEA_FDR"].lt(ALPHA)
)

integrated_pathways["both_studies_GSEA_discovery"] = (
    integrated_pathways["FDR"].lt(ALPHA)
    & integrated_pathways["bulk_GSEA_discovery"]
)

integrated_pathways["shared_directional_pathway"] = (
    integrated_pathways["both_studies_GSEA_discovery"]
    & integrated_pathways["same_enrichment_direction"]
)

integrated_pathways["opposite_direction_pathway"] = (
    integrated_pathways["both_studies_GSEA_discovery"]
    & (
        integrated_pathways["NES"]
        * integrated_pathways["bulk_NES"] < 0
    )
)

integrated_pathways["cross_study_multi_evidence_candidate"] = (
    integrated_pathways[
        "multi_evidence_pathway_candidate"
    ].eq(True)
    & integrated_pathways["shared_directional_pathway"]
)

integrated_pathways["identical_effective_size"] = (
    integrated_pathways["effective_size"]
    == integrated_pathways["bulk_effective_size"]
)

# Identical gene-set size does not imply
# identical gene membership.

integrated_pathways[
    "identical_effective_membership_verified"
] = False

pathway_summary_rows = []

for (lineage, database), frame in (
    integrated_pathways.groupby(
        ["annotation", "database"]
    )
):

    comparable = frame[
        frame["comparable_pathway"]
    ]

    require(
        len(comparable) >= 20,
        f"Insufficient exact pathway ID overlap: "
        f"{lineage}/{database}"
    )

    rho, pearson, direction = correlations(
        comparable["bulk_NES"],
        comparable["NES"]
    )

    pathway_summary_rows.append({
        "annotation": lineage,
        "database": database,
        "single_cell_pathways": len(frame),
        "comparable_pathways": len(comparable),
        "NES_spearman": rho,
        "NES_pearson": pearson,
        "same_direction_fraction": direction,

        "single_cell_GSEA_discoveries": int(
            frame["FDR"].lt(ALPHA).sum()
        ),

        "shared_directional_pathways": int(
            frame["shared_directional_pathway"].sum()
        ),

        "opposite_direction_pathways": int(
            frame["opposite_direction_pathway"].sum()
        ),

        "single_cell_multi_evidence_pathways": int(
            frame["multi_evidence_pathway_candidate"]
                .eq(True).sum()
        ),

        "cross_study_multi_evidence_candidates": int(
            frame["cross_study_multi_evidence_candidate"]
                .sum()
        )
    })

pathway_summary = pd.DataFrame(
    pathway_summary_rows
)

require(
    len(pathway_summary) == 6,
    "Incomplete pathway integration summary"
)

save(
    integrated_pathways,
    "integrated_bulk_single_cell_pathway_evidence.tsv.gz"
)

save(
    pathway_summary,
    "cross_study_pathway_concordance.tsv"
)

save(
    integrated_pathways[
        integrated_pathways["shared_directional_pathway"]
    ],
    "shared_directional_pathways.tsv"
)

save(
    integrated_pathways[
        integrated_pathways["opposite_direction_pathway"]
    ],
    "opposite_direction_pathways.tsv"
)

cross_candidates = integrated_pathways[
    integrated_pathways[
        "cross_study_multi_evidence_candidate"
    ]
].copy()

save(
    cross_candidates,
    "cross_study_multi_evidence_pathways.tsv"
)

print(pathway_summary.to_string(index=False))


print("\n===== 8. REDUCE PATHWAY MEMBERSHIP REDUNDANCY =====")

# Use the frozen historical reference memberships.
# These are reference sets, not necessarily identical
# to the effective tested set in each study.

pathway_sets = {
    key: set(frame["ensembl_gene_id"])
    for key, frame in membership.groupby(
        ["database", "term_id"]
    )
}

require(
    len(pathway_sets) == 16743,
    "Reference pathway set inventory differs"
)

# Greedy representative-based redundancy grouping.
# Compare only within lineage and enrichment direction.
# GO BP and Reactome can share a redundancy group.

redundancy_rows = []

for (lineage, direction), frame in (
    cross_candidates.groupby(
        ["annotation", "direction"],
        sort=True
    )
):

    frame = frame.sort_values(
        [
            "FDR",
            "bulk_GSEA_FDR",
            "database",
            "term_id"
        ]
    )

    representatives = []

    for record in frame.itertuples():

        key = (
            record.database,
            record.term_id
        )

        require(
            key in pathway_sets,
            "Candidate reference membership missing"
        )

        members = pathway_sets[key]

        best = None
        best_jaccard = 0.

        for representative in representatives:

            other = representative["members"]

            union = len(members | other)

            jaccard = (
                len(members & other)/union
                if union else 0.
            )

            if jaccard > best_jaccard:

                best = representative
                best_jaccard = jaccard

        if (
            best is None
            or best_jaccard < PATHWAY_REDUNDANCY_JACCARD
        ):

            best = {
                "group_id":
                    f"{lineage}__{direction}__"
                    f"{len(representatives)+1:03d}",

                "database": record.database,
                "term_id": record.term_id,
                "term_name": record.term_name,
                "members": members
            }

            representatives.append(best)

            best_jaccard = 1.

            is_representative = True

        else:

            is_representative = False

        redundancy_rows.append({
            "annotation": lineage,
            "direction": direction,
            "database": record.database,
            "term_id": record.term_id,
            "term_name": record.term_name,

            "redundancy_group": best["group_id"],

            "representative_database":
                best["database"],

            "representative_term_id":
                best["term_id"],

            "representative_term_name":
                best["term_name"],

            "reference_membership_Jaccard":
                best_jaccard,

            "is_representative":
                is_representative
        })

redundancy_columns = [
    "annotation", "direction", "database",
    "term_id", "term_name",
    "redundancy_group",
    "representative_database",
    "representative_term_id",
    "representative_term_name",
    "reference_membership_Jaccard",
    "is_representative"
]

redundancy = pd.DataFrame(
    redundancy_rows,
    columns=redundancy_columns
)

require(
    len(redundancy) == len(cross_candidates),
    "Incomplete pathway redundancy assignments"
)

save(
    redundancy,
    "cross_study_pathway_redundancy_groups.tsv"
)

representatives = redundancy[
    redundancy["is_representative"].eq(True)
].copy()

save(
    representatives,
    "nonredundant_pathway_representatives.tsv"
)

print("Cross-study pathway candidates:",
      len(cross_candidates))

print("Redundancy-group representatives:",
      len(representatives))


print("\n===== 9. INTEGRATE LEADING-EDGE GENES =====")

leading_integrated = leading.merge(
    integrated_genes[[
        "annotation",
        "gene_id",
        "edgeR_log2FC",
        "edgeR_FDR",
        "bulk_log2FC",
        "bulk_FDR",
        "bulk_tested",
        "same_expression_direction",
        "shared_directional_discovery",
        "all_omissions_retained_and_same_direction",
        "all_seven_arms_tested_same_direction"
    ]],
    on=["annotation", "gene_id"],
    how="left",
    validate="many_to_one"
)

leading_integrated = leading_integrated.merge(
    integrated_pathways[[
        *pathway_keys,
        "bulk_NES",
        "bulk_GSEA_FDR",
        "shared_directional_pathway",
        "cross_study_multi_evidence_candidate"
    ]],
    on=pathway_keys,
    how="left",
    validate="many_to_one"
)

leading_integrated = leading_integrated.merge(
    redundancy[[
        *pathway_keys,
        "redundancy_group"
    ]],
    on=pathway_keys,
    how="left",
    validate="many_to_one"
)

require(
    len(leading_integrated) == 52295,
    "Leading-edge membership inventory altered"
)

leading_integrated["bulk_gene_direction_support"] = (
    leading_integrated["bulk_tested"].eq(True)
    & leading_integrated["same_expression_direction"].eq(True)
    & leading_integrated["bulk_FDR"].lt(ALPHA)
)

leading_integrated[
    "bulk_gene_matches_pathway_direction"
] = (
    (
        leading_integrated["direction"].eq("RA")
        & leading_integrated["bulk_log2FC"].gt(0)
        & leading_integrated["edgeR_log2FC"].gt(0)
    )
    | (
        leading_integrated["direction"].eq("PsA")
        & leading_integrated["bulk_log2FC"].lt(0)
        & leading_integrated["edgeR_log2FC"].lt(0)
    )
)

leading_integrated["cross_study_leading_edge_support"] = (
    leading_integrated[
        "cross_study_multi_evidence_candidate"
    ].eq(True)
    & leading_integrated["bulk_gene_direction_support"]
    & leading_integrated[
        "bulk_gene_matches_pathway_direction"
    ]
)

save(
    leading_integrated,
    "integrated_leading_edge_gene_evidence.tsv.gz"
)

supported = leading_integrated[
    leading_integrated[
        "cross_study_leading_edge_support"
    ]
].copy()

# Count both raw pathway recurrence and
# recurrence after reference redundancy grouping.

candidate_priority = supported.groupby(
    ["annotation", "direction", "gene_id"],
    as_index=False
).agg(
    gene_symbol=("gene_symbol", "first"),

    bulk_log2FC=("bulk_log2FC", "first"),
    bulk_FDR=("bulk_FDR", "first"),

    single_cell_log2FC=("edgeR_log2FC", "first"),
    single_cell_FDR=("edgeR_FDR", "first"),

    supporting_pathway_memberships=(
        "term_id", "size"
    ),

    nonredundant_pathway_groups=(
        "redundancy_group", "nunique"
    ),

    single_cell_gene_discovery=(
        "shared_directional_discovery", "first"
    ),

    all_omission_directions_stable=(
        "all_omissions_retained_and_same_direction",
        "first"
    ),

    all_annotation_directions_stable=(
        "all_seven_arms_tested_same_direction",
        "first"
    )
)

candidate_priority[
    "ribosomal_symbol_review_flag"
] = candidate_priority["gene_symbol"].fillna(
    ""
).str.fullmatch(
    r"RP[SL][0-9][A-Z0-9]*"
)

candidate_priority[
    "proteasomal_symbol_review_flag"
] = candidate_priority["gene_symbol"].fillna(
    ""
).str.fullmatch(
    r"PSM[ABCD EFG][0-9]+".replace(" ", "")
)

candidate_priority[
    "validated_therapeutic_target"
] = False

candidate_priority = candidate_priority.sort_values(
    [
        "nonredundant_pathway_groups",
        "supporting_pathway_memberships",
        "bulk_FDR",
        "gene_id"
    ],
    ascending=[
        False, False, True, True
    ]
)

save(
    candidate_priority,
    "cross_study_candidate_gene_priority.tsv"
)

# Distinguish direct gene-level concordance
# from pathway-supported candidate genes.

high_support_genes = candidate_priority[
    candidate_priority[
        "single_cell_gene_discovery"
    ].eq(True)
    & candidate_priority[
        "all_omission_directions_stable"
    ].eq(True)
    & candidate_priority[
        "all_annotation_directions_stable"
    ].eq(True)
].copy()

save(
    high_support_genes,
    "stringent_cross_study_gene_candidates.tsv"
)

print("Supported leading-edge memberships:",
      len(supported))

print("Candidate gene-lineage-direction records:",
      len(candidate_priority))

print("Stringent candidate records:",
      len(high_support_genes))

print(
    candidate_priority.head(15).to_string(
        index=False
    )
)


print("\n===== 10. CROSS-LINEAGE EXPRESSION CONTEXT =====")

# Compare each candidate gene across all three
# single-cell lineages. This is descriptive and
# does not identify its cellular origin in bulk tissue.

context = integrated_genes[[
    "gene_id",
    "annotation",
    "edgeR_log2FC",
    "edgeR_FDR",
    "single_cell_tested"
]].copy()

wide_effect = context.pivot(
    index="gene_id",
    columns="annotation",
    values="edgeR_log2FC"
).reindex(
    columns=PRIMARY
).add_suffix("_log2FC")

wide_fdr = context.pivot(
    index="gene_id",
    columns="annotation",
    values="edgeR_FDR"
).reindex(
    columns=PRIMARY
).add_suffix("_FDR")

candidate_context = candidate_priority.merge(
    wide_effect.reset_index(),
    on="gene_id",
    how="left",
    validate="many_to_one"
).merge(
    wide_fdr.reset_index(),
    on="gene_id",
    how="left",
    validate="many_to_one"
)

candidate_context[
    "cellular_origin_of_bulk_effect_established"
] = False

save(
    candidate_context,
    "candidate_cross_lineage_expression_context.tsv"
)

candidate_summary_rows = []

for lineage in PRIMARY:

    genes_local = candidate_priority[
        candidate_priority["annotation"] == lineage
    ]

    paths_local = cross_candidates[
        cross_candidates["annotation"] == lineage
    ]

    groups_local = representatives[
        representatives["annotation"] == lineage
    ]

    candidate_summary_rows.append({
        "annotation": lineage,

        "cross_study_multi_evidence_pathways":
            len(paths_local),

        "reference_redundancy_groups":
            len(groups_local),

        "candidate_gene_lineage_direction_records":
            len(genes_local),

        "unique_candidate_genes":
            genes_local["gene_id"].nunique(),

        "direct_gene_level_concordance_candidates":
            int(
                genes_local[
                    "single_cell_gene_discovery"
                ].eq(True).sum()
            ),

        "stringent_candidate_gene_records":
            int(
                (
                    high_support_genes["annotation"]
                    == lineage
                ).sum()
            )
    })

candidate_summary = pd.DataFrame(
    candidate_summary_rows
)

save(
    candidate_summary,
    "cross_study_candidate_summary.tsv"
)

print(candidate_summary.to_string(index=False))


print("\n===== 11. GENERATE SIX SCIENTIFIC FIGURES =====")

def finish(fig, name):

    fig.tight_layout()

    fig.savefig(
        RUN/"figures"/name,
        dpi=200,
        bbox_inches="tight"
    )

    plt.close(fig)


def scatter_comparison(
    ax, frame, x_column, y_column, selected
):

    ordinary = frame[~selected]
    highlighted = frame[selected]

    ax.scatter(
        ordinary[x_column],
        ordinary[y_column],
        s=6,
        alpha=.25,
        color="grey",
        rasterized=True
    )

    ax.scatter(
        highlighted[x_column],
        highlighted[y_column],
        s=17,
        alpha=.8,
        color="#4879bd",
        label="Shared directional discoveries"
    )

    ax.axhline(
        0,
        color="grey",
        linestyle="--",
        linewidth=.7
    )

    ax.axvline(
        0,
        color="grey",
        linestyle="--",
        linewidth=.7
    )


# FIGURE 1: Gene-effect concordance.

fig, axes = plt.subplots(
    1, 3,
    figsize=(16, 5)
)

for ax, lineage in zip(axes, PRIMARY):

    frame = integrated_genes[
        (
            integrated_genes["annotation"]
            == lineage
        )
        & integrated_genes["comparable_tested_gene"]
    ]

    scatter_comparison(
        ax,
        frame,
        "bulk_log2FC",
        "edgeR_log2FC",
        frame["shared_directional_discovery"]
    )

    rho = gene_summary.loc[
        gene_summary["annotation"] == lineage,
        "log2FC_spearman"
    ].iloc[0]

    ax.set_title(
        f"{lineage}\nSpearman rho = {rho:.3f}"
    )

    ax.set_xlabel("Bulk RA vs HC log2FC")
    ax.set_ylabel("Single-cell RA vs PsA log2FC")

fig.suptitle(
    "Cross-study gene-effect concordance\n"
    "Different disease contrasts; descriptive comparison"
)

finish(
    fig,
    "cross_study_gene_effect_concordance.png"
)


# FIGURE 2: Pathway NES concordance.

fig, axes = plt.subplots(
    3, 2,
    figsize=(12, 15)
)

for i, lineage in enumerate(PRIMARY):

    for j, database in enumerate(DATABASES):

        ax = axes[i, j]

        frame = integrated_pathways[
            (
                integrated_pathways["annotation"]
                == lineage
            )
            & (
                integrated_pathways["database"]
                == database
            )
            & integrated_pathways["comparable_pathway"]
        ]

        scatter_comparison(
            ax,
            frame,
            "bulk_NES",
            "NES",
            frame["shared_directional_pathway"]
        )

        rho = pathway_summary.loc[
            (
                pathway_summary["annotation"]
                == lineage
            )
            & (
                pathway_summary["database"]
                == database
            ),
            "NES_spearman"
        ].iloc[0]

        ax.set_title(
            f"{lineage}: {database}\n"
            f"Spearman rho = {rho:.3f}"
        )

        ax.set_xlabel("Bulk RA vs HC NES")
        ax.set_ylabel("Single-cell RA vs PsA NES")

fig.suptitle(
    "Cross-study pathway enrichment concordance"
)

finish(
    fig,
    "cross_study_pathway_NES_concordance.png"
)


# FIGURE 3: Pathway evidence inventory.

fig, ax = plt.subplots(
    figsize=(11, 6)
)

x = np.arange(len(PRIMARY))

sc_counts = integrated_pathways.groupby(
    "annotation"
)["multi_evidence_pathway_candidate"].sum()

cross_counts = candidate_summary.set_index(
    "annotation"
)["cross_study_multi_evidence_pathways"]

group_counts = candidate_summary.set_index(
    "annotation"
)["reference_redundancy_groups"]

for j, (series, label) in enumerate([
    (
        sc_counts,
        "Single-cell multi-evidence pathways"
    ),
    (
        cross_counts,
        "Cross-study directional support"
    ),
    (
        group_counts,
        "Redundancy-group representatives"
    )
]):

    ax.bar(
        x+(j-1)*.25,
        series.reindex(PRIMARY).to_numpy(),
        width=.23,
        label=label
    )

ax.set_xticks(x, PRIMARY)
ax.set_ylabel("Pathway-lineage records")
ax.set_title("Cross-study pathway evidence inventory")
ax.legend()

finish(
    fig,
    "cross_study_pathway_evidence_inventory.png"
)


# FIGURE 4: Representative pathway directions.

fig, axes = plt.subplots(
    1, 3,
    figsize=(19, 9)
)

representative_results = representatives.merge(
    cross_candidates[[
        *pathway_keys,
        "NES",
        "bulk_NES",
        "FDR"
    ]],
    on=pathway_keys,
    how="left",
    validate="one_to_one"
)

for ax, lineage in zip(axes, PRIMARY):

    frame = representative_results[
        representative_results["annotation"] == lineage
    ].sort_values(
        "FDR"
    ).head(10)

    if frame.empty:

        ax.text(
            .5, .5,
            "No shared representative pathways",
            transform=ax.transAxes,
            ha="center",
            va="center"
        )

        ax.set_yticks([])

    else:

        y = np.arange(len(frame))

        ax.barh(
            y-.17,
            frame["bulk_NES"],
            height=.32,
            label="Bulk"
        )

        ax.barh(
            y+.17,
            frame["NES"],
            height=.32,
            label="Single-cell"
        )

        ax.set_yticks(
            y,
            [
                str(name)[:48]
                for name in frame["term_name"]
            ],
            fontsize=7
        )

        ax.invert_yaxis()
        ax.legend(fontsize=8)

    ax.axvline(0, color="grey", linewidth=.7)
    ax.set_xlabel("Native enrichment score (NES)")
    ax.set_title(lineage)

fig.suptitle(
    "Representative cross-study pathway candidates\n"
    "Native rankings and disease contrasts differ"
)

finish(
    fig,
    "representative_cross_study_pathways.png"
)


# FIGURE 5: Prioritised leading-edge candidates.

fig, axes = plt.subplots(
    1, 3,
    figsize=(16, 8)
)

for ax, lineage in zip(axes, PRIMARY):

    frame = candidate_priority[
        candidate_priority["annotation"] == lineage
    ].head(15)

    if frame.empty:

        ax.text(
            .5, .5,
            "No candidates satisfy the rule",
            transform=ax.transAxes,
            ha="center",
            va="center"
        )

        ax.set_yticks([])

    else:

        labels = [
            (
                str(r.gene_symbol)
                if pd.notna(r.gene_symbol)
                else r.gene_id
            )
            + " (" + r.direction + ")"
            for r in frame.itertuples()
        ]

        y = np.arange(len(frame))

        ax.barh(
            y,
            frame["nonredundant_pathway_groups"]
        )

        ax.set_yticks(
            y,
            labels,
            fontsize=8
        )

        ax.invert_yaxis()

    ax.set_xlabel("Reference redundancy groups")
    ax.set_title(lineage)

fig.suptitle(
    "Cross-study leading-edge candidate recurrence"
)

finish(
    fig,
    "cross_study_leading_edge_candidates.png"
)


# FIGURE 6: Cross-lineage effect heatmap.

top_candidates = candidate_priority.head(30)

top_gene_ids = list(dict.fromkeys(
    top_candidates["gene_id"]
))

fig, ax = plt.subplots(
    figsize=(9, 12)
)

if not top_gene_ids:

    ax.text(
        .5, .5,
        "No cross-study gene candidates",
        transform=ax.transAxes,
        ha="center",
        va="center"
    )

    ax.set_xticks([])
    ax.set_yticks([])

else:

    effect_matrix = wide_effect.loc[
        top_gene_ids
    ].copy()

    effect_matrix.insert(
        0,
        "Bulk_RA_vs_HC",
        bulk.set_index("gene_id").loc[
            top_gene_ids,
            "bulk_log2FC"
        ].to_numpy()
    )

    values = effect_matrix.to_numpy(dtype=float)

    finite = np.abs(
        values[np.isfinite(values)]
    )

    vmax = (
        max(1., float(np.quantile(finite, .95)))
        if len(finite) else 1.
    )

    image = ax.imshow(
        np.ma.masked_invalid(values),
        aspect="auto",
        cmap="RdBu_r",
        vmin=-vmax,
        vmax=vmax
    )

    label_map = (
        candidate_priority[
            ["gene_id", "gene_symbol"]
        ]
        .drop_duplicates("gene_id")
        .set_index("gene_id")["gene_symbol"]
    )

    ax.set_yticks(
        range(len(top_gene_ids)),
        [
            str(label_map.get(g, g))
            if pd.notna(label_map.get(g, g))
            else g
            for g in top_gene_ids
        ],
        fontsize=8
    )

    ax.set_xticks(
        range(4),
        [
            "Bulk RA–HC",
            "Fibroblast RA–PsA",
            "Endothelial RA–PsA",
            "Myeloid RA–PsA"
        ],
        rotation=40,
        ha="right"
    )

    fig.colorbar(
        image,
        ax=ax,
        label="Observed log2 fold change"
    )

ax.set_title(
    "Cross-lineage context of prioritised genes"
)

finish(
    fig,
    "candidate_cross_lineage_effect_heatmap.png"
)

print("PASS: Six scientific figures generated.")


print("\n===== 12. FINAL SCIENTIFIC AND RESEARCH AUDIT =====")

require(
    len(gene_summary) == 3
    and len(pathway_summary) == 6
    and len(integrated_genes) == 100614
    and len(integrated_pathways) == 17462
    and len(leading_integrated) == 52295
    and len(list(
        (RUN/"figures").glob("*.png")
    )) == 6,
    "Incomplete final integration inventory"
)

require(
    len(cross_candidates) <= 421
    and len(representatives) <= len(cross_candidates)
    and len(high_support_genes) <= len(candidate_priority),
    "Candidate evidence hierarchy differs"
)

for path, expected in protected.items():

    require(
        sha(path) == expected,
        f"Protected input changed: {path}"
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
    RUN/"integration_governance.json",
    {
        "status":
            "descriptive_cross_study_integration_completed",

        "bulk_and_single_cell_contrasts_differ": True,

        "bulk_RA_HC_contrast": True,
        "single_cell_RA_PsA_contrast": True,

        "bulk_clinical_adjustment": "age_and_sex",
        "single_cell_clinical_adjustment": False,

        "identical_gene_set_effective_universes_verified":
            False,

        "pathway_membership_reference_redundancy_review":
            True,

        "combined_pvalues_calculated": False,
        "common_effect_meta_analysis_performed": False,

        "new_inferential_tests_performed": False,

        "same_contrast_replication_claimed": False,

        "validated_therapeutic_targets_claimed": False,

        "bulk_cellular_origin_established": False,

        "independent_donor_certification": False,

        "human_data_uploaded_to_github": False,

        "publication_approved": False
    }
)

report = {
    "status":
        "real_synovial_cross_transcriptomic_integration_review_ready",

    "audit_utc":
        datetime.now(timezone.utc).isoformat(),

    "published_commit": HEAD,
    "milestone": 5,

    "bulk_primary_result_file": str(
        bulk_path.relative_to(ROOT)
    ),

    "historical_bulk_source_files_verified":
        len(source_inventory),

    "original_bulk_gene_records":
        len(bulk_source),

    "harmonised_bulk_gene_records":
        len(bulk),

    "bulk_tested_genes":
        int(bulk["bulk_tested"].sum()),

    "bulk_FDR_discoveries":
        int(bulk["bulk_discovery"].sum()),

    "primary_single_cell_lineages": 3,

    "complete_integrated_gene_records":
        len(integrated_genes),

    "comparable_tested_gene_lineage_records":
        int(
            integrated_genes[
                "comparable_tested_gene"
            ].sum()
        ),

    "shared_directional_gene_discoveries":
        int(
            integrated_genes[
                "shared_directional_discovery"
            ].sum()
        ),

    "opposite_direction_gene_discoveries":
        int(
            integrated_genes[
                "opposite_direction_discovery"
            ].sum()
        ),

    "complete_integrated_pathway_records":
        len(integrated_pathways),

    "comparable_pathway_lineage_records":
        int(
            integrated_pathways[
                "comparable_pathway"
            ].sum()
        ),

    "shared_directional_pathways":
        int(
            integrated_pathways[
                "shared_directional_pathway"
            ].sum()
        ),

    "opposite_direction_pathways":
        int(
            integrated_pathways[
                "opposite_direction_pathway"
            ].sum()
        ),

    "original_single_cell_multi_evidence_pathways":
        421,

    "cross_study_multi_evidence_pathway_candidates":
        len(cross_candidates),

    "reference_redundancy_group_representatives":
        len(representatives),

    "complete_integrated_leading_edge_records":
        len(leading_integrated),

    "supported_leading_edge_membership_records":
        len(supported),

    "candidate_gene_lineage_direction_records":
        len(candidate_priority),

    "unique_candidate_genes":
        candidate_priority["gene_id"].nunique(),

    "stringent_cross_study_gene_candidates":
        len(high_support_genes),

    "scientific_figures_generated": 6,

    "historical_source_checksums_verified": True,
    "stable_Ensembl_identifier_mapping": True,
    "historically_supported_feature_mapping": True,
    "historical_mapping_provenance_sha256":
        sha(RUN/"historical_mapping_provenance.json"),
    "duplicate_gene_identifier_aggregation": False,
    "pathway_identifier_harmonisation_verified": True,

    "different_disease_contrasts_preserved": True,
    "negative_and_discordant_findings_preserved": True,

    "pvalue_combination_performed": False,
    "effect_size_meta_analysis_performed": False,
    "new_hypothesis_tests_performed": False,

    "same_contrast_independent_replication_performed":
        False,

    "causal_claims_made": False,
    "therapeutic_targets_validated": False,

    "protected_input_files": len(protected),

    "repository_unchanged": True,
    "human_data_uploaded_to_github": False,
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

write(
    RUN/"validation.json",
    report
)

print("\n===== FINAL GENE CONCORDANCE =====")

print(
    gene_summary.to_string(index=False)
)

print("\n===== FINAL PATHWAY CONCORDANCE =====")

print(
    pathway_summary.to_string(index=False)
)

print("\n===== FINAL CANDIDATE INVENTORY =====")

print(
    candidate_summary.to_string(index=False)
)

print("\n===== FINAL CROSS-TRANSCRIPTOMIC SUMMARY =====")

print(json.dumps({
    k: v for k, v in report.items()
    if k != "output_checksums"
}, indent=2))

print("\nCheckpoint:", RUN)

print("============================================================")
print("COMPLETE CODE 18Q PASSED")
print("BULK AND SINGLE-CELL RESULTS INTEGRATED")
print("DIFFERENT DISEASE CONTRASTS PRESERVED")
print("GENE AND PATHWAY CONCORDANCE COMPLETED")
print("LEADING-EDGE CANDIDATES PRIORITISED")
print("REFERENCE PATHWAY REDUNDANCY REVIEW COMPLETED")
print("NO P-VALUE COMBINATION OR META-ANALYSIS")
print("NO VALIDATED THERAPEUTIC TARGET CLAIMS")
print("NO HUMAN DATA UPLOADED TO GITHUB")
print("READY FOR COMPLETE CODE 18R")
print("============================================================")

