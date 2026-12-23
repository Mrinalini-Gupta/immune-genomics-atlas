import csv
import hashlib
import json
import re
import subprocess
import sys
import time
import zipfile

from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


ROOT = Path.cwd().resolve()
RUN = Path(sys.argv[1]).resolve()
SCRATCH = ROOT / "scratch"

HEAD = "a11a74b478da72941260e9bfd7ae8681bd6416ca"

BASE = "d5ea58003751d3cc5bc9e145f0b1cdbd21d5f122"

INTEGRATION = (
    SCRATCH /
    "real-synovial-cross-transcriptomic-integration-pfkX8ibE"
)

REGULATION = (
    SCRATCH /
    "real-synovial-functional-genomics-Smts3YJW"
)

RELEASE = (
    SCRATCH /
    "real-synovial-milestone-release-Lyqm99mF"
)

GWAS_URL = (
    "https://ftp.ebi.ac.uk/pub/databases/gwas/"
    "releases/latest/"
    "gwas-catalog-associations_ontology-annotated-full.zip"
)

CCRE_URL = (
    "https://downloads.wenglab.org/V3/GRCh38-cCREs.bed"
)

TRAITS = {'EFO_0000685': 'RA', 'MONDO_0008383': 'RA', 'EFO_0003778': 'PsA', 'MONDO_0011849': 'PsA'}

CHROMOSOMES = {
    str(i) for i in range(1, 23)
} | {"X", "Y"}

ALPHA_GWAS = 5e-8
PROMOTER_RADIUS = 2000
NEAR_RADIUS = 10000
DISTAL_RADIUS = 100000

started = time.monotonic()

protected = {}


def require(condition, message):

    if not condition:
        raise RuntimeError(message)


def now():

    return datetime.now(
        timezone.utc
    ).isoformat()


def sha(path):

    digest = hashlib.sha256()

    with Path(path).open("rb") as stream:

        for block in iter(
            lambda: stream.read(4194304),
            b""
        ):
            digest.update(block)

    return digest.hexdigest()


def read(path):

    return json.loads(
        Path(path).read_text()
    )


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


def save(frame, name):

    destination = RUN / name

    compression = (
        {
            "method": "gzip",
            "mtime": 0
        }
        if name.endswith(".gz")
        else None
    )

    frame.to_csv(
        destination,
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
        "Unexpected repository state"
    )


def protect(path, expected=None):

    path = Path(path).resolve()

    require(
        path.is_relative_to(SCRATCH)
        and path.is_file(),
        f"Unexpected protected source: {path}"
    )

    digest = sha(path)

    if expected is not None:

        require(
            digest == expected,
            f"Checksum mismatch: {path}"
        )

    if path in protected:

        require(
            protected[path] == digest,
            f"Protected input changed: {path}"
        )

    protected[path] = digest

    return path


def checkpoint(folder, status, commit):

    path = protect(
        folder / "validation.json"
    )

    manifest = read(path)

    require(
        manifest["status"] == status
        and manifest["published_commit"] == commit,
        f"Unexpected source checkpoint: {folder}"
    )

    return manifest


def verified(folder, manifest, relative):

    path = (folder / relative).resolve()

    require(
        path.is_relative_to(folder),
        "Invalid checkpoint output path"
    )

    return protect(
        path,
        manifest["output_checksums"][relative]
    )


def truth(values):

    values = values.astype(str).str.lower()

    require(
        values.isin(
            ["true", "false", "1", "0"]
        ).all(),
        "Unexpected Boolean column"
    )

    return values.isin(["true", "1"])


def normalize_chromosome(value):

    result = str(value).strip()

    result = re.sub(
        r"^chr",
        "",
        result,
        flags=re.IGNORECASE
    )

    return result


def download(url, path, validator):

    path = Path(path)

    metadata = path.with_name(
        path.name + ".provenance.json"
    )

    if path.exists() and metadata.exists():

        provenance = read(metadata)

        require(
            provenance["url"] == url
            and provenance["sha256"] == sha(path),
            f"Existing reference changed: {path}"
        )

        validator(path)

        print("PASS: Frozen reference reused:", path.name)

        return provenance

    require(
        not path.exists() and not metadata.exists(),
        "Incomplete frozen reference; inspect before recovery"
    )

    partial = path.with_suffix(
        path.suffix + ".download"
    )

    response = subprocess.run(
        [
            "curl",
            "--fail",
            "--location",
            "--retry", "3",
            "--connect-timeout", "30",
            "--max-time", "1800",
            "--silent",
            "--show-error",
            "--write-out", "%{url_effective}",
            "--output", str(partial),
            url
        ],
        check=True,
        capture_output=True,
        text=True
    )

    validator(partial)

    partial.replace(path)

    provenance = {
        "url": url,
        "effective_url": response.stdout.strip(),
        "retrieved_utc": now(),
        "bytes": path.stat().st_size,
        "sha256": sha(path),
        "publisher_checksum_independently_verified": False,
        "redistribution_approved": False
    }

    write(metadata, provenance)

    print(
        "PASS:", path.name,
        "| bytes:", path.stat().st_size,
        "| SHA256:", provenance["sha256"]
    )

    return provenance


guard()

require(
    RUN.is_relative_to(SCRATCH)
    and not (RUN/"validation.json").exists(),
    "Unexpected or completed checkpoint"
)


# ============================================================
# 1. VERIFY PUBLISHED AND COMPLETED ANALYSES
# ============================================================

print("\n===== 1. VERIFY UPSTREAM MULTI-OMICS EVIDENCE =====")

publication = read(
    protect(RELEASE/"publication_receipt.json")
)

require(
    publication["status"] == "milestone_V_published"
    and publication["commit"] == HEAD
    and publication["remote_commit"] == HEAD,
    "Milestone V publication differs"
)

protect(
    RELEASE/"validation.json",
    publication["release_manifest_sha256"]
)

integration = checkpoint(
    INTEGRATION,
    "real_synovial_cross_transcriptomic_integration_review_ready",
    BASE
)

regulation = checkpoint(
    REGULATION,
    "real_synovial_functional_genomics_review_ready",
    HEAD
)

require(
    integration["unique_candidate_genes"] == 458
    and integration["candidate_gene_lineage_direction_records"] == 540
    and integration["stringent_cross_study_gene_candidates"] == 0,
    "Unexpected transcriptomic evidence inventory"
)

require(
    regulation["total_regulatory_designs"] == 24
    and regulation["regulator_design_records"] == 8920
    and regulation["primary_direction_robust_signatures"] == 495
    and regulation["primary_FDR_discoveries"] == 0,
    "Unexpected regulatory evidence inventory"
)

candidates = table(
    verified(
        INTEGRATION,
        integration,
        "cross_study_candidate_gene_priority.tsv"
    )
)

candidate_connections = table(
    verified(
        REGULATION,
        regulation,
        "candidate_gene_regulatory_connections.tsv.gz"
    )
)

robust_connections = table(
    verified(
        REGULATION,
        regulation,
        "direction_robust_candidate_connections.tsv"
    )
)

regulatory_primary = table(
    verified(
        REGULATION,
        regulation,
        "primary_regulatory_evidence.tsv"
    )
)

require(
    len(candidates) == 540
    and candidates["gene_id"].nunique() == 458
    and len(candidate_connections) == 1485
    and len(robust_connections) == 222
    and len(regulatory_primary) == 1122,
    "Input result dimensions differ"
)

require(
    not candidates.duplicated(
        ["gene_id", "annotation", "direction"]
    ).any(),
    "Duplicate candidate identity"
)

print("PASS: All historical evidence inventories.")


# ============================================================
# 2. RECOVER VERIFIED GRCh38 GENE COORDINATES
# ============================================================

print("\n===== 2. RECOVER HISTORICAL GRCh38 COORDINATES =====")

mapping_provenance = read(
    verified(
        INTEGRATION,
        integration,
        "historical_mapping_provenance.json"
    )
)

mapping_source = protect(
    ROOT/mapping_provenance["mapping_source"],
    mapping_provenance["mapping_source_sha256"]
)

protect(
    ROOT/mapping_provenance["historical_manifest"],
    mapping_provenance["historical_manifest_sha256"]
)

accepted = table(
    verified(
        INTEGRATION,
        integration,
        "verified_historical_feature_to_ensembl_mapping.tsv"
    ),
    dtype=str
)

historical = table(
    mapping_source,
    dtype=str
)

print(
    "Accepted mapping columns:",
    accepted.columns.tolist()
)

print(
    "Historical coordinate columns:",
    historical.columns.tolist()
)

if "gene_id" in accepted.columns:

    accepted = accepted.rename(
        columns={"gene_id": "ensembl_gene_id"}
    )

required = [
    "feature_id",
    "ensembl_gene_id"
]

# The accepted mapping consists of exactly two
# fields. Resolve its feature and Ensembl
# columns by actual identifier content if needed.

if not set(required).issubset(accepted.columns):

    ensembl_columns = [
        name
        for name in accepted.columns
        if accepted[name].str.fullmatch(
            r"ENSG[0-9]+",
            na=False
        ).all()
    ]

    require(
        len(accepted.columns) == 2
        and len(ensembl_columns) == 1,
        "Cannot identify accepted mapping schema"
    )

    gene_column = ensembl_columns[0]

    feature_column = next(
        name for name in accepted.columns
        if name != gene_column
    )

    accepted = accepted.rename(
        columns={
            gene_column: "ensembl_gene_id",
            feature_column: "feature_id"
        }
    )

require(
    len(accepted) == 15621
    and accepted["feature_id"].is_unique
    and accepted["ensembl_gene_id"].is_unique,
    "Historical accepted mapping differs"
)

coordinate_columns = [
    "feature_id",
    "ensembl_gene_id",
    "historically_supported_unique",
    "chromosome_GRCh38",
    "start_GRCh38",
    "end_GRCh38",
    "strand"
]

require(
    set(coordinate_columns).issubset(
        historical.columns
    ),
    "Historical coordinate schema differs"
)

historical = historical[
    coordinate_columns
].copy()

historical = historical[
    historical["historically_supported_unique"]
    .astype(str).str.lower()
    .isin(["true", "1"])
]

coordinates = accepted.merge(
    historical,
    on=required,
    how="left",
    validate="one_to_one"
)

coordinates["chromosome"] = (
    coordinates["chromosome_GRCh38"]
    .map(normalize_chromosome)
)

coordinates["start"] = pd.to_numeric(
    coordinates["start_GRCh38"],
    errors="coerce"
)

coordinates["end"] = pd.to_numeric(
    coordinates["end_GRCh38"],
    errors="coerce"
)

coordinates["strand_normalized"] = (
    coordinates["strand"]
    .astype(str)
    .map({
        "1": "+",
        "1.0": "+",
        "+": "+",
        "-1": "-",
        "-1.0": "-",
        "-": "-"
    })
)

valid = (
    coordinates["chromosome"].isin(CHROMOSOMES)
    & coordinates["start"].notna()
    & coordinates["end"].notna()
    & coordinates["start"].ge(1)
    & coordinates["end"].ge(coordinates["start"])
    & coordinates["strand_normalized"].isin(
        ["+", "-"]
    )
)

coordinates["coordinate_eligible"] = valid

coordinates["TSS_1based"] = np.where(
    coordinates["strand_normalized"].eq("+"),
    coordinates["start"],
    coordinates["end"]
)

coordinates.loc[
    ~valid, "TSS_1based"
] = np.nan

save(
    coordinates,
    "historical_gene_coordinate_review.tsv.gz"
)

usable = coordinates.loc[
    valid,
    [
        "ensembl_gene_id",
        "chromosome",
        "start",
        "end",
        "strand_normalized",
        "TSS_1based"
    ]
].rename(
    columns={"ensembl_gene_id": "gene_id"}
)

for field in ["start", "end", "TSS_1based"]:

    require(
        np.all(
            usable[field] == np.floor(usable[field])
        ),
        "Noninteger genomic coordinate"
    )

    usable[field] = usable[field].astype(np.int64)

require(
    len(usable) >= 10000
    and usable["gene_id"].is_unique,
    "Insufficient verified genomic coordinates"
)

save(
    usable,
    "eligible_GRCh38_gene_coordinates.tsv.gz"
)

print("Coordinate-eligible genes:", len(usable))
print("Excluded coordinate records:", int((~valid).sum()))


# ============================================================
# 3. DOWNLOAD AND FREEZE EXTERNAL REFERENCES
# ============================================================

print("\n===== 3. FREEZE GENETIC AND EPIGENOMIC REFERENCES =====")

gwas_file = RUN/"reference/gwas_catalog.zip"

ccre_file = RUN/"reference/GRCh38-cCREs.v3.bed"


def gwas_members(path):

    with zipfile.ZipFile(path) as archive:

        members = [
            entry.filename
            for entry in archive.infolist()
            if not entry.is_dir()
            and entry.filename.lower().endswith(
                (".tsv", ".txt")
            )
        ]

    return members


def validate_gwas(path):

    require(
        zipfile.is_zipfile(path),
        "Invalid GWAS ZIP response"
    )

    require(
        bool(gwas_members(path)),
        "No GWAS association tables in ZIP archive"
    )


def validate_ccre(path):

    count = 0

    with Path(path).open() as stream:

        for line in stream:

            if not line.strip():

                continue

            if line.startswith(
                ("#", "track", "browser")
            ):
                continue

            fields = line.rstrip("\n").split("\t")

            require(
                len(fields) >= 5,
                "Unexpected cCRE BED schema"
            )

            require(
                fields[1].isdigit()
                and fields[2].isdigit()
                and int(fields[2]) > int(fields[1]),
                "Invalid cCRE BED coordinates"
            )

            count += 1

            if count >= 100:

                break

    require(
        count == 100,
        "Incomplete cCRE reference"
    )


gwas_provenance = download(
    GWAS_URL,
    gwas_file,
    validate_gwas
)

ccre_provenance = download(
    CCRE_URL,
    ccre_file,
    validate_ccre
)

write(
    RUN/"reference/reference_manifest.json",
    {
        "GWAS_Catalog": gwas_provenance,
        "ENCODE_SCREEN_V3": ccre_provenance,
        "reference_assembly": "GRCh38",
        "GWAS_coordinate_documentation":
            "https://www.ebi.ac.uk/gwas/docs/faq/",
        "cCRE_coordinate_convention":
            "BED_zero_based_half_open",
        "GWAS_coordinate_convention":
            "one_based",
        "reference_data_are_not_synovial_patient_measurements":
            True
    }
)


# ============================================================
# 4. STREAM GWAS CATALOG AND RETAIN DISEASE ASSOCIATIONS
# ============================================================

print("\n===== 4. EXTRACT RA AND PsA GWAS ASSOCIATIONS =====")

required_gwas_columns = [
    "MAPPED_TRAIT_URI",
    "P-VALUE",
    "CHR_ID",
    "CHR_POS",
    "SNPS",
    "STUDY ACCESSION",
    "PUBMEDID",
    "DISEASE/TRAIT"
]

selected_columns = required_gwas_columns + [
    "MAPPED_GENE",
    "REPORTED GENE(S)",
    "STRONGEST SNP-RISK ALLELE",
    "INITIAL SAMPLE SIZE",
    "REPLICATION SAMPLE SIZE"
]

trait_pattern = '(?<![A-Za-z0-9])(?:EFO[_:]0000685|MONDO[_:]0008383|EFO[_:]0003778|MONDO[_:]0011849)(?![0-9])'

disease_parts = []
scanned = 0
used_members = []

with zipfile.ZipFile(gwas_file) as archive:

    for member in gwas_members(gwas_file):

        with archive.open(member) as stream:

            header = pd.read_csv(
                stream,
                sep="\t",
                nrows=0
            ).columns.tolist()

        if not set(required_gwas_columns).issubset(header):

            print("Skipped non-association member:", member)

            continue

        used_members.append(member)

        usecols = [
            field for field in selected_columns
            if field in header
        ]

        with archive.open(member) as stream:

            reader = pd.read_csv(
                stream,
                sep="\t",
                dtype=str,
                usecols=usecols,
                chunksize=50000,
                keep_default_na=False
            )

            for chunk in reader:

                scanned += len(chunk)

                mask = chunk[
                    "MAPPED_TRAIT_URI"
                ].str.contains(
                    trait_pattern,
                    regex=True,
                    na=False
                )

                if mask.any():

                    disease_parts.append(
                        chunk.loc[mask].copy()
                    )

                if scanned % 500000 == 0:

                    print(
                        "GWAS association rows scanned:",
                        scanned,
                        flush=True
                    )

require(
    scanned >= 100000
    and bool(disease_parts)
    and bool(used_members),
    "Unexpected GWAS association inventory"
)

disease = pd.concat(
    disease_parts,
    ignore_index=True
).drop_duplicates()

disease["ontology_terms"] = (
    disease["MAPPED_TRAIT_URI"]
    .str.strip()
    .str.extract(
        '^(?:https?://[^,;|\\s]+/)?((?:EFO|MONDO)[_:][0-9]+)$',
        expand=False
    )
    .str.replace(":", "_", regex=False)
)

# Conservative exact disease mapping:
# exclude composite/multiple ontology terms.

disease["disease"] = disease[
    "ontology_terms"
].map(TRAITS)

disease["pvalue"] = pd.to_numeric(
    disease["P-VALUE"],
    errors="coerce"
)

disease["chromosome"] = disease[
    "CHR_ID"
].map(normalize_chromosome)

disease["position_1based"] = pd.to_numeric(
    disease["CHR_POS"],
    errors="coerce"
)

disease["rsid"] = disease[
    "SNPS"
].astype(str).str.strip()

disease["eligible_single_variant_association"] = (
    disease["disease"].notna()
    & disease["pvalue"].ge(0)
    & disease["pvalue"].lt(ALPHA_GWAS)
    & disease["chromosome"].isin(CHROMOSOMES)
    & disease["position_1based"].notna()
    & disease["position_1based"].ge(1)
    & disease["rsid"].str.fullmatch(
        r"rs[0-9]+",
        na=False
    )
)

save(
    disease,
    "GWAS_disease_association_review.tsv.gz"
)

gwas = disease[
    disease["eligible_single_variant_association"]
].copy()

require(
    len(gwas) > 0
    and set(gwas["disease"]) == {"RA", "PsA"},
    "Both disease-specific GWAS sets are required"
)

require(
    np.all(
        gwas["position_1based"]
        == np.floor(gwas["position_1based"])
    ),
    "Invalid variant positions"
)

gwas["position_1based"] = gwas[
    "position_1based"
].astype(np.int64)

# Exclude rsIDs with inconsistent coordinates.

coordinate_consistency = (
    gwas[
        [
            "rsid",
            "chromosome",
            "position_1based"
        ]
    ]
    .drop_duplicates()
    .groupby("rsid")
    .size()
)

conflicting_rsids = set(
    coordinate_consistency[
        coordinate_consistency > 1
    ].index
)

gwas = gwas[
    ~gwas["rsid"].isin(conflicting_rsids)
].copy()

require(
    set(gwas["disease"]) == {"RA", "PsA"},
    "Disease set lost during coordinate review"
)

save(
    gwas,
    "eligible_GWAS_associations.tsv.gz"
)

variants = (
    gwas.groupby(
        [
            "disease",
            "rsid",
            "chromosome",
            "position_1based"
        ],
        as_index=False
    )
    .agg(
        minimum_GWAS_pvalue=("pvalue", "min"),
        association_records=("pvalue", "size"),
        distinct_studies=(
            "STUDY ACCESSION",
            lambda x: x[x.ne("")].nunique()
        )
    )
)

variants["position_0based"] = (
    variants["position_1based"] - 1
)

save(
    variants,
    "GWAS_variant_inventory.tsv"
)

print("Catalog association records scanned:", scanned)

print(
    variants.groupby("disease").size()
    .rename("unique_disease_variants")
    .to_string()
)

print("Conflicting-coordinate rsIDs excluded:",
      len(conflicting_rsids))


# ============================================================
# 5. ANNOTATE GWAS VARIANTS WITH ENCODE cCREs
# ============================================================

print("\n===== 5. OVERLAP GENETIC VARIANTS AND EPIGENOMIC ELEMENTS =====")

variant_arrays = {}

for chromosome, frame in variants.groupby("chromosome"):

    frame = frame.sort_values(
        ["position_0based", "rsid", "disease"]
    ).reset_index(drop=True)

    variant_arrays[chromosome] = (
        frame["position_0based"].to_numpy(),
        frame.to_dict("records")
    )

overlaps = []
element_count = 0

classes = [
    "PLS",
    "pELS",
    "dELS",
    "DNase-H3K4me3",
    "CTCF-only"
]

class_counts = defaultdict(int)

with ccre_file.open() as stream:

    for line in stream:

        if not line.strip():

            continue

        if line.startswith(
            ("#", "track", "browser")
        ):
            continue

        fields = line.rstrip("\n").split("\t")

        require(
            len(fields) >= 5,
            "Malformed cCRE BED record"
        )

        chromosome = normalize_chromosome(
            fields[0]
        )

        start = int(fields[1])
        end = int(fields[2])

        require(
            start >= 0 and end > start,
            "Invalid cCRE interval"
        )

        element_count += 1

        identifiers = [
            value
            for value in fields[3:]
            if re.fullmatch(
                r"EH38E[0-9]+",
                value
            )
        ]

        require(
            len(identifiers) == 1,
            f"Unexpected cCRE identifier: {fields}"
        )

        element_id = identifiers[0]

        category_tokens = re.split(
            r"[,;/\s]+",
            fields[-1]
        )

        category = next(
            (
                value for value in classes
                if value in category_tokens
            ),
            "other"
        )

        class_counts[category] += 1

        if chromosome not in variant_arrays:

            continue

        positions, records = variant_arrays[
            chromosome
        ]

        left = np.searchsorted(
            positions,
            start,
            side="left"
        )

        right = np.searchsorted(
            positions,
            end,
            side="left"
        )

        for index in range(left, right):

            variant = records[index]

            overlaps.append({
                "disease": variant["disease"],
                "rsid": variant["rsid"],
                "chromosome": chromosome,
                "position_1based":
                    variant["position_1based"],
                "minimum_GWAS_pvalue":
                    variant["minimum_GWAS_pvalue"],
                "ccre_id": element_id,
                "ccre_start_0based": start,
                "ccre_end_exclusive": end,
                "ccre_class": category,
                "ccre_original_annotation": fields[-1]
            })

require(
    element_count >= 900000
    and class_counts["PLS"] > 0
    and class_counts["pELS"] > 0
    and class_counts["dELS"] > 0,
    "Unexpected ENCODE V3 reference content"
)

overlap_columns = [
    "disease",
    "rsid",
    "chromosome",
    "position_1based",
    "minimum_GWAS_pvalue",
    "ccre_id",
    "ccre_start_0based",
    "ccre_end_exclusive",
    "ccre_class",
    "ccre_original_annotation"
]

variant_ccre = pd.DataFrame(
    overlaps,
    columns=overlap_columns
).drop_duplicates()

if len(variant_ccre):

    require(
        (
            variant_ccre["position_1based"] - 1
            >= variant_ccre["ccre_start_0based"]
        ).all()
        and (
            variant_ccre["position_1based"] - 1
            < variant_ccre["ccre_end_exclusive"]
        ).all(),
        "BED overlap arithmetic failed"
    )

save(
    variant_ccre,
    "GWAS_cCRE_variant_overlaps.tsv.gz"
)

write(
    RUN/"reference/ccre_class_inventory.json",
    {
        "elements": element_count,
        "classes": dict(class_counts)
    }
)

print("ENCODE regulatory elements scanned:", element_count)
print("Disease variant-cCRE overlaps:", len(variant_ccre))


# ============================================================
# 6. MAP VARIANTS TO GENOMIC GENE CONTEXT
# ============================================================

print("\n===== 6. CONSTRUCT GENETIC GENE-CONTEXT EVIDENCE =====")

variant_keys = [
    "disease",
    "rsid",
    "chromosome",
    "position_1based"
]

if len(variant_ccre):

    variant_flags = (
        variant_ccre.assign(
            cCRE_overlap=True,
            promoter_like=variant_ccre[
                "ccre_class"
            ].eq("PLS"),
            enhancer_like=variant_ccre[
                "ccre_class"
            ].isin(["pELS", "dELS"])
        )
        .groupby(
            variant_keys,
            as_index=False
        )[[
            "cCRE_overlap",
            "promoter_like",
            "enhancer_like"
        ]]
        .max()
    )

else:

    variant_flags = pd.DataFrame(
        columns=variant_keys + [
            "cCRE_overlap",
            "promoter_like",
            "enhancer_like"
        ]
    )

variants = variants.merge(
    variant_flags,
    on=variant_keys,
    how="left",
    validate="one_to_one"
)

for flag in [
    "cCRE_overlap",
    "promoter_like",
    "enhancer_like"
]:

    variants[flag] = variants[flag].eq(True)

links = []

for chromosome, gene_frame in usable.groupby(
    "chromosome"
):

    v = variants[
        variants["chromosome"] == chromosome
    ].sort_values("position_1based")

    positions = v[
        "position_1based"
    ].to_numpy(dtype=np.int64)

    records = v.to_dict("records")

    for gene in gene_frame.itertuples():

        lower = min(
            gene.start,
            gene.TSS_1based-DISTAL_RADIUS
        )

        upper = max(
            gene.end,
            gene.TSS_1based+DISTAL_RADIUS
        )

        left = np.searchsorted(
            positions,
            lower,
            side="left"
        )

        right = np.searchsorted(
            positions,
            upper,
            side="right"
        )

        for index in range(left, right):

            variant = records[index]

            position = variant["position_1based"]

            distance = abs(
                position-gene.TSS_1based
            )

            in_body = (
                gene.start <= position <= gene.end
            )

            if not (
                in_body
                or distance <= DISTAL_RADIUS
            ):
                continue

            links.append({
                "gene_id": gene.gene_id,
                "disease": variant["disease"],
                "rsid": variant["rsid"],
                "chromosome": chromosome,
                "position_1based": position,
                "gene_TSS_1based": gene.TSS_1based,
                "absolute_TSS_distance_bp": distance,
                "minimum_GWAS_pvalue":
                    variant["minimum_GWAS_pvalue"],
                "inside_gene_body": in_body,
                "within_2kb_TSS":
                    distance <= PROMOTER_RADIUS,
                "within_10kb_TSS":
                    distance <= NEAR_RADIUS,
                "within_100kb_TSS":
                    distance <= DISTAL_RADIUS,
                "variant_overlaps_cCRE":
                    variant["cCRE_overlap"],
                "variant_overlaps_promoter_like_cCRE":
                    variant["promoter_like"],
                "variant_overlaps_enhancer_like_cCRE":
                    variant["enhancer_like"],
                "promoter_context_overlap": (
                    distance <= PROMOTER_RADIUS
                    and variant["promoter_like"]
                ),
                "causal_gene_assignment": False
            })

link_columns = [
    "gene_id",
    "disease",
    "rsid",
    "chromosome",
    "position_1based",
    "gene_TSS_1based",
    "absolute_TSS_distance_bp",
    "minimum_GWAS_pvalue",
    "inside_gene_body",
    "within_2kb_TSS",
    "within_10kb_TSS",
    "within_100kb_TSS",
    "variant_overlaps_cCRE",
    "variant_overlaps_promoter_like_cCRE",
    "variant_overlaps_enhancer_like_cCRE",
    "promoter_context_overlap",
    "causal_gene_assignment"
]

links = pd.DataFrame(
    links,
    columns=link_columns
)

require(
    not links.duplicated(
        ["gene_id", "disease", "rsid"]
    ).any(),
    "Duplicate genomic context records"
)

save(
    links,
    "GWAS_gene_genomic_context.tsv.gz"
)

print("Variant-gene context links:", len(links))


# ============================================================
# 7. AUDIT PROMOTER REGULATORY ELEMENT CONTEXT
# ============================================================

print("\n===== 7. MAP REFERENCE PROMOTER-LIKE ELEMENTS =====")

gene_arrays = {}

for chromosome, frame in usable.groupby("chromosome"):

    frame = frame.sort_values(
        "TSS_1based"
    )

    gene_arrays[chromosome] = (
        frame["TSS_1based"].to_numpy()-1,
        frame["gene_id"].tolist()
    )

promoter_links = []

with ccre_file.open() as stream:

    for line in stream:

        if not line.strip():

            continue

        if line.startswith(
            ("#", "track", "browser")
        ):
            continue

        fields = line.rstrip("\n").split("\t")

        tokens = re.split(
            r"[,;/\s]+",
            fields[-1]
        )

        if "PLS" not in tokens:

            continue

        chromosome = normalize_chromosome(
            fields[0]
        )

        if chromosome not in gene_arrays:

            continue

        start = int(fields[1])
        end = int(fields[2])

        tss, gene_ids = gene_arrays[chromosome]

        left = np.searchsorted(
            tss,
            start-PROMOTER_RADIUS,
            side="left"
        )

        right = np.searchsorted(
            tss,
            end+PROMOTER_RADIUS,
            side="left"
        )

        element_id = next(
            value for value in fields[3:]
            if re.fullmatch(
                r"EH38E[0-9]+",
                value
            )
        )

        for i in range(left, right):

            promoter_links.append({
                "gene_id": gene_ids[i],
                "chromosome": chromosome,
                "TSS_1based": int(tss[i]+1),
                "ccre_id": element_id,
                "ccre_start_0based": start,
                "ccre_end_exclusive": end,
                "promoter_radius_bp": PROMOTER_RADIUS,
                "synovial_specific_activity_verified": False
            })

promoters = pd.DataFrame(
    promoter_links,
    columns=[
        "gene_id",
        "chromosome",
        "TSS_1based",
        "ccre_id",
        "ccre_start_0based",
        "ccre_end_exclusive",
        "promoter_radius_bp",
        "synovial_specific_activity_verified"
    ]
).drop_duplicates()

require(
    len(promoters) > 1000,
    "Insufficient reference promoter annotations"
)

save(
    promoters,
    "reference_promoter_gene_context.tsv.gz"
)

print("Reference promoter-gene links:", len(promoters))


# ============================================================
# 8. BUILD COMPLETE GENE-LEVEL MULTI-OMICS INVENTORY
# ============================================================

print("\n===== 8. INTEGRATE GENETIC AND EPIGENOMIC EVIDENCE =====")

gene_evidence = usable[
    ["gene_id", "chromosome", "TSS_1based"]
].copy()

promoter_counts = (
    promoters.groupby("gene_id")["ccre_id"]
    .nunique()
)

gene_evidence["reference_PLS_elements"] = (
    gene_evidence["gene_id"]
    .map(promoter_counts)
    .fillna(0)
    .astype(int)
)

for trait in ["RA", "PsA"]:

    frame = links[
        links["disease"] == trait
    ]

    flag_sets = {
        "gene_body_variants": "inside_gene_body",
        "TSS_2kb_variants": "within_2kb_TSS",
        "TSS_10kb_variants": "within_10kb_TSS",
        "TSS_100kb_variants": "within_100kb_TSS",
        "cCRE_variants": "variant_overlaps_cCRE",
        "enhancer_like_variants":
            "variant_overlaps_enhancer_like_cCRE",
        "promoter_context_variants":
            "promoter_context_overlap"
    }

    for suffix, flag in flag_sets.items():

        counts = (
            frame.loc[frame[flag].eq(True)]
            .groupby("gene_id")["rsid"]
            .nunique()
        )

        gene_evidence[f"{trait}_{suffix}"] = (
            gene_evidence["gene_id"]
            .map(counts)
            .fillna(0)
            .astype(int)
        )

    minimum_p = (
        frame.groupby("gene_id")[
            "minimum_GWAS_pvalue"
        ].min()
    )

    gene_evidence[f"{trait}_minimum_context_pvalue"] = (
        gene_evidence["gene_id"].map(minimum_p)
    )

gene_evidence["coordinate_eligible"] = True

gene_evidence["causal_gene_assignment"] = False

save(
    gene_evidence,
    "complete_gene_multiomics_evidence.tsv.gz"
)


# ============================================================
# 9. INTEGRATE ALL 540 CANDIDATE RECORDS
# ============================================================

print("\n===== 9. CONSTRUCT MULTI-OMICS CANDIDATE INVENTORY =====")

integrated = candidates.merge(
    gene_evidence,
    on="gene_id",
    how="left",
    validate="many_to_one"
)

require(
    len(integrated) == 540
    and integrated["gene_id"].nunique() == 458,
    "Candidate inventory unexpectedly changed"
)

integrated["coordinate_eligible"] = integrated[
    "coordinate_eligible"
].eq(True)

# Missing coordinates remain unknown, not zero.

integrated["genetic_context_evaluated"] = integrated[
    "coordinate_eligible"
]

connections = robust_connections.groupby(
    ["annotation", "gene_id", "direction"]
)["regulator_symbol"].nunique()

candidate_index = pd.MultiIndex.from_frame(
    integrated[
        ["annotation", "gene_id", "direction"]
    ]
)

integrated["direction_robust_regulators"] = (
    connections.reindex(candidate_index)
    .fillna(0)
    .to_numpy(dtype=int)
)

integrated["regulatory_direction_support"] = (
    integrated["direction_robust_regulators"] > 0
)

integrated["RA_genetic_proximity"] = (
    integrated["RA_TSS_100kb_variants"].gt(0)
    | integrated["RA_gene_body_variants"].gt(0)
)

integrated["PsA_genetic_proximity"] = (
    integrated["PsA_TSS_100kb_variants"].gt(0)
    | integrated["PsA_gene_body_variants"].gt(0)
)

integrated["RA_promoter_context"] = integrated[
    "RA_promoter_context_variants"
].gt(0)

integrated["PsA_promoter_context"] = integrated[
    "PsA_promoter_context_variants"
].gt(0)

integrated["any_reference_cCRE_variant_context"] = (
    integrated["RA_cCRE_variants"].gt(0)
    | integrated["PsA_cCRE_variants"].gt(0)
)

integrated["any_reference_promoter_context"] = (
    integrated["RA_promoter_context"]
    | integrated["PsA_promoter_context"]
)

integrated["all_context_layers_present"] = (
    integrated["coordinate_eligible"]
    & integrated["regulatory_direction_support"]
    & integrated["any_reference_promoter_context"]
)

integrated["eQTL_colocalisation_verified"] = False
integrated["causal_genetic_effect_verified"] = False
integrated["matched_patient_multiomics"] = False
integrated["validated_therapeutic_target"] = False

save(
    integrated,
    "integrated_candidate_multiomics_evidence.tsv"
)

save(
    integrated[
        integrated["all_context_layers_present"]
    ],
    "multi_layer_context_candidates.tsv"
)

save(
    integrated[
        ~integrated["coordinate_eligible"]
    ],
    "candidate_missing_coordinate_review.tsv"
)


# ============================================================
# 10. DISTANCE SENSITIVITY
# ============================================================

print("\n===== 10. REVIEW GENETIC MAPPING DISTANCE SENSITIVITY =====")

distance_summary = []

unique = integrated.drop_duplicates("gene_id")

for trait in ["RA", "PsA"]:

    for radius in [2, 10, 100]:

        field = f"{trait}_TSS_{radius}kb_variants"

        distance_summary.append({
            "disease": trait,
            "distance_kb": radius,
            "coordinate_eligible_background":
                len(gene_evidence),
            "background_genes_with_variant":
                int(gene_evidence[field].gt(0).sum()),
            "candidate_genes_coordinate_eligible":
                int(unique["coordinate_eligible"].sum()),
            "candidate_genes_with_variant":
                int(unique[field].gt(0).sum()),
            "formal_enrichment_test_performed": False
        })

distance_summary = pd.DataFrame(distance_summary)

for trait, frame in distance_summary.groupby("disease"):

    require(
        frame.sort_values("distance_kb")[
            "candidate_genes_with_variant"
        ].is_monotonic_increasing,
        "Nonmonotonic genomic distance sensitivity"
    )

save(
    distance_summary,
    "genetic_distance_sensitivity.tsv"
)

print(distance_summary.to_string(index=False))


# ============================================================
# 11. SUMMARISE MULTI-OMICS EVIDENCE
# ============================================================

print("\n===== 11. COMPLETE SCIENTIFIC SUMMARY =====")

summary = integrated.groupby(
    "annotation",
    as_index=False
).agg(
    candidate_records=("gene_id", "size"),
    unique_genes=("gene_id", "nunique"),
    coordinates_available=("coordinate_eligible", "sum"),
    regulatory_direction_support=(
        "regulatory_direction_support", "sum"
    ),
    RA_genetic_context=("RA_genetic_proximity", "sum"),
    PsA_genetic_context=("PsA_genetic_proximity", "sum"),
    cCRE_variant_context=(
        "any_reference_cCRE_variant_context", "sum"
    ),
    promoter_context=(
        "any_reference_promoter_context", "sum"
    ),
    all_context_layers_present=(
        "all_context_layers_present", "sum"
    )
)

save(
    summary,
    "primary_multiomics_summary.tsv"
)

print(summary.to_string(index=False))

variant_summary = []

for disease_name, frame in variants.groupby("disease"):

    variant_summary.append({
        "disease": disease_name,
        "unique_variants": len(frame),
        "variants_overlapping_cCRE":
            int(frame["cCRE_overlap"].sum()),
        "variants_overlapping_promoter_like":
            int(frame["promoter_like"].sum()),
        "variants_overlapping_enhancer_like":
            int(frame["enhancer_like"].sum())
    })

variant_summary = pd.DataFrame(variant_summary)

save(
    variant_summary,
    "GWAS_epigenomic_summary.tsv"
)

print(variant_summary.to_string(index=False))


# ============================================================
# 12. GENERATE SCIENTIFIC FIGURES
# ============================================================

print("\n===== 12. GENERATE SCIENTIFIC FIGURES =====")

def finish(fig, name):

    fig.tight_layout()

    fig.savefig(
        RUN/"figures"/name,
        dpi=200,
        bbox_inches="tight"
    )

    plt.close(fig)


fig, ax = plt.subplots(figsize=(9, 5))

plot = variant_summary.set_index("disease")

plot[[
    "unique_variants",
    "variants_overlapping_cCRE",
    "variants_overlapping_promoter_like",
    "variants_overlapping_enhancer_like"
]].plot.bar(ax=ax)

ax.set_ylabel("Disease-variant records")
ax.set_xlabel("")
ax.set_title("GWAS regulatory-element context")
ax.tick_params(axis="x", rotation=0)

finish(fig, "GWAS_epigenomic_context.png")


fig, ax = plt.subplots(figsize=(8, 5))

for trait, frame in distance_summary.groupby("disease"):

    frame = frame.sort_values("distance_kb")

    ax.plot(
        frame["distance_kb"],
        frame["candidate_genes_with_variant"],
        marker="o",
        label=trait
    )

ax.set_xscale("log")
ax.set_xticks([2, 10, 100], ["2", "10", "100"])
ax.set_xlabel("Maximum distance from gene TSS (kb)")
ax.set_ylabel("Unique candidate genes")
ax.set_title("Genetic proximity sensitivity")
ax.legend()

finish(fig, "genetic_distance_sensitivity.png")


fig, ax = plt.subplots(figsize=(12, 6))

summary.set_index("annotation")[[
    "candidate_records",
    "regulatory_direction_support",
    "RA_genetic_context",
    "PsA_genetic_context",
    "promoter_context",
    "all_context_layers_present"
]].plot.bar(ax=ax)

ax.set_xlabel("")
ax.set_ylabel("Candidate gene-lineage-direction records")
ax.set_title("Multi-omics evidence inventory")
ax.tick_params(axis="x", rotation=0)

finish(fig, "multiomics_evidence_inventory.png")


fields = [
    "regulatory_direction_support",
    "RA_genetic_proximity",
    "PsA_genetic_proximity",
    "any_reference_cCRE_variant_context",
    "any_reference_promoter_context"
]

plot = (
    integrated.assign(
        evidence_count=integrated[fields].sum(axis=1)
    )
    .sort_values(
        ["evidence_count", "nonredundant_pathway_groups"],
        ascending=False
    )
    .head(40)
)

labels = (
    plot["gene_symbol"].astype(str)
    + " | "
    + plot["annotation"]
)

matrix = plot[fields].to_numpy(dtype=float)

matrix[
    ~plot["coordinate_eligible"].to_numpy(),
    1:
] = np.nan

fig, ax = plt.subplots(figsize=(10, 12))

image = ax.imshow(
    np.ma.masked_invalid(matrix),
    aspect="auto",
    cmap="Blues",
    vmin=0,
    vmax=1
)

ax.set_yticks(
    range(len(plot)),
    labels,
    fontsize=7
)

ax.set_xticks(
    range(len(fields)),
    [
        "Regulatory direction",
        "RA proximity",
        "PsA proximity",
        "cCRE variant",
        "Promoter context"
    ],
    rotation=35,
    ha="right"
)

ax.set_title(
    "Descriptive multi-omics candidate context"
)

fig.colorbar(
    image,
    ax=ax,
    ticks=[0, 1],
    label="Evidence context absent / present"
)

finish(fig, "candidate_multiomics_heatmap.png")


# ============================================================
# 13. STATISTICAL AND GOVERNANCE AUDIT
# ============================================================

print("\n===== 13. FINAL MULTI-OMICS VALIDATION =====")

require(
    len(summary) == 3
    and len(distance_summary) == 6
    and len(integrated) == 540
    and integrated["gene_id"].nunique() == 458
    and len(list(
        (RUN/"figures").glob("*.png")
    )) == 4,
    "Incomplete final multi-omics inventory"
)

require(
    not integrated[
        "validated_therapeutic_target"
    ].any()
    and not integrated[
        "causal_genetic_effect_verified"
    ].any(),
    "Unexpected causal or therapeutic claim"
)

for path, digest in protected.items():

    require(
        sha(path) == digest,
        f"Protected source changed: {path}"
    )

require(
    sha(gwas_file) == gwas_provenance["sha256"]
    and sha(ccre_file) == ccre_provenance["sha256"],
    "Frozen external reference changed"
)

guard()

write(
    RUN/"protected_input_checksums.json",
    {
        str(path.relative_to(ROOT)): digest
        for path, digest in protected.items()
    }
)

configuration = {
    "published_commit": HEAD,
    "genome_assembly": "GRCh38",
    "GWAS_trait_identifiers": TRAITS,
    "GWAS_significance_threshold": ALPHA_GWAS,
    "GWAS_trait_mapping":
        "exact_single_ontology_term",
    "GWAS_variant_policy":
        "single_rsid_with_valid_consistent_coordinate",
    "ENCODE_registry_release": "V3",
    "promoter_radius_bp": PROMOTER_RADIUS,
    "near_TSS_radius_bp": NEAR_RADIUS,
    "distal_TSS_radius_bp": DISTAL_RADIUS,
    "gene_coordinates":
        "verified_historically_supported_gene_boundaries",
    "MHC_region_excluded": False,
    "LD_clumping_performed": False,
    "fine_mapping_performed": False,
    "formal_genetic_enrichment_test": False,
    "reference_sha256": {
        "GWAS": gwas_provenance["sha256"],
        "ENCODE": ccre_provenance["sha256"]
    }
}

write(
    RUN/"configuration.json",
    configuration
)

unique = integrated.drop_duplicates("gene_id")

unique_with_regulatory = integrated.loc[
    integrated["regulatory_direction_support"],
    "gene_id"
].nunique()

unique_all_context = integrated.loc[
    integrated["all_context_layers_present"],
    "gene_id"
].nunique()

report = {
    "status":
        "real_synovial_multiomics_evidence_review_ready",

    "audit_utc": now(),

    "published_commit": HEAD,

    "reference_assembly": "GRCh38",

    "GWAS_catalog_association_rows_scanned": scanned,

    "GWAS_archive_members_processed": used_members,

    "disease_association_records_reviewed":
        len(disease),

    "eligible_GWAS_association_records":
        len(gwas),

    "RA_unique_GWAS_variants": int(
        variants["disease"].eq("RA").sum()
    ),

    "PsA_unique_GWAS_variants": int(
        variants["disease"].eq("PsA").sum()
    ),

    "inconsistent_coordinate_rsids_excluded":
        len(conflicting_rsids),

    "ENCODE_cCRE_elements_scanned":
        element_count,

    "variant_cCRE_overlap_records":
        len(variant_ccre),

    "variant_gene_context_records":
        len(links),

    "reference_promoter_gene_records":
        len(promoters),

    "coordinate_eligible_background_genes":
        len(usable),

    "original_candidate_gene_records": 540,

    "unique_candidate_genes": 458,

    "candidate_genes_with_coordinates": int(
        unique["coordinate_eligible"].sum()
    ),

    "candidate_genes_with_regulatory_direction_support":
        int(unique_with_regulatory),

    "candidate_genes_with_RA_genetic_context": int(
        unique["RA_genetic_proximity"].sum()
    ),

    "candidate_genes_with_PsA_genetic_context": int(
        unique["PsA_genetic_proximity"].sum()
    ),

    "candidate_genes_with_cCRE_variant_context": int(
        unique["any_reference_cCRE_variant_context"].sum()
    ),

    "candidate_genes_with_promoter_context": int(
        unique["any_reference_promoter_context"].sum()
    ),

    "candidate_records_with_all_context_layers": int(
        integrated["all_context_layers_present"].sum()
    ),

    "unique_genes_with_all_context_layers":
        int(unique_all_context),

    "genetic_distance_sensitivity_comparisons": 6,

    "scientific_figures_generated": 4,

    "protected_input_files": len(protected),

    "reference_based_multiomics_integration": True,

    "same_patient_multiomics": False,

    "synovial_chromatin_accessibility_measured": False,

    "DNA_methylation_measured": False,

    "eQTL_colocalisation_performed": False,

    "Mendelian_randomisation_performed": False,

    "genetic_fine_mapping_performed": False,

    "formal_genetic_enrichment_testing_performed": False,

    "causal_genes_established": False,

    "validated_therapeutic_targets": False,

    "negative_findings_preserved": True,

    "external_reference_redistribution_approved": False,

    "human_data_uploaded_to_github": False,

    "repository_unchanged": True,

    "git_commit_performed": False,

    "github_push_performed": False,

    "GWAS_reference_sha256":
        gwas_provenance["sha256"],

    "ENCODE_reference_sha256":
        ccre_provenance["sha256"],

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

print("\n===== FINAL MULTI-OMICS SUMMARY =====")

print(json.dumps({
    key: value
    for key, value in report.items()
    if key != "output_checksums"
}, indent=2))

print("\nCheckpoint:", RUN)

print("============================================================")
print("COMPLETE CODE 20 PASSED")
print("GENETIC EVIDENCE HARMONISED")
print("ENCODE REGULATORY ELEMENTS INTEGRATED")
print("GENOMIC COORDINATE SENSITIVITY COMPLETED")
print("ALL 458 EXPLORATORY CANDIDATE GENES PRESERVED")
print("TRANSCRIPTOMIC AND REGULATORY EVIDENCE INTEGRATED")
print("NO CAUSAL GENE CLAIMS")
print("NO VALIDATED THERAPEUTIC TARGET CLAIMS")
print("NO HUMAN DATA UPLOADED TO GITHUB")
print("READY FOR CODE 21 - THERAPEUTIC TARGET PRIORITISATION")
print("============================================================")
