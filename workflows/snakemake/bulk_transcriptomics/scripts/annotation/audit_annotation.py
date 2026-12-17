import os
import re
import csv
import gzip
import json
import math
import hashlib
from pathlib import Path
from collections import Counter, defaultdict

de = Path(os.environ["IGA_DE"])
eda = Path(os.environ["IGA_EDA"])
ref = Path(os.environ["IGA_REF"])
run = Path(os.environ["IGA_RUN"])

def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))

def write(name, rows, fields=None):
    with (run / name).open("w") as f:
        writer = csv.DictWriter(
            f, fieldnames=fields or list(rows[0]),
            delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)

print("===== 1. VERIFY STATISTICAL CHECKPOINTS =====")

for directory, status in [
    (de, "deseq2_three_method_analysis_passed"),
    (eda, "cohort_exploratory_analysis_completed")
]:
    report = json.loads(
        (directory / "validation.json").read_text()
    )
    assert report["status"] == status

    for name, expected in report["output_sha256"].items():
        assert digest(directory / name) == expected, name

    print("PASS:", status)

summary = read(de / "results/three_method_summary.tsv")[0]

print("\nTHREE-METHOD SUMMARY:")
print(json.dumps(summary, indent=2))

print("\nROUNDING AUDIT:")
print((de / "results/rounding_audit.tsv").read_text())

print("\nMETHOD CORRELATIONS:")
print((de / "results/method_correlation.tsv").read_text())

cross = read(de / "results/three_method_comparison.tsv")

assert len(cross) == 20177

by_feature = {r["feature_id"]: r for r in cross}

assert len(by_feature) == 20177

print("\n===== 2. AUDIT EXTREME EFFECT ESTIMATES =====")

extreme = []

for r in cross:
    try:
        a = float(r["edgeR_logFC"])
        b = float(r["voom_logFC"])
        c = float(r["DESeq2_logFC"])
    except ValueError:
        continue

    if not all(map(math.isfinite, (a, b, c))):
        continue

    if abs(c) >= 10 or abs(c - a) >= 5:
        extreme.append({
            "feature_id": r["feature_id"],
            "edgeR_logFC": a,
            "voom_logFC": b,
            "DESeq2_logFC": c,
            "DESeq2_FDR": r["DESeq2_FDR"],
            "three_method_consensus":
                r["three_method_consensus"],
            "absolute_edgeR_DESeq2_difference":
                abs(a - c)
        })

extreme.sort(
    key=lambda r: abs(r["DESeq2_logFC"]),
    reverse=True
)

fields = [
    "feature_id", "edgeR_logFC", "voom_logFC",
    "DESeq2_logFC", "DESeq2_FDR",
    "three_method_consensus",
    "absolute_edgeR_DESeq2_difference"
]

write("extreme_effect_review.tsv", extreme, fields)

print("Extreme or discordant estimates:", len(extreme))

for row in extreme[:15]:
    print(json.dumps(row))

print("\n===== 3. VERIFY AND PARSE GENCODE V47 =====")

gtf = ref / "gencode.v47.annotation.gtf.gz"

expected_gtf = (
    "df11938c66d2b39f8ebbdb5f1720919321"
    "f9cf9d58f02b019753f6a24ca3db24"
)

assert digest(gtf) == expected_gtf

genes = {}
symbols = defaultdict(set)
stable_ids = defaultdict(set)

def stable_id(value):
    # Remove only the version number.
    # Preserve the pseudoautosomal suffix.
    return re.sub(r"\.[0-9]+(?=_PAR_Y$|$)", "", value)

with gzip.open(gtf, "rt") as f:
    for line in f:

        if line.startswith("#"):
            continue

        fields = line.rstrip("\n").split("\t")

        if fields[2] != "gene":
            continue

        attrs = dict(re.findall(
            r'(\w+) "([^"]*)"', fields[8]
        ))

        gid = attrs["gene_id"]
        name = attrs.get("gene_name", "")

        assert gid not in genes, gid

        genes[gid] = {
            "ensembl_gene_id_versioned": gid,
            "ensembl_gene_id": stable_id(gid),
            "gencode_gene_name": name,
            "gene_type": attrs.get("gene_type", ""),
            "hgnc_id": attrs.get("hgnc_id", ""),
            "chromosome_GRCh38": fields[0],
            "start_GRCh38_1based": fields[3],
            "end_GRCh38_1based": fields[4],
            "strand": fields[6]
        }

        stable_ids[stable_id(gid)].add(gid)

        if name:
            symbols[name].add(gid)

print("PASS: GENCODE annotation checksum.")
print("Annotated gene records:", len(genes))
print("Distinct gene names:", len(symbols))

print("\n===== 4. MATCH ALL HISTORICAL FEATURES =====")

features = read(
    eda / "results/feature_identifier_inventory.tsv"
)

assert len(features) == 25049

feature_ids = [r["feature_id"] for r in features]

assert len(set(feature_ids)) == 25049
assert set(by_feature) <= set(feature_ids)

pattern = (
    r"ENSG[0-9]{11}(?:\.[0-9]+)?"
    r"(?:_PAR_Y)?"
)

mapping = []
candidate_usage = defaultdict(set)

for feature in feature_ids:

    candidates = set()
    status = "unresolved"

    explicit = re.fullmatch(
        rf"(?:(.+):)?({pattern})",
        feature
    )

    if explicit:

        label, identifier = explicit.groups()

        candidates = set(
            stable_ids.get(stable_id(identifier), set())
        )

        if identifier in genes:
            candidates = {identifier}

        if len(candidates) == 1:

            gene = genes[next(iter(candidates))]

            if label is None:
                status = "unique_explicit_ensembl"

            elif label == gene["gencode_gene_name"]:
                status = "explicit_id_and_name_agree"

            else:
                status = "explicit_id_name_disagreement"

        elif len(candidates) > 1:
            status = "ambiguous_ensembl_id"

        else:
            status = "ensembl_id_not_in_v47"

    elif re.search(pattern, feature):
        status = "complex_identifier_review"

    else:
        candidates = set(symbols.get(feature, set()))

        if len(candidates) == 1:
            status = "unique_exact_gene_name"

        elif len(candidates) > 1:
            status = "ambiguous_gene_name"

        else:
            status = "gene_name_not_in_v47"

    for gid in candidates:
        candidate_usage[gid].add(feature)

    mapping.append({
        "feature_id": feature,
        "mapping_status": status,
        "candidate_count": len(candidates),
        "candidate_gene_ids": ";".join(sorted(candidates))
    })

print("\n===== 5. DETECT MANY-TO-ONE COLLISIONS =====")

accepted = {
    "unique_explicit_ensembl",
    "explicit_id_and_name_agree",
    "unique_exact_gene_name"
}

annotation_fields = list(next(iter(genes.values())))

for row in mapping:

    candidate = row["candidate_gene_ids"]

    unique = row["candidate_count"] == 1

    collision = (
        unique and len(candidate_usage[candidate]) > 1
    )

    provisional = (
        unique and not collision
        and row["mapping_status"] in accepted
    )

    row["many_to_one_collision"] = collision

    row["provisional_unique_mapping"] = provisional

    row["historical_identity_verified"] = False

    for field in annotation_fields:
        row[field] = (
            genes[candidate][field] if unique else ""
        )

write("all_feature_annotation.tsv", mapping)

provisional = [
    r for r in mapping
    if r["provisional_unique_mapping"]
]

write(
    "provisional_unique_annotation.tsv",
    provisional,
    list(mapping[0])
)

review = [
    r for r in mapping
    if not r["provisional_unique_mapping"]
]

write(
    "annotation_review_required.tsv",
    review,
    list(mapping[0])
)

assert len({
    r["ensembl_gene_id_versioned"]
    for r in provisional
}) == len(provisional)

print("Mapping status counts:")
print(json.dumps(
    dict(Counter(r["mapping_status"] for r in mapping)),
    indent=2
))

print("Provisional unique mappings:", len(provisional))
print("Review required:", len(review))

print("\n===== 6. INTEGRATE STATISTICAL EVIDENCE =====")

annotation = {r["feature_id"]: r for r in mapping}

integrated = [
    {
        **row,
        **annotation[row["feature_id"]]
    }
    for row in cross
]

write("annotated_three_method_evidence.tsv", integrated)

selected = [
    r for r in integrated
    if r["three_method_multi_contrast_large_effect"] == "TRUE"
    and r["provisional_unique_mapping"]
]

write(
    "provisional_priority_features.tsv",
    selected,
    list(integrated[0])
)

assert len(integrated) == 20177

assert len({
    r["ensembl_gene_id_versioned"]
    for r in selected
}) == len(selected)

print("\n===== 7. ANNOTATION COVERAGE REPORT =====")

coverage = []

for flag in [
    "three_method_consensus",
    "three_method_large_effect",
    "three_method_multi_contrast",
    "three_method_multi_contrast_large_effect"
]:
    subset = [r for r in integrated if r[flag] == "TRUE"]

    mapped = [
        r for r in subset
        if r["provisional_unique_mapping"]
    ]

    row = {
        "evidence_layer": flag,
        "original_features": len(subset),
        "provisional_unique_matches": len(mapped),
        "review_required": len(subset) - len(mapped),
        "coverage_percent":
            100 * len(mapped) / len(subset)
            if subset else 0
    }

    coverage.append(row)
    print(json.dumps(row))

write("annotation_coverage.tsv", coverage)

print("\n===== 8. RECORD VALIDATION =====")

report = {
    "status": "provisional_annotation_audit_completed",
    "reference": "GENCODE_v47_GRCh38.p14",
    "original_features": len(mapping),
    "primary_tested_features": len(integrated),
    "provisional_unique_mappings": len(provisional),
    "review_required": len(review),
    "extreme_effect_features": len(extreme),
    "priority_features_provisional": len(selected),
    "mapping_status_counts": dict(Counter(
        r["mapping_status"] for r in mapping
    )),
    "coverage": coverage,
    "historical_identity_verified": False,
    "historical_aliases_resolved": False,
    "duplicate_features_aggregated": False,
    "pathway_enrichment_performed": False,
    "therapeutic_targets_validated": False,
    "input_gtf_sha256": digest(gtf),
    "upstream_DESeq2_sha256":
        digest(de / "validation.json"),
    "output_sha256": {
        p.name: digest(p)
        for p in sorted(run.iterdir())
        if p.suffix in {".py", ".tsv"}
    }
}

(run / "validation.json").write_text(
    json.dumps(report, indent=2) + "\n"
)

print(json.dumps(report, indent=2))
print("\nPASS: Provisional annotation audit.")

