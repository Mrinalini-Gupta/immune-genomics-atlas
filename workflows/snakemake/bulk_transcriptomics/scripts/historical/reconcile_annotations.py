import os
import re
import csv
import gzip
import json
import hashlib

from pathlib import Path
from datetime import datetime, timezone
from collections import defaultdict, Counter

prev = Path(os.environ["IGA_PREV"])
ref = Path(os.environ["IGA_REF"])
data = Path(os.environ["IGA_DATA"])
run = Path(os.environ["IGA_RUN"])

def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))

def write(name, rows, fields):
    with (run / name).open("w") as f:
        writer = csv.DictWriter(
            f, fieldnames=fields, delimiter="\t",
            lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)

def stable(value):
    return re.sub(r"\.[0-9]+(?=_PAR_Y$|$)", "", value)

old_gtf = data / "ensembl75.gtf.gz"
new_gtf = ref / "gencode.v47.annotation.gtf.gz"
hgnc_file = data / "hgnc_complete_set.tsv"

assert digest(new_gtf) == (
    "df11938c66d2b39f8ebbdb5f1720919321"
    "f9cf9d58f02b019753f6a24ca3db24"
)

print("===== 4. PARSE HISTORICAL AND MODERN GENE MODELS =====")

def parse_gtf(path, modern=False):
    records = {}
    names = defaultdict(set)
    ids = defaultdict(set)

    with gzip.open(path, "rt") as f:
        for line in f:

            if line.startswith("#"):
                continue

            fields = line.rstrip("\n").split("\t")

            if len(fields) != 9:
                continue

            if modern and fields[2] != "gene":
                continue

            attrs = dict(re.findall(
                r'(\w+) "([^"]*)"', fields[8]
            ))

            gid = attrs.get("gene_id", "")

            if not gid:
                continue

            name = attrs.get("gene_name", "")

            ids[stable(gid)].add(gid)

            if name:
                names[name].add(gid)

            if gid not in records:
                records[gid] = {
                    "id": gid,
                    "names": set(),
                    "gene_type": attrs.get(
                        "gene_type",
                        attrs.get("gene_biotype", "")
                    ),
                    "hgnc_id": attrs.get("hgnc_id", ""),
                    "chromosome": fields[0],
                    "start": fields[3],
                    "end": fields[4],
                    "strand": fields[6]
                }

            if name:
                records[gid]["names"].add(name)

    return records, names, ids

old, old_names, old_ids = parse_gtf(old_gtf)

modern, modern_names, modern_ids = parse_gtf(
    new_gtf, modern=True
)

assert len(old) > 40000
assert len(modern) == 78724

print("Historical gene records:", len(old))
print("Modern gene records:", len(modern))

print("\n===== 5. PARSE HGNC NOMENCLATURE =====")

approved = defaultdict(set)
previous = defaultdict(set)
aliases = defaultdict(set)
hgnc_records = {}

with hgnc_file.open(encoding="utf-8-sig") as f:

    reader = csv.DictReader(f, delimiter="\t")

    required = {
        "hgnc_id", "symbol", "status",
        "prev_symbol", "alias_symbol",
        "ensembl_gene_id"
    }

    assert required <= set(reader.fieldnames or [])

    for row in reader:

        if row["status"] != "Approved":
            continue

        hid = row["hgnc_id"]
        assert hid not in hgnc_records

        hgnc_records[hid] = row

        approved[row["symbol"]].add(hid)

        for symbol in row["prev_symbol"].split("|"):
            if symbol.strip():
                previous[symbol.strip()].add(hid)

        for symbol in row["alias_symbol"].split("|"):
            if symbol.strip():
                aliases[symbol.strip()].add(hid)

assert len(hgnc_records) > 30000

hgnc_to_modern = defaultdict(set)

for gid, annotation in modern.items():
    hid = annotation["hgnc_id"]

    if hid in hgnc_records:
        hgnc_to_modern[hid].add(gid)

for hid, row in hgnc_records.items():
    identifier = row["ensembl_gene_id"]

    if identifier:
        hgnc_to_modern[hid].update(
            modern_ids.get(stable(identifier), set())
        )

def hgnc_candidates(index, symbol):
    return {
        gid
        for hid in index.get(symbol, set())
        for gid in hgnc_to_modern[hid]
    }

def historical_to_modern(gids):
    return {
        current
        for gid in gids
        for current in modern_ids.get(stable(gid), set())
    }

print("Approved HGNC records:", len(hgnc_records))

print("\n===== 6. RECONCILE ALL 25049 FEATURES =====")

baseline = read(prev / "all_feature_annotation.tsv")
evidence = read(prev / "annotated_three_method_evidence.tsv")

assert len(baseline) == 25049
assert len(evidence) == 20177

pattern = (
    r"ENSG[0-9]{11}(?:\.[0-9]+)?"
    r"(?:_PAR_Y)?"
)

mapping = []
usage = defaultdict(set)

for item in baseline:

    feature = item["feature_id"]

    explicit = re.fullmatch(
        rf"(?:(.+):)?({pattern})", feature
    )

    label = feature
    historical = set()
    direct = set()
    chosen = ""
    status = "unresolved"

    if explicit:

        label, identifier = explicit.groups()
        label = label or ""

        historical = set(
            old_ids.get(stable(identifier), set())
        )

        direct = set(
            modern_ids.get(stable(identifier), set())
        )

    elif not re.search(pattern, feature):

        historical = set(old_names.get(label, set()))

    historical_current = historical_to_modern(historical)

    exact = set(modern_names.get(label, set()))

    approved_ids = hgnc_candidates(approved, label)
    previous_ids = hgnc_candidates(previous, label)
    alias_ids = hgnc_candidates(aliases, label)

    name_evidence = exact | approved_ids | previous_ids

    candidates = (
        direct | historical_current | name_evidence
    )

    if explicit:

        if len(direct) == 1:

            gid = next(iter(direct))

            old_label_matches = any(
                label in old[h]["names"]
                for h in historical
            )

            modern_label_matches = (
                label in modern[gid]["names"]
            )

            nomenclature_matches = (
                gid in approved_ids or gid in previous_ids
            )

            if candidates != {gid}:
                status = "explicit_identifier_name_conflict"

            elif historical_current == {gid} and (
                not label
                or old_label_matches
                or modern_label_matches
                or nomenclature_matches
            ):
                chosen = gid
                status = "historical_explicit_id_supported"

            elif not historical and (
                not label or modern_label_matches
                or nomenclature_matches
            ):
                chosen = gid
                status = "modern_explicit_id_only"

            else:
                status = "explicit_label_unresolved"

        elif not direct:
            status = "historical_id_absent_from_modern"

        else:
            status = "ambiguous_explicit_id"

    elif re.search(pattern, feature):

        status = "complex_identifier_review"

    elif len(candidates) == 1:

        gid = next(iter(candidates))

        if (
            len(historical) == 1
            and historical_current == {gid}
        ):
            chosen = gid
            status = "historical_symbol_supported"

        elif historical:
            status = "historical_symbol_requires_review"

        elif exact == {gid}:
            chosen = gid
            status = "modern_exact_symbol_only"

        elif approved_ids == {gid}:
            chosen = gid
            status = "HGNC_approved_symbol_only"

        elif previous_ids == {gid}:
            chosen = gid
            status = "HGNC_previous_symbol_only"

    elif len(candidates) > 1:

        status = "conflicting_or_ambiguous_candidates"

    elif alias_ids:

        status = "HGNC_alias_only_review"

    for gid in candidates:
        usage[gid].add(feature)

    mapping.append({
        "feature_id": feature,
        "previous_mapping_status": item["mapping_status"],
        "previous_provisional_unique":
            item["provisional_unique_mapping"],
        "reconciliation_status": status,
        "historical_gene_ids": ";".join(sorted(historical)),
        "candidate_modern_ids": ";".join(sorted(candidates)),
        "HGNC_alias_candidates": ";".join(sorted(alias_ids)),
        "candidate_count": len(candidates),
        "selected_gene_id": chosen
    })

print("\n===== 7. CHECK GENE COLLISIONS =====")

historical_statuses = {
    "historical_explicit_id_supported",
    "historical_symbol_supported"
}

for row in mapping:

    gid = row["selected_gene_id"]
    status = row["reconciliation_status"]

    collision = bool(gid and len(usage[gid]) > 1)

    row["many_to_one_collision"] = collision

    row["reconciled_unique_candidate"] = (
        bool(gid) and not collision
    )

    row["historically_supported_unique"] = (
        row["reconciled_unique_candidate"]
        and status in historical_statuses
    )

    annotation = modern.get(gid, {})

    row["ensembl_gene_id"] = stable(gid)
    row["gene_name"] = ";".join(
        sorted(annotation.get("names", set()))
    )
    row["gene_type"] = annotation.get("gene_type", "")
    row["hgnc_id"] = annotation.get("hgnc_id", "")
    row["chromosome_GRCh38"] = annotation.get("chromosome", "")
    row["start_GRCh38"] = annotation.get("start", "")
    row["end_GRCh38"] = annotation.get("end", "")
    row["strand"] = annotation.get("strand", "")

fields = list(mapping[0])

strict = [
    r for r in mapping if r["historically_supported_unique"]
]

expanded = [
    r for r in mapping if r["reconciled_unique_candidate"]
]

unresolved = [
    r for r in mapping if not r["reconciled_unique_candidate"]
]

for subset in (strict, expanded):
    assert len({
        r["ensembl_gene_id"] for r in subset
    }) == len(subset)

write("historical_reconciliation.tsv", mapping, fields)
write("historically_supported.tsv", strict, fields)
write("expanded_candidate_mapping.tsv", expanded, fields)
write("unresolved_features.tsv", unresolved, fields)

print(json.dumps(
    dict(Counter(
        r["reconciliation_status"] for r in mapping
    )),
    indent=2
))

print("Historically supported unique:", len(strict))
print("Expanded unique candidates:", len(expanded))
print("Unresolved:", len(unresolved))

print("\n===== 8. INTEGRATE ALL STATISTICAL EVIDENCE =====")

lookup = {r["feature_id"]: r for r in mapping}

integrated = [
    {**r, **lookup[r["feature_id"]]}
    for r in evidence
]

assert len(integrated) == 20177

write(
    "reconciled_expression_atlas.tsv",
    integrated, list(integrated[0])
)

print("\n===== 9. CONSTRUCT MATCHED ENRICHMENT BACKGROUNDS =====")

coverage = []

for tier in [
    "historically_supported_unique",
    "reconciled_unique_candidate"
]:

    background = [
        r for r in integrated if r[tier]
    ]

    assert len({
        r["ensembl_gene_id"] for r in background
    }) == len(background)

    write(
        f"{tier}_background.tsv",
        background, list(integrated[0])
    )

    for flag in [
        "three_method_consensus",
        "three_method_large_effect",
        "three_method_multi_contrast",
        "three_method_multi_contrast_large_effect"
    ]:

        original = [
            r for r in integrated if r[flag] == "TRUE"
        ]

        selected = [
            r for r in background if r[flag] == "TRUE"
        ]

        result = {
            "annotation_tier": tier,
            "evidence_layer": flag,
            "tested_background": len(background),
            "original_features": len(original),
            "mapped_features": len(selected),
            "coverage_percent":
                100 * len(selected) / len(original)
                if original else 0
        }

        coverage.append(result)

        print(json.dumps(result))

        if flag == "three_method_multi_contrast_large_effect":

            for direction, predicate in [
                ("higher", lambda x: x > 0),
                ("lower", lambda x: x < 0)
            ]:

                subset = [
                    r for r in selected
                    if predicate(float(r["edgeR_logFC"]))
                ]

                assert {
                    r["ensembl_gene_id"] for r in subset
                } <= {
                    r["ensembl_gene_id"] for r in background
                }

                write(
                    f"{tier}_{direction}_priority.tsv",
                    subset, list(integrated[0])
                )

write("annotation_coverage.tsv", coverage, list(coverage[0]))

print("\n===== 10. REVIEW IMPORTANT HISTORICAL LABELS =====")

for feature in [
    "IL8", "PTPN22", "IRAK4", "GPR183",
    "Metazoa_SRP", "RNA5-8S5"
]:
    if feature in lookup:
        print(json.dumps(lookup[feature]))

print("\n===== 11. RECORD ANNOTATION PROVENANCE =====")

report = {
    "status": "historical_annotation_reconciliation_completed",
    "retrieval_recorded_utc":
        datetime.now(timezone.utc).isoformat(),
    "source_annotation": "UCSC_2014_plus_Ensembl75",
    "exact_original_UCSC_model_available": False,
    "modern_reference": "GENCODE_v47",
    "original_features": len(mapping),
    "historically_supported_unique": len(strict),
    "expanded_unique_candidates": len(expanded),
    "unresolved_features": len(unresolved),
    "mapping_status_counts": dict(Counter(
        r["reconciliation_status"] for r in mapping
    )),
    "annotation_sources": {
        "ensembl75": {
            "url": os.environ["IGA_ENS_URL"],
            "sha256": digest(old_gtf)
        },
        "hgnc_snapshot": {
            "url": os.environ["IGA_HGNC_URL"],
            "sha256": digest(hgnc_file)
        },
        "gencode47": {
            "sha256": digest(new_gtf)
        }
    },
    "publisher_checksums_independently_verified": False,
    "source_directory": str(data),
    "coverage": coverage,
    "alias_only_mappings_accepted": False,
    "duplicate_features_aggregated": False,
    "pathway_enrichment_performed": False,
    "therapeutic_targets_validated": False,
    "upstream_annotation_sha256":
        digest(prev / "validation.json"),
    "output_sha256": {
        p.name: digest(p)
        for p in sorted(run.iterdir())
        if p.suffix in {".tsv", ".py"}
    }
}

(run / "validation.json").write_text(
    json.dumps(report, indent=2) + "\n"
)

print(json.dumps(report, indent=2))
print("\nPASS: Historical annotation reconciliation.")

