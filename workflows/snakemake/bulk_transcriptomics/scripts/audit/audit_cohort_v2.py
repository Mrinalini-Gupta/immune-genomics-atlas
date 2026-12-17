import os
import csv
import gzip
import json
import math
import re
import hashlib

from pathlib import Path
from collections import Counter, defaultdict

run = Path(os.environ["IGA_RUN"])
raw = Path(os.environ["IGA_RAW"])
meta = Path(os.environ["IGA_META"])

matrix = (
    raw / "processed" /
    "GSE89408_GEO_count_matrix_rename.txt.gz"
)

def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

metadata = meta / "joined_sample_run_manifest.tsv"

assert digest(metadata) == (
    "f19b1ca3d554268e5cc7278084fc37e706"
    "e80d35cdd3b20be896cb3f6867b1f7"
)

with metadata.open() as f:
    samples = list(csv.DictReader(f, delimiter="\t"))

assert len(samples) == 218
assert len({r["geo_accession"] for r in samples}) == 218

def normalise(text):

    key = re.sub(r"[^a-z0-9]", "", text.lower())

    prefixes = {
        "normaltissue": "healthytissue",
        "oatissue": "osteoarthritistissue",
        "agtissue": "arthralgiatissue",
        "undifftissue": "undifferentiatedarthritistissue",
        "ratissue": "rheumatoidarthritistissue"
    }

    for short, full in prefixes.items():

        match = re.fullmatch(
            short + r"([0-9]+)", key
        )

        if match:
            return full + str(int(match.group(1)))

    return key

aliases = defaultdict(set)

for sample in samples:
    for value in [
        sample["geo_accession"],
        sample["title"]
    ]:
        aliases[normalise(value)].add(
            sample["geo_accession"]
        )

by_accession = {
    r["geo_accession"]: r for r in samples
}

print("Metadata group counts:")
print(json.dumps(
    dict(Counter(r["group"] for r in samples)),
    indent=2
))

feature_ids = set()
duplicate_rows = 0
missing_ids = 0
fractional = 0
zeros = 0
invalid = 0
negative = 0
nonfinite = 0
rows = 0
all_zero_rows = 0
bad_width = 0
examples = []
max_value = 0.0

with gzip.open(matrix, "rt", encoding="utf-8-sig") as f:

    reader = csv.reader(f, delimiter="\t")

    header = next(reader)
    first = next(reader)

    # Some R-generated matrices omit the row-name header.
    if len(first) == len(header) + 1:
        header = ["feature_id"] + header

    print("\nHeader column count:", len(header))
    print("First 12 column names:", header[:12])

    sample_columns = {}
    unmatched_columns = []

    for i, name in enumerate(header):

        if i == 0:
            continue

        matches = aliases.get(normalise(name), set())

        if len(matches) == 1:
            sample_columns[i] = next(iter(matches))
        else:
            unmatched_columns.append({
                "column_index": i + 1,
                "column_name": name,
                "candidate_matches": sorted(matches)
            })

    sums = {i: 0.0 for i in sample_columns}
    positive = Counter()

    from itertools import chain

    for fields in chain([first], reader):

        rows += 1

        if len(fields) != len(header):
            bad_width += 1
            continue

        feature = fields[0].strip()

        if not feature:
            missing_ids += 1

        if feature in feature_ids:
            duplicate_rows += 1

        feature_ids.add(feature)

        if len(examples) < 15:
            examples.append(feature)

        row_positive = False

        for i in sample_columns:

            try:
                value = float(fields[i])
            except ValueError:
                invalid += 1
                continue

            if not math.isfinite(value):
                nonfinite += 1
                continue

            if value < 0:
                negative += 1
                continue

            sums[i] += value

            if value == 0:
                zeros += 1
            else:
                positive[i] += 1
                row_positive = True

            if not value.is_integer():
                fractional += 1

            max_value = max(max_value, value)

        if not row_positive and sample_columns:
            all_zero_rows += 1

matched_ids = list(sample_columns.values())
matched_unique = set(matched_ids)

missing_samples = sorted(
    set(by_accession) - matched_unique
)

duplicate_sample_columns = (
    len(matched_ids) - len(matched_unique)
)

sample_audit = []

for i, accession in sample_columns.items():

    sample = by_accession[accession]

    sample_audit.append({
        "matrix_column_index": i + 1,
        "matrix_column_name": header[i],
        "geo_accession": accession,
        "group": sample["group"],
        "library_size": sums[i],
        "positive_features": positive[i]
    })

with (run / "sample_column_audit.tsv").open("w") as f:

    fields = [
        "matrix_column_index",
        "matrix_column_name",
        "geo_accession",
        "group",
        "library_size",
        "positive_features"
    ]

    writer = csv.DictWriter(
        f, fieldnames=fields, delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(sample_audit)

(run / "unmatched_columns.json").write_text(
    json.dumps(unmatched_columns, indent=2) + "\n"
)

(run / "matrix_header.json").write_text(
    json.dumps(header, indent=2) + "\n"
)

numeric_cells = (rows - bad_width) * len(sample_columns)

complete_matching = (
    len(matched_unique) == 218
    and duplicate_sample_columns == 0
    and len(header) == 219
    and not unmatched_columns
    and len(sample_columns) == 218
)

basic_audit_passed = (
    complete_matching
    and bad_width == 0
    and missing_ids == 0
    and duplicate_rows == 0
    and invalid == 0
    and negative == 0
    and nonfinite == 0
    and rows > 0
    and all(value > 0 for value in sums.values())
)

report = {
    "status": "cohort_matrix_audit_completed",
    "dataset": "GSE89408",
    "source_url": os.environ["IGA_COUNT_URL"],
    "compressed_bytes": matrix.stat().st_size,
    "local_sha256": digest(matrix),
    "publisher_checksum_verified": False,
    "feature_rows": rows,
    "unique_feature_ids": len(feature_ids),
    "feature_id_examples": examples,
    "duplicate_feature_rows": duplicate_rows,
    "missing_feature_ids": missing_ids,
    "matched_sample_columns": len(sample_columns),
    "unique_matched_samples": len(matched_unique),
    "duplicate_sample_columns": duplicate_sample_columns,
    "unmatched_columns": unmatched_columns,
    "missing_geo_samples": missing_samples,
    "matched_group_counts": dict(Counter(
        by_accession[a]["group"] for a in matched_unique
    )),
    "numeric_cells_audited": numeric_cells,
    "fractional_values": fractional,
    "zero_values": zeros,
    "invalid_values": invalid,
    "negative_values": negative,
    "nonfinite_values": nonfinite,
    "malformed_rows": bad_width,
    "all_zero_feature_rows": (
        all_zero_rows if sample_columns else None
    ),
    "maximum_observed_value": max_value,
    "minimum_library_size": min(sums.values()) if sums else None,
    "maximum_library_size": max(sums.values()) if sums else None,
    "basic_matrix_audit_passed": basic_audit_passed,
    "raw_integer_count_compatibility": (
        basic_audit_passed and fractional == 0
    ),
    "data_type_confirmed": False,
    "statistical_design_approved": False,
    "differential_expression_performed": False,
    "dataset_specific_rights_confirmation": "not_established"
}

(run / "matrix_audit.json").write_text(
    json.dumps(report, indent=2) + "\n"
)

print("\n===== MATRIX AUDIT REPORT =====")
print(json.dumps(report, indent=2))

if basic_audit_passed:
    print("\nPASS: Basic matrix structure and numeric audit.")
else:
    print("\nREVIEW REQUIRED: Matrix structure or sample matching.")

print("No count transformations performed.")
