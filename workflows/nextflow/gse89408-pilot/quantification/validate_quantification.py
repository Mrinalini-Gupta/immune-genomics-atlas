import csv
import json
import math
import os
import hashlib
from pathlib import Path

run = Path(os.environ["IGA_RUN"])
ref = Path(os.environ["IGA_REF"])
evidence = Path(os.environ["IGA_EVIDENCE"])

def read_tsv(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))

def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

mapping = {
    r["transcript_id"]: r["gene_id"]
    for r in read_tsv(ref / "tx2gene.tsv")
}

assert len(mapping) == 385659

samples = read_tsv(run / "samplesheet.tsv")
rows = []
target_sets = []
files = []

for sample in samples:

    accession = sample["sample"]
    directory = run / "results" / accession

    meta = json.loads(
        (directory / "aux_info/meta_info.json").read_text()
    )

    lib = json.loads(
        (directory / "lib_format_counts.json").read_text()
    )

    processed = int(meta["num_processed"])
    mapped = int(meta["num_mapped"])

    assert processed == int(sample["expected_fragments"])
    assert 0 < mapped <= processed

    quant = read_tsv(directory / "quant.sf")

    names = [r["Name"] for r in quant]

    assert len(names) == len(set(names))
    assert set(names).issubset(mapping)

    target_sets.append(set(names))

    counts = [float(r["NumReads"]) for r in quant]
    tpms = [float(r["TPM"]) for r in quant]

    for row in quant:
        for column in ["Length", "EffectiveLength", "TPM", "NumReads"]:
            value = float(row[column])
            assert math.isfinite(value) and value >= 0

    tpm_sum = math.fsum(tpms)
    estimated_fragments = math.fsum(counts)

    assert abs(tpm_sum - 1e6) < 5

    rate = 100 * mapped / processed

    row = {
        "sample": accession,
        "group": sample["group"],
        "processed_fragments": processed,
        "mapped_fragments": mapped,
        "mapping_percent": round(rate, 4),
        "library_format": lib.get("expected_format", "unknown"),
        "compatible_fragment_ratio": lib.get(
            "compatible_fragment_ratio"
        ),
        "quantified_transcripts": len(quant),
        "expressed_transcripts": sum(c > 0 for c in counts),
        "transcripts_TPM_ge_1": sum(t >= 1 for t in tpms),
        "represented_genes": len({mapping[n] for n in names}),
        "reference_transcripts_not_in_quant": len(mapping) - len(names),
        "TPM_sum": tpm_sum,
        "estimated_fragment_sum": estimated_fragments,
        "estimated_minus_mapped": estimated_fragments - mapped,
        "mapping_review": "review_required" if rate < 70 else "above_pilot_review_threshold"
    }

    rows.append(row)

    print(json.dumps(row, indent=2))

    files.extend([
        p for p in directory.rglob("*") if p.is_file()
    ])

assert len(target_sets) == 2
assert target_sets[0] == target_sets[1]

missing = sorted(set(mapping) - target_sets[0])

(run / "reference_transcripts_not_in_quant.tsv").write_text(
    "transcript_id\n" + "".join(f"{name}\n" for name in missing)
)

tasks = read_tsv(evidence / "trace.tsv")

assert len(tasks) == 2

assert all(
    t["name"].split()[0] == "SALMON_QUANT"
    and t["status"] in {"COMPLETED", "CACHED"}
    for t in tasks
)

with (run / "quantification_summary.tsv").open("w", newline="") as f:
    writer = csv.DictWriter(
        f, fieldnames=list(rows[0]),
        delimiter="\t", lineterminator="\n"
    )
    writer.writeheader()
    writer.writerows(rows)

files.extend([
    run / "main.nf",
    run / "modules/salmon_quant.nf",
    run / "nextflow.config",
    run / "runtime-lock.txt",
    run / "samplesheet.tsv",
    run / "quantification_summary.tsv",
    run / "reference_transcripts_not_in_quant.tsv",
    run / "validate_quantification.py"
])

report = {
    "status": "nextflow_salmon_quantification_passed",
    "dataset": "GSE89408",
    "salmon_version": "1.10.3",
    "reference": "GENCODE_v47_GRCh38.p14",
    "index_type": "sparse_transcriptome_only",
    "genome_decoys": False,
    "samples": rows,
    "nextflow_tasks": 2,
    "identical_transcript_targets": True,
    "transcript_annotation_matching": "passed",
    "library_strandedness_review": "pending",
    "duplicate_transcript_review": "pending",
    "biological_inference": False,
    "execution_directory": str(evidence),
    "output_sha256": {
        str(p.relative_to(run)): digest(p)
        for p in files
    }
}

(run / "validation.json").write_text(
    json.dumps(report, indent=2) + "\n"
)

print("PASS: Both quantification outputs validated.")
