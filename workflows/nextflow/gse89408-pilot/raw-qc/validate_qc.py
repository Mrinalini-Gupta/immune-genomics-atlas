import csv
import json
import hashlib
import os
import zipfile

from pathlib import Path
from collections import Counter

run = Path(os.environ["IGA_RUN"])
evidence = Path(os.environ["IGA_EVIDENCE"])

def read_tsv(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))

def write_tsv(path, rows):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(
            f, fieldnames=list(rows[0]),
            delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)

def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

samples = read_tsv(run / "samplesheet.tsv")
groups = {r["sample"]: r["group"] for r in samples}

assert groups == {
    "SRR4785836": "healthy",
    "SRR4785924": "early_RA"
}

qc = run / "results/fastqc"
mq = run / "results/multiqc"

archives = sorted(qc.glob("*_fastqc.zip"))

expected = {
    f"{sample}_{mate}_fastqc.zip"
    for sample in groups
    for mate in (1, 2)
}

assert {p.name for p in archives} == expected

assert {
    p.name for p in qc.glob("*_fastqc.html")
} == {n.replace(".zip", ".html") for n in expected}

assert (mq / "multiqc_report.html").stat().st_size > 0
assert (mq / "multiqc_data").is_dir()

rows = []
modules = []

for path in archives:

    sample, mate, _ = path.stem.split("_")

    with zipfile.ZipFile(path) as z:

        assert z.testzip() is None

        data = next(
            n for n in z.namelist()
            if n.endswith("/fastqc_data.txt")
        )

        summary = next(
            n for n in z.namelist()
            if n.endswith("/summary.txt")
        )

        metrics = {}

        for line in z.read(data).decode().splitlines():

            if line.startswith(">>END_MODULE"):
                break

            if "\t" in line and not line.startswith("#"):
                key, value = line.split("\t", 1)
                metrics[key] = value

        flags = Counter()

        for line in z.read(summary).decode().splitlines():

            status, module, filename = line.split("\t")

            assert status in {"PASS", "WARN", "FAIL"}

            flags[status] += 1

            modules.append({
                "sample": sample,
                "mate": mate,
                "module": module,
                "status": status
            })

        row = {
            "sample": sample,
            "group": groups[sample],
            "mate": mate,
            "total_sequences": int(metrics["Total Sequences"]),
            "sequence_length": metrics["Sequence length"],
            "gc_percent": metrics["%GC"],
            "pass_modules": flags["PASS"],
            "warn_modules": flags["WARN"],
            "fail_modules": flags["FAIL"]
        }

        assert row["total_sequences"] > 0
        rows.append(row)

        print(json.dumps(row))

counts = {
    (r["sample"], r["mate"]): r["total_sequences"]
    for r in rows
}

for sample in groups:
    assert counts[sample, "1"] == counts[sample, "2"]

write_tsv(run / "fastqc_summary.tsv", rows)
write_tsv(run / "fastqc_modules.tsv", modules)

tasks = read_tsv(evidence / "trace.tsv")

assert len(tasks) == 3

assert all(
    t["status"] in {"COMPLETED", "CACHED"}
    for t in tasks
)

assert sum("FASTQC" in t["name"] for t in tasks) == 2
assert sum("MULTIQC" in t["name"] for t in tasks) == 1

files = [
    *archives,
    *qc.glob("*_fastqc.html"),
    *[p for p in mq.rglob("*") if p.is_file()],
    run / "fastqc_summary.tsv",
    run / "fastqc_modules.tsv",
    run / "main.nf",
    run / "nextflow.config",
    run / "modules/fastqc.nf",
    run / "modules/multiqc.nf",
    run / "samplesheet.tsv",
    run / "acquisition_report.json",
    run / "validate_qc.py"
]

report = {
    "status": "real_data_nextflow_qc_execution_passed",
    "dataset": "GSE89408",
    "samples": list(groups),
    "verified_fastq_files": 4,
    "fastqc_tasks": 2,
    "multiqc_tasks": 1,
    "paired_read_counts_agree": True,
    "total_read_pairs": sum(
        counts[s, "1"] for s in groups
    ),
    "qc_metrics": rows,
    "execution_directory": str(evidence),
    "biological_inference": False,
    "output_sha256": {
        str(p.relative_to(run)): digest(p)
        for p in sorted(files)
    }
}

(run / "validation.json").write_text(
    json.dumps(report, indent=2) + "\n"
)

print("PASS: All four FastQC reports validated.")
print("PASS: Paired read counts agree.")
print("PASS: MultiQC report generated.")
print("Total read pairs:", report["total_read_pairs"])
