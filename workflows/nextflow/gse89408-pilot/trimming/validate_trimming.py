import csv
import json
import os
import hashlib
import zipfile
import subprocess
from pathlib import Path

run = Path(os.environ["IGA_RUN"])
raw = Path(os.environ["IGA_RAWQC"])
evidence = Path(os.environ["IGA_EVIDENCE"])

def read_tsv(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))

def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

before = read_tsv(raw / "fastqc_summary.tsv")
samples = sorted({r["sample"] for r in before})

trimmed = run / "results/trimmed"
qc = run / "results/fastqc"

rows = []
files = []

for sample in samples:

    report = json.loads(
        (trimmed / f"{sample}_fastp.json").read_text()
    )

    a = report["summary"]["before_filtering"]
    b = report["summary"]["after_filtering"]

    original_reads = sum(
        int(r["total_sequences"])
        for r in before if r["sample"] == sample
    )

    assert a["total_reads"] == original_reads
    assert 0 < b["total_reads"] <= original_reads
    assert b["total_reads"] % 2 == 0

    for mate in (1, 2):

        fq = trimmed / f"{sample}_{mate}.trim.fastq.gz"
        archive = qc / f"{sample}_{mate}.trim_fastqc.zip"

        assert fq.stat().st_size > 0

        subprocess.run(["gzip", "-t", str(fq)], check=True)

        with zipfile.ZipFile(archive) as z:

            assert z.testzip() is None

            name = next(
                n for n in z.namelist()
                if n.endswith("/fastqc_data.txt")
            )

            data = z.read(name).decode()

            metrics = dict(
                line.split("\t", 1)
                for line in data.split(">>END_MODULE")[0].splitlines()
                if "\t" in line and not line.startswith("#")
            )

            assert int(metrics["Total Sequences"]) == \
                b["total_reads"] // 2

        files.extend([fq, archive])

    row = {
        "sample": sample,
        "input_read_pairs": original_reads // 2,
        "retained_read_pairs": b["total_reads"] // 2,
        "retained_percent": round(
            100 * b["total_reads"] / original_reads, 4
        ),
        "before_Q30_percent": round(100 * a["q30_rate"], 4),
        "after_Q30_percent": round(100 * b["q30_rate"], 4),
        "adapter_trimmed_reads": report.get(
            "adapter_cutting", {}
        ).get("adapter_trimmed_reads", 0)
    }

    rows.append(row)
    print(json.dumps(row))

tasks = read_tsv(evidence / "trace.tsv")

assert len(tasks) == 5
assert all(t["status"] in {"COMPLETED", "CACHED"} for t in tasks)

for process, expected in [
    ("FASTP", 2),
    ("POST_FASTQC", 2),
    ("MULTIQC", 1)
]:
    assert sum(
        t["name"].split(" ")[0] == process for t in tasks
    ) == expected

multiqc = run / "results/multiqc/multiqc_report.html"
assert multiqc.stat().st_size > 0

with (run / "trimming_summary.tsv").open("w", newline="") as f:
    writer = csv.DictWriter(
        f, fieldnames=list(rows[0]),
        delimiter="\t", lineterminator="\n"
    )
    writer.writeheader()
    writer.writerows(rows)

files.extend([
    multiqc,
    run / "trimming_summary.tsv",
    run / "fastp-osx-arm64.lock.txt",
    run / "main.nf",
    run / "nextflow.config",
    *sorted((run / "modules").glob("*.nf")),
    *sorted(trimmed.glob("*.json")),
    *sorted(trimmed.glob("*.html"))
])

validation = {
    "status": "nextflow_fastp_preprocessing_passed",
    "samples": rows,
    "nextflow_tasks": 5,
    "fastp_version": "0.24.3",
    "paired_read_counts_agree": True,
    "deduplication_applied": False,
    "biological_inference": False,
    "execution_directory": str(evidence),
    "output_sha256": {
        str(p.relative_to(run)): digest(p) for p in files
    }
}

(run / "validation.json").write_text(
    json.dumps(validation, indent=2) + "\n"
)

print("PASS: Read counts, gzip integrity and all five tasks.")
