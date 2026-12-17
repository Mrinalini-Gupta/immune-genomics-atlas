import csv
import hashlib
import json
import os
import subprocess
import time
from pathlib import Path
from collections import Counter

raw = Path(os.environ["IGA_RAW"]) / "fastq"
meta = Path(os.environ["IGA_META"])
run = Path(os.environ["IGA_RUN"])

def digest(path, algorithm="sha256"):
    with path.open("rb") as f:
        return hashlib.file_digest(f, algorithm).hexdigest()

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

metadata = json.loads(
    (meta / "metadata_report.json").read_text()
)

for name, expected in metadata["file_sha256"].items():
    assert digest(meta / name) == expected, name

original = read_tsv(meta / "pilot_download_manifest.tsv")
all_samples = read_tsv(meta / "joined_sample_run_manifest.tsv")

control = next(r for r in original if r["group"] == "healthy")
case = next(r for r in original if r["group"] == "early_RA")

assert control["run_accession"] == "SRR4785836"
assert case["run_accession"] == "SRR4785895"

attempts = []

def quarantine(path):
    target = path.with_name(
        path.name + f".quarantine.{time.time_ns()}"
    )
    path.rename(target)
    print("PRESERVED INVALID FILE:", target.name, flush=True)

def gzip_magic(path):
    with path.open("rb") as f:
        return f.read(2) == b"\x1f\x8b"

def valid(path, size, md5):
    return (
        path.exists()
        and path.stat().st_size == size
        and digest(path, "md5") == md5
        and subprocess.run(
            ["gzip", "-t", str(path)]
        ).returncode == 0
    )

def acquire(sample, mate, allow_download=True):

    accession = sample["run_accession"]
    filename = f"{accession}_{mate}.fastq.gz"

    path = raw / filename
    partial = raw / (filename + ".part")

    size = int(sample[f"r{mate}_bytes"])
    md5 = sample[f"r{mate}_md5"]
    url = sample[f"r{mate}_url"]

    assert url.startswith("https://ftp.sra.ebi.ac.uk/")
    assert url.endswith("/" + filename)

    used = None

    print("\nFILE:", filename, flush=True)

    if path.exists():
        assert valid(path, size, md5), (
            f"Existing file failed verification: {path}"
        )
        print("PASS: Existing verified file reused.", flush=True)

    else:
        if not allow_download:
            raise RuntimeError(f"Expected local file missing: {path}")

        if partial.exists():
            if (
                partial.stat().st_size < 4096
                or partial.stat().st_size > size
                or not gzip_magic(partial)
            ):
                quarantine(partial)

        candidates = [
            url,
            url.replace("https://", "ftp://", 1)
        ]

        for candidate in candidates:

            for attempt in range(2):

                if partial.exists() and partial.stat().st_size == size:
                    if valid(partial, size, md5):
                        break
                    quarantine(partial)

                print("Trying:", candidate, flush=True)

                command = [
                    "curl", "-q", "-4",
                    "--fail", "--location",
                    "--connect-timeout", "20",
                    "--max-time", "1200",
                    "--speed-limit", "1024",
                    "--speed-time", "90",
                    "--max-filesize", str(size),
                    "--output", str(partial)
                ]

                if partial.exists():
                    command += ["--continue-at", "-"]

                result = subprocess.run(command + [candidate])

                attempts.append({
                    "file": filename,
                    "url": candidate,
                    "curl_exit_code": result.returncode,
                    "received_bytes": (
                        partial.stat().st_size
                        if partial.exists() else 0
                    )
                })

                (run / "recovery_attempts.json").write_text(
                    json.dumps(attempts, indent=2) + "\n"
                )

                if valid(partial, size, md5):
                    used = candidate
                    break

                if partial.exists():
                    if (
                        partial.stat().st_size < 4096
                        or partial.stat().st_size >= size
                        or not gzip_magic(partial)
                    ):
                        quarantine(partial)

                if result.returncode in {22, 78}:
                    break

            if valid(partial, size, md5):
                partial.rename(path)
                break

        if not path.exists():
            print("UNAVAILABLE:", filename, flush=True)
            return None

    print("PASS: Size, MD5 and gzip integrity.", flush=True)

    return {
        "run_accession": accession,
        "mate": mate,
        "filename": filename,
        "source_url": url,
        "download_url_used": used,
        "bytes": size,
        "publisher_md5": md5,
        "observed_md5": digest(path, "md5"),
        "sha256": digest(path),
        "gzip_integrity": "passed"
    }

# Preserve and verify the three completed files.

control_records = [
    acquire(control, 1, False),
    acquire(control, 2, False)
]

case_r1 = acquire(case, 1, False)
case_r2 = acquire(case, 2)

substitution = False

if case_r2 is None:

    print("\nORIGINAL RA MATE REMAINS UNAVAILABLE.")
    print("Selecting alternative technical pilot sample.")

    counts = Counter(
        r["geo_accession"] for r in all_samples
    )

    def eligible(row):
        try:
            return (
                row["group"] == "early_RA"
                and row["status"] == "eligible_paired_run"
                and counts[row["geo_accession"]] == 1
                and float(row["age"]) >= 18
                and row["run_accession"] != "SRR4785895"
            )
        except ValueError:
            return False

    alternatives = sorted(
        [r for r in all_samples if eligible(r)],
        key=lambda r: (
            int(r["total_bytes"]),
            r["geo_accession"]
        )
    )

    assert alternatives, "No eligible alternative RA sample"

    case = alternatives[0]

    print("ALTERNATIVE:", case["run_accession"], flush=True)

    case_r1 = acquire(case, 1)
    case_r2 = acquire(case, 2)

    assert case_r1 and case_r2, (
        "Alternative sample acquisition incomplete"
    )

    substitution = True

records = control_records + [case_r1, case_r2]

assert len(records) == 4
assert all(
    r["publisher_md5"] == r["observed_md5"]
    for r in records
)

selected = [control, case]

write_tsv(
    run / "effective_pilot_manifest.tsv",
    selected
)

sheet = []

for sample in selected:

    accession = sample["run_accession"]

    sheet.append({
        "sample": accession,
        "group": sample["group"],
        "r1": str(raw / f"{accession}_1.fastq.gz"),
        "r2": str(raw / f"{accession}_2.fastq.gz")
    })

write_tsv(run / "samplesheet.tsv", sheet)

report = {
    "status": "fastq_acquisition_validated",
    "dataset": "GSE89408",
    "files_verified": 4,
    "samples": 2,
    "original_case": "SRR4785895",
    "effective_case": case["run_accession"],
    "sample_substitution": substitution,
    "substitution_reason": (
        "original_R2_unavailable"
        if substitution else None
    ),
    "total_bytes": sum(r["bytes"] for r in records),
    "files": records,
    "biological_inference": False,
    "usage_scope": "local_noncommercial_technical_validation",
    "dataset_specific_rights_confirmation": "not_established"
}

(run / "acquisition_report.json").write_text(
    json.dumps(report, indent=2) + "\n"
)

print("\n===== FINAL ACQUISITION REPORT =====")
print(json.dumps(report, indent=2))
print("PASS: All four effective FASTQ files verified.")
