import os
import csv
import json
import gzip
import re
import hashlib
import zipfile

from pathlib import Path
from collections import defaultdict, Counter

run = Path(os.environ["IGA_RUN"])
idx = Path(os.environ["IGA_IDX"])
ref = Path(os.environ["IGA_REF"])
trim = Path(os.environ["IGA_TRIM"])
out = run / "mapping_review"

def read_tsv(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))

def write_tsv(name, rows):
    if not rows:
        return
    with (out / name).open("w", newline="") as f:
        writer = csv.DictWriter(
            f, fieldnames=list(rows[0]),
            delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)

def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

print("===== 1. VERIFY QUANTIFICATION INTEGRITY =====")

validation = json.loads((run / "validation.json").read_text())

assert validation["status"] == \
    "nextflow_salmon_quantification_passed"

for name, expected in validation["output_sha256"].items():
    assert digest(run / name) == expected, name

print("PASS: Quantification output checksums.")

reference = json.loads((ref / "reference_report.json").read_text())

for name, expected in reference["sha256"].items():
    assert digest(ref / name) == expected, name

print("PASS: Reference integrity.")

print("\n===== 2. READ GENCODE ANNOTATION =====")

mapping = {
    r["transcript_id"]: r["gene_id"]
    for r in read_tsv(ref / "tx2gene.tsv")
}

gene_info = {}

with gzip.open(
    ref / "gencode.v47.annotation.gtf.gz", "rt"
) as f:
    for line in f:

        if line.startswith("#"):
            continue

        fields = line.rstrip("\n").split("\t")

        if fields[2] != "gene":
            continue

        attrs = dict(re.findall(
            r'(\w+) "([^"]*)"', fields[8]
        ))

        gene_info[attrs["gene_id"]] = {
            "gene_name": attrs.get("gene_name", ""),
            "gene_type": attrs.get(
                "gene_type",
                attrs.get("gene_biotype", "unknown")
            ),
            "chromosome": fields[0]
        }

print("Reference transcripts:", len(mapping))
print("Annotated genes:", len(gene_info))

print("\n===== 3. SALMON MAPPING AND LIBRARY METADATA =====")

biotype_rows = []
top_gene_rows = []
sample_reports = []
target_sets = []

for sample in validation["samples"]:

    accession = sample["sample"]
    directory = run / "results" / accession

    meta = json.loads(
        (directory / "aux_info/meta_info.json").read_text()
    )

    lib = json.loads(
        (directory / "lib_format_counts.json").read_text()
    )

    command = json.loads(
        (directory / "cmd_info.json").read_text()
    )

    print("\nSAMPLE:", accession)
    print("SALMON METADATA:")
    print(json.dumps(meta, indent=2))

    print("LIBRARY FORMAT COUNTS:")
    print(json.dumps(lib, indent=2))

    print("RECORDED COMMAND PARAMETERS:")
    print(json.dumps(command, indent=2))

    (out / f"{accession}_metadata.json").write_text(
        json.dumps({
            "metadata": meta,
            "library": lib,
            "command": command
        }, indent=2) + "\n"
    )

    assert int(meta["num_processed"]) == \
        sample["processed_fragments"]

    assert int(meta["num_mapped"]) == \
        sample["mapped_fragments"]

    quant = read_tsv(directory / "quant.sf")

    targets = {r["Name"] for r in quant}
    target_sets.append(targets)

    genes = defaultdict(float)

    for row in quant:
        genes[mapping[row["Name"]]] += float(row["NumReads"])

    total = sum(genes.values())

    biotypes = defaultdict(float)
    mitochondrial = 0.0

    for gene, count in genes.items():

        annotation = gene_info.get(gene, {})
        biotype = annotation.get("gene_type", "unknown")

        biotypes[biotype] += count

        if annotation.get("chromosome") in {"chrM", "MT"}:
            mitochondrial += count

    print("\nGENE BIOTYPE ABUNDANCE:")
    print("Percentages are relative to estimated mapped fragments.")

    for biotype, count in sorted(
        biotypes.items(),
        key=lambda item: -item[1]
    ):
        row = {
            "sample": accession,
            "gene_type": biotype,
            "estimated_fragments": round(count, 4),
            "percent_mapped_fragments": round(
                100 * count / total, 6
            )
        }

        biotype_rows.append(row)

        if row["percent_mapped_fragments"] >= 0.1:
            print(
                biotype,
                row["percent_mapped_fragments"],
                "%"
            )

    rrna = sum(
        count for biotype, count in biotypes.items()
        if biotype in {"rRNA", "Mt_rRNA"}
    )

    report = {
        "sample": accession,
        "mapping_percent": sample["mapping_percent"],
        "library_format": lib.get("expected_format"),
        "rRNA_percent_of_mapped": round(
            100 * rrna / total, 6
        ),
        "mitochondrial_percent_of_mapped": round(
            100 * mitochondrial / total, 6
        ),
        "genes_with_positive_counts": sum(
            count > 0 for count in genes.values()
        )
    }

    sample_reports.append(report)

    print("\nSAMPLE COMPOSITION:")
    print(json.dumps(report, indent=2))

    print("\nTOP 15 GENES BY ESTIMATED FRAGMENT COUNT:")

    for gene, count in sorted(
        genes.items(),
        key=lambda item: -item[1]
    )[:15]:

        row = {
            "sample": accession,
            "gene_id": gene,
            **gene_info.get(gene, {
                "gene_name": "",
                "gene_type": "unknown",
                "chromosome": ""
            }),
            "estimated_fragments": round(count, 4),
            "percent_mapped_fragments": round(
                100 * count / total, 6
            )
        }

        top_gene_rows.append(row)

        print(
            row["gene_name"],
            row["gene_type"],
            row["percent_mapped_fragments"],
            "%"
        )

assert target_sets[0] == target_sets[1]

write_tsv("gene_biotype_abundance.tsv", biotype_rows)
write_tsv("top_abundant_genes.tsv", top_gene_rows)

print("\n===== 4. DUPLICATE TRANSCRIPT INVESTIGATION =====")

targets = target_sets[0]
missing = set(mapping) - targets

print("Reference transcripts:", len(mapping))
print("Quantified transcripts:", len(targets))
print("Missing transcripts:", len(missing))

index_dir = idx / "results/salmon_index"
duplicate_file = index_dir / "duplicate_clusters.tsv"

duplicate_rows = []
explained = set()
cross_gene = []

if duplicate_file.is_file():

    print("Duplicate cluster file:", duplicate_file)

    with duplicate_file.open() as f:
        for line in f:

            fields = line.rstrip("\n").split("\t")

            if len(fields) != 2:
                continue

            retained, removed = [
                value.split("|")[0].strip()
                for value in fields
            ]

            if retained not in mapping or removed not in mapping:
                continue

            if removed in missing and retained in targets:
                explained.add(removed)

            row = {
                "retained_transcript": retained,
                "duplicate_transcript": removed,
                "retained_gene": mapping[retained],
                "duplicate_gene": mapping[removed],
                "same_gene": mapping[retained] == mapping[removed],
                "duplicate_absent_from_quant": removed in missing
            }

            duplicate_rows.append(row)

            if not row["same_gene"]:
                cross_gene.append(row)

    write_tsv("duplicate_transcripts.tsv", duplicate_rows)
    write_tsv("cross_gene_duplicates.tsv", cross_gene)

else:
    print("WARNING: Duplicate cluster file unavailable.")

unexplained = missing - explained

print("Parsed duplicate relationships:", len(duplicate_rows))
print("Missing transcripts explained:", len(explained))
print("Remaining unexplained transcripts:", len(unexplained))
print("Cross-gene duplicate relationships:", len(cross_gene))

(out / "unexplained_missing_transcripts.tsv").write_text(
    "transcript_id\n" +
    "".join(f"{tx}\n" for tx in sorted(unexplained))
)

print("\n===== 5. OVERREPRESENTED SEQUENCES =====")

overrepresented = []

for archive in sorted(
    (trim / "results/fastqc").glob("*_fastqc.zip")
):

    with zipfile.ZipFile(archive) as z:

        name = next(
            n for n in z.namelist()
            if n.endswith("/fastqc_data.txt")
        )

        active = False

        for line in z.read(name).decode().splitlines():

            if line.startswith(">>Overrepresented sequences"):
                active = True
                print("\n", archive.name, line)
                continue

            if active and line.startswith(">>END_MODULE"):
                break

            if active and not line.startswith("#"):

                fields = line.split("\t")

                if len(fields) != 4:
                    continue

                row = {
                    "fastqc_file": archive.name,
                    "sequence": fields[0],
                    "count": fields[1],
                    "percentage": fields[2],
                    "possible_source": fields[3]
                }

                overrepresented.append(row)

                print(
                    "Percentage:", row["percentage"],
                    "| Possible source:", row["possible_source"]
                )

write_tsv(
    "overrepresented_sequences.tsv",
    overrepresented
)

print("\n===== 6. FINAL MAPPING REVIEW =====")

summary = {
    "status": "mapping_diagnostics_completed",
    "samples": sample_reports,
    "reference_transcripts": len(mapping),
    "quantified_transcripts": len(targets),
    "missing_transcripts": len(missing),
    "missing_explained_by_duplicate_clusters": len(explained),
    "unexplained_missing_transcripts": len(unexplained),
    "cross_gene_duplicate_relationships": len(cross_gene),
    "duplicate_cluster_file_available": duplicate_file.is_file(),
    "overrepresented_sequence_records": len(overrepresented),
    "mapping_quality_review": "open",
    "unmapped_read_composition_established": False,
    "biological_inference": False
}

(out / "mapping_review.json").write_text(
    json.dumps(summary, indent=2) + "\n"
)

print(json.dumps(summary, indent=2))

print("\nPASS: Existing quantification results audited.")
