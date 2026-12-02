#!/usr/bin/env bash

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"

cd "$ROOT"

PY="$ROOT/src/python/genetics"
R="$ROOT/src/R/genetics"

run_python() {

    local module="$1"

    shift

    conda run \
        --no-capture-output \
        --name iga-genetics \
        python -B "$PY/$module" "$@"
}

run_tests() {

    conda run \
        --no-capture-output \
        --name iga-genetics \
        python -B - <<'PYTHON'
import sys

sys.path.insert(0, "src/python/genetics")

import audit_gwas
import audit_variant_identity
import audit_statistical_consistency
import audit_reference_alleles
import standardise_gwas
import extract_associations

for module in [
    audit_gwas,
    audit_variant_identity,
    audit_statistical_consistency,
    audit_reference_alleles,
    standardise_gwas,
    extract_associations
]:

    print("Testing:", module.__name__)

    module.self_test()

print("PASS: All six GWAS module self-test suites.")
PYTHON

    /usr/local/bin/Rscript --vanilla -e '
        files <- list.files(
            "src/R/genetics",
            pattern = "[.]R$",
            full.names = TRUE
        )
        stopifnot(length(files) >= 2)
        for (f in files) {
            invisible(parse(file = f))
            cat("PASS: R syntax:", f, "\n")
        }
    '
}

if [[ "${1:-}" == "--self-test" ]]; then

    run_tests

    exit 0

fi

if [[ "$#" -ne 4 ]]; then

    echo "Usage: $0 RAW_GWAS FASTA HG19_SIZES HG38_SIZES"

    echo "Supply absolute paths to existing verified inputs."

    echo "Alternatively: $0 --self-test"

    exit 1

fi

DATA="$1"
REF="$2"
HG19="$3"
HG38="$4"

EXPECTED_SHA="bce30ae497edda9201d8a03fd02798f57bd8cede608a5684f83c5f7380510615"

hash_file() {

    shasum -a 256 "$1" | awk '{print $1}'
}

for path in "$DATA" "$REF" "$REF.fai" "$REF.gz" "$HG19" "$HG38"
do

    test -s "$path"

done

test "$(hash_file "$DATA")" = "$EXPECTED_SHA"

test "$(hash_file "$REF")" = \
"92b96d16b307d824f3b6b9dc63feb237a75226f82ca2166d51ecec039bee4449"

test "$(hash_file "$HG19")" = \
"b404927655a4aada254ea94ad4da0c8901ed0737e67a0dcabedf673354b1f505"

test "$(hash_file "$HG38")" = \
"e1d9152418038457a959e949d99c9caf7ae3e4f87cfbb4ffe7d8b9a54ba1202b"

python3 - <<'PYTHON'
import shutil

assert shutil.disk_usage(".").free >= 10 * 1024**3

print("PASS: Sufficient local disk space.")
PYTHON

run_tests

mkdir -p "$ROOT/scratch"

RUN=$(mktemp -d "$ROOT/scratch/gwas-replay.XXXXXX")

mkdir -p "$RUN"/{structural,identity,statistical,reference,standardised,visualisation,associations}

git check-ignore "$RUN/standardised/standardised_snps.tsv.gz"

echo "Pipeline output: $RUN"

echo "===== STAGE 1: STRUCTURAL QC ====="

run_python audit_gwas.py \
    --input "$DATA" \
    --expected-sha256 "$EXPECTED_SHA" \
    --output "$RUN/structural/qc_report.json"

echo "===== STAGE 2: VARIANT IDENTITY QC ====="

cp "$HG19" "$RUN/identity/hg19.chrom.sizes"

cp "$HG38" "$RUN/identity/hg38.chrom.sizes"

run_python audit_variant_identity.py \
    --input "$DATA" \
    --previous "$RUN/structural/qc_report.json" \
    --output "$RUN/identity"

echo "===== STAGE 3: STATISTICAL CONSISTENCY ====="

run_python audit_statistical_consistency.py \
    --input "$DATA" \
    --previous "$RUN/identity" \
    --output "$RUN/statistical"

echo "===== STAGE 4: REFERENCE ALLELES ====="

run_python audit_reference_alleles.py \
    --input "$DATA" \
    --reference "$REF" \
    --chrom-sizes "$HG19" \
    --previous "$RUN/statistical" \
    --output "$RUN/reference"

echo "===== STAGE 5: SNP STANDARDISATION ====="

run_python standardise_gwas.py \
    --input "$DATA" \
    --reference "$REF" \
    --previous "$RUN/reference/reference_qc_report.json" \
    --output "$RUN/standardised"

STD="$RUN/standardised"

TABLE="$STD/standardised_snps.tsv"

INPUT="$TABLE.gz"

conda run \
    --no-capture-output \
    --name iga-genetics \
    bgzip -@ 2 -k "$TABLE"

gzip -t "$INPUT"

gzip -t "$STD/deferred_and_quarantined.tsv.gz"

test "$(hash_file "$TABLE")" = \
"$(gzip -dc "$INPUT" | shasum -a 256 | awk '{print $1}')"

conda run \
    --no-capture-output \
    --name iga-genetics \
    tabix -s 1 -b 2 -e 2 "$INPUT"

conda run \
    --no-capture-output \
    --name iga-genetics \
    tabix -l "$INPUT" \
    > "$STD/indexed_chromosomes.txt"

conda run \
    --no-capture-output \
    --name iga-genetics \
    tabix "$INPUT" 1:100000-1000000 \
    > "$STD/index_test.tsv"

awk -F '\t' \
    '$1 == "1" && $2 >= 100000 && $2 <= 1000000' \
    "$TABLE" \
    > "$STD/index_expected.tsv"

cmp "$STD/index_test.tsv" "$STD/index_expected.tsv"

export IGA_STD="$STD"

conda run --no-capture-output \
    --name iga-genetics \
    python - <<'PYTHON'
import json
import hashlib
import os
from pathlib import Path

out = Path(os.environ["IGA_STD"])

path = out / "standardisation_report.json"

report = json.loads(path.read_text())

assert report["sorted_unique_SNP_records"] == 11840928

assert (
    out / "indexed_chromosomes.txt"
).read_text().splitlines() == [
    str(i) for i in range(1, 23)
]

assert len(
    (out / "index_test.tsv").read_text().splitlines()
) == 622

hashes = {}

for name in [
    "standardised_snps.tsv.gz",
    "standardised_snps.tsv.gz.tbi",
    "deferred_and_quarantined.tsv.gz"
]:

    with (out / name).open("rb") as handle:

        hashes[name] = hashlib.file_digest(
            handle, "sha256"
        ).hexdigest()

report["output_sha256"] = hashes

report["output_validation"] = "passed"

report["replay_validation"] = {
    "compression_byte_identity": True,
    "indexed_query_completeness": True,
    "all_autosomes_indexed": True
}

path.write_text(
    json.dumps(report, indent=2) + "\n"
)

print("PASS: Standardised dataset and index.")
PYTHON

echo "===== STAGE 6: DIAGNOSTIC VISUALISATION ====="

run_python prepare_gwas_plots.py \
    --input "$INPUT" \
    --report "$STD/standardisation_report.json" \
    --sizes "$HG19" \
    --output "$RUN/visualisation"

export IGA_OUTPUT="$RUN/visualisation"
export IGA_R_SCRIPT="$R/plot_gwas_diagnostics.R"

(
    export PATH="/usr/bin:/bin:/usr/sbin:/sbin:/usr/local/bin"

    cd "$ROOT/environments/r"

    /usr/local/bin/Rscript --vanilla -e '
        source("renv/activate.R")
        stopifnot(isTRUE(renv::status()$synchronized))
        source(Sys.getenv("IGA_R_SCRIPT"))
    '
)

echo "===== STAGE 7: ASSOCIATION EXTRACTION ====="

run_python extract_associations.py \
    --input "$INPUT" \
    --expected-sha256 "$(hash_file "$INPUT")" \
    --output "$RUN/associations"

export IGA_OUTPUT="$RUN/associations"
export IGA_VIS="$RUN/visualisation"

export IGA_R_SCRIPT="$R/plot_mhc_sensitivity.R"

(
    export PATH="/usr/bin:/bin:/usr/sbin:/sbin:/usr/local/bin"

    cd "$ROOT/environments/r"

    /usr/local/bin/Rscript --vanilla -e '
        source("renv/activate.R")
        source(Sys.getenv("IGA_R_SCRIPT"))
    '
)

export IGA_RUN="$RUN"

conda run \
    --no-capture-output \
    --name iga-genetics \
    python - <<'PYTHON'
import json
import csv
import os
import math
from pathlib import Path

run = Path(os.environ["IGA_RUN"])

a = json.loads(
    (run / "associations/association_summary.json").read_text()
)

assert a["counts"]["total_snps"] == 11840928

assert a["counts"]["significant_snps"] == 31944

assert a["counts"]["significant_MHC"] == 28526

assert a["counts"]["significant_non_MHC"] == 3418

with (
    run / "associations/mhc_sensitivity_statistics.tsv"
).open() as handle:

    rows = list(csv.DictReader(handle, delimiter="\t"))

assert len(rows) == 2

assert math.isclose(
    float(rows[0]["lambda_gc"]),
    1.13398352948459,
    abs_tol=1e-8
)

assert math.isclose(
    float(rows[1]["lambda_gc"]),
    1.12174100335334,
    abs_tol=1e-8
)

figures = [
    "visualisation/manhattan_full.png",
    "visualisation/manhattan_zoom.png",
    "visualisation/qq_full.png",
    "visualisation/qq_zoom.png",
    "visualisation/chromosome_coverage.png",
    "associations/qq_mhc_comparison_full.png",
    "associations/qq_mhc_comparison_zoom.png"
]

for name in figures:

    with (run / name).open("rb") as handle:

        assert handle.read(8) == b"\x89PNG\r\n\x1a\n"

print("PASS: Expected association counts reproduced.")

print("PASS: Genomic inflation statistics reproduced.")

print("PASS: All seven PNG outputs present.")

PYTHON

test "$(hash_file "$DATA")" = "$EXPECTED_SHA"

make validate

echo "===== INTEGRATED GWAS REPLAY COMPLETE ====="

echo "Output: $RUN"
