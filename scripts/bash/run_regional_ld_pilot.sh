#!/usr/bin/env bash

set -euo pipefail

ROOT="$(cd "$(dirname "$0")/../.." && pwd)"

if [[ $# -ne 6 ]]; then
    echo "Usage:"
    echo "$0 GWAS SOURCE FILTERED KING RAW OUTPUT"
    exit 2
fi

export IGA_ROOT="$ROOT"
export IGA_GWAS="$1"
export IGA_SOURCE="$2"
export IGA_FILTERED="$3"
export IGA_KING="$4"
export IGA_RAW="$5"
export IGA_OUTPUT="$6"

OUTPUT="$IGA_OUTPUT"

mkdir -p "$OUTPUT"

if [[ -n "$(ls -A "$OUTPUT")" ]]; then
    echo "ERROR: Output directory must be empty."
    exit 1
fi

cd "$ROOT"

git check-ignore "$OUTPUT/ld_matrix.rds" >/dev/null

run_genetics() {
    conda run \
        --no-capture-output \
        --name iga-genetics \
        "$@"
}

echo "===== VERIFY WORKFLOW INPUTS ====="

run_genetics python - <<'PYTHON'
import hashlib
import json
import os

from pathlib import Path

def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(
            handle, "sha256"
        ).hexdigest()

gwas = Path(os.environ["IGA_GWAS"])
raw = Path(os.environ["IGA_RAW"])
king = Path(os.environ["IGA_KING"])

assert digest(gwas) == (
    "c366ffd1b4466195ab3f0ae9dcb9081ee"
    "626ac90ae7e2184c3680f78084dff5c"
)

for env, report_name in [
    ("IGA_SOURCE", "reference_qc_report.json"),
    ("IGA_FILTERED", "filtered_reference_report.json"),
    ("IGA_KING", "genomewide_report.json")
]:

    directory = Path(os.environ[env])

    report = json.loads(
        (directory / report_name).read_text()
    )

    for name, expected in report["output_sha256"].items():

        assert digest(directory / name) == expected, name

    print("PASS:", report_name)

report = json.loads(
    (king / "genomewide_report.json").read_text()
)

assert report["samples"] == 503

assert report["flagged_pairs"] == 0

assert report["chromosomes"] == list(range(1, 23))

samples = (
    raw / "EUR.samples.txt"
).read_text().splitlines()

assert len(samples) == len(set(samples)) == 503

sample_hash = digest(raw / "EUR.samples.txt")

for entry in report["chromosome_results"]:

    assert entry["sample_list_sha256"] == sample_hash

print("PASS: Genotype reference and relatedness verified.")
PYTHON

echo ""
echo "===== STAGE 1: GWAS HARMONISATION ====="

run_genetics python -B \
    "$ROOT/src/python/genetics/harmonise_gwas_reference.py"

echo ""
echo "===== STAGE 2: REGIONAL GENOTYPE EXTRACTION ====="

run_genetics plink2 \
    --pfile "$IGA_FILTERED/chr1_eur_maf01" \
    --extract "$OUTPUT/regional_variant_ids.txt" \
    --export vcf id-paste=iid \
    --threads 2 \
    --memory 2048 \
    --out "$OUTPUT/regional_genotypes"

run_genetics bcftools query \
    -l "$OUTPUT/regional_genotypes.vcf" \
    > "$OUTPUT/regional_samples.txt"

run_genetics bcftools query \
    -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' \
    "$OUTPUT/regional_genotypes.vcf" \
    > "$OUTPUT/regional_gt.tsv"

echo ""
echo "===== STAGE 3: ALT DOSAGE VALIDATION ====="

run_genetics python -B \
    "$ROOT/src/python/genetics/prepare_regional_dosages.py"

echo ""
echo "===== STAGE 4: SIGNED LD AND FIGURES ====="

export IGA_LD_SCRIPT="$ROOT/src/R/genetics/calculate_regional_ld.R"

(
    export PATH="/usr/bin:/bin:/usr/sbin:/sbin:/usr/local/bin"
    export OPENBLAS_NUM_THREADS=2
    export OMP_NUM_THREADS=2

    cd "$ROOT/environments/r"

    /usr/local/bin/Rscript --vanilla -e '
        source("renv/activate.R")
        source(Sys.getenv("IGA_LD_SCRIPT"))
    '
)

echo ""
echo "PASS: Regional LD workflow executed."
