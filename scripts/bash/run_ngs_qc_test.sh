#!/usr/bin/env bash

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"

cd "$ROOT"

command -v conda >/dev/null

mkdir -p "$ROOT/scratch"

RUN_DIR=$(mktemp -d \
    "$ROOT/scratch/nextflow-ngs-qc.XXXXXX")

mkdir -p "$RUN_DIR/reads"
mkdir -p "$RUN_DIR/results"

PIPELINE="$ROOT/workflows/nextflow/ngs-qc/main.nf"

echo "===== NGS QUALITY CONTROL PIPELINE ====="
echo "Run directory: $RUN_DIR"

echo ""
echo "===== GENERATE SYNTHETIC READS ====="

conda run \
    --no-capture-output \
    --name iga-core \
    python "$ROOT/scripts/generate_synthetic_fastq.py" \
    --outdir "$RUN_DIR/reads"

echo ""
echo "===== EXECUTE NEXTFLOW NGS WORKFLOW ====="

cd "$RUN_DIR"

conda run \
    --no-capture-output \
    --name iga-core \
    bash -c '
        set -euo pipefail

        export JAVA_HOME="$CONDA_PREFIX/lib/jvm"
        export NXF_JAVA_HOME="$JAVA_HOME"
        export NXF_OPTS="-Xms128m -Xmx1024m"

        nextflow run "$1" \
            --reads "$2/reads/*.fastq" \
            -output-dir "$2/results" \
            -ansi-log false \
            -with-trace trace.tsv \
            2>&1 | tee nextflow-run.log

    ' bash "$PIPELINE" "$RUN_DIR"

echo ""
echo "===== VALIDATE NGS RESULTS ====="

conda run \
    --no-capture-output \
    --name iga-core \
    python "$ROOT/tests/validate_ngs_qc.py" \
    --results "$RUN_DIR/results"

echo ""
echo "===== VALIDATION SUMMARY ====="

cat "$RUN_DIR/results/qc_validation_summary.tsv"

echo ""
echo "===== EXECUTION TRACE ====="

test -s "$RUN_DIR/trace.tsv"

cat "$RUN_DIR/trace.tsv"

echo ""
echo "===== MULTIQC REPORT ====="

echo "$RUN_DIR/results/multiqc/multiqc_report.html"

echo ""
echo "===== ALL NGS WORKFLOW CHECKS PASSED ====="
