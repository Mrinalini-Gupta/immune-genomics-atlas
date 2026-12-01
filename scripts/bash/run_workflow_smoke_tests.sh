#!/usr/bin/env bash

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"

cd "$ROOT"

command -v conda >/dev/null

mkdir -p "$ROOT/scratch"

RUN_DIR=$(mktemp -d \
    "$ROOT/scratch/workflow-smoke.XXXXXX")

NEXTFLOW_DIR="$RUN_DIR/nextflow"
SNAKEMAKE_DIR="$RUN_DIR/snakemake"

mkdir -p "$NEXTFLOW_DIR" "$SNAKEMAKE_DIR"

echo "===== WORKFLOW SMOKE TESTS ====="
echo "Run directory: $RUN_DIR"

cp "$ROOT/workflows/nextflow/smoke/main.nf" \
    "$NEXTFLOW_DIR/main.nf"

cp "$ROOT/workflows/snakemake/smoke/Snakefile" \
    "$SNAKEMAKE_DIR/Snakefile"

echo ""
echo "===== NEXTFLOW EXECUTION ====="

conda run \
    --no-capture-output \
    --name iga-core \
    bash -c '
        set -euo pipefail

        cd "$1"

        export JAVA_HOME="$CONDA_PREFIX/lib/jvm"
        export NXF_JAVA_HOME="$JAVA_HOME"
        export NXF_OPTS="-Xms128m -Xmx1024m"

        nextflow run main.nf \
            -ansi-log false \
            2>&1 | tee smoke-test.log
    ' bash "$NEXTFLOW_DIR"

echo ""
echo "===== SNAKEMAKE EXECUTION ====="

conda run \
    --no-capture-output \
    --name iga-snakemake \
    bash -c '
        set -euo pipefail

        cd "$1"

        snakemake \
            --snakefile Snakefile \
            --cores 2 \
            --resources mem_mb=1024 \
            --printshellcmds \
            2>&1 | tee smoke-test.log
    ' bash "$SNAKEMAKE_DIR"

echo ""
echo "===== VALIDATE WORKFLOW OUTPUTS ====="

conda run \
    --no-capture-output \
    --name iga-core \
    python "$ROOT/tests/validate_smoke_outputs.py" \
    --nextflow-dir "$NEXTFLOW_DIR" \
    --snakemake-dir "$SNAKEMAKE_DIR"

echo ""
echo "===== VERIFY SNAKEMAKE INCREMENTAL EXECUTION ====="

conda run \
    --no-capture-output \
    --name iga-snakemake \
    bash -c '
        set -euo pipefail

        cd "$1"

        snakemake \
            --snakefile Snakefile \
            --cores 2 \
            --resources mem_mb=1024 \
            2>&1 | tee incremental-test.log

        grep -Fq "Nothing to be done" \
            incremental-test.log
    ' bash "$SNAKEMAKE_DIR"

echo ""
echo "PASS: Snakemake incremental execution."

echo ""
echo "===== ALL WORKFLOW SMOKE TESTS PASSED ====="

echo "Outputs retained in: $RUN_DIR"
