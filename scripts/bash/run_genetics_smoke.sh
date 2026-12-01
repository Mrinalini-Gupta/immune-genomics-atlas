#!/usr/bin/env bash

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"

mkdir -p "$ROOT/scratch"

TEST_DIR=$(mktemp -d "$ROOT/scratch/genetics-smoke.XXXXXX")

conda run \
    --no-capture-output \
    --name iga-genetics \
    bash "$ROOT/tests/genetics_smoke.sh" "$TEST_DIR" \
    2>&1 | tee "$TEST_DIR/smoke.log"

echo "$TEST_DIR"
