#!/usr/bin/env bash

set -euo pipefail

CONTEXT="${1:?Provide an approved build context}"

IMAGE="iga-evidence:local"

if ! command -v docker >/dev/null 2>&1; then
    echo "Docker is not installed."
    exit 2
fi

docker info >/dev/null

test -f "$CONTEXT/Dockerfile"
test -f "$CONTEXT/payload/containers/bundle_manifest.json"

echo "===== BUILD CONTAINER IMAGE ====="

docker build \
    --tag "$IMAGE" \
    "$CONTEXT"

echo ""
echo "===== ISOLATED CONTAINER NUMERICAL CHECK ====="

docker run \
    --rm \
    --network none \
    --read-only \
    --cap-drop ALL \
    --security-opt no-new-privileges:true \
    "$IMAGE" \
    python containers/runtime.py check

echo ""
echo "===== CONTAINER HTTP SMOKE TEST ====="

CID="$(docker run \
    -d \
    --network none \
    --read-only \
    --cap-drop ALL \
    --security-opt no-new-privileges:true \
    "$IMAGE")"

trap 'docker rm -f "$CID" >/dev/null 2>&1 || true' EXIT

READY=0

for attempt in $(seq 1 30)
do

    if docker exec "$CID" python -c \
        "import urllib.request; urllib.request.urlopen('http://127.0.0.1:8765/dashboard/index.html', timeout=2).close()" \
        >/dev/null 2>&1
    then

        READY=1
        break

    fi

    sleep 1

done

test "$READY" = "1"

docker exec "$CID" python -c \
    "import os; assert os.getuid() != 0; print('PASS: Non-root execution')"

docker exec "$CID" python -c \
    "import urllib.request, json; d=json.load(urllib.request.urlopen('http://127.0.0.1:8765/dashboard/assets/inventory.json')); assert d['counts']=={'modules':10,'figures':53,'tables':71}; print('PASS: Scientific inventory delivered')"

echo "PASS: Actual Docker execution"
echo "PASS: Container HTTP smoke test"
