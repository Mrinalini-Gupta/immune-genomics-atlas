"""Portable runtime for the published scientific evidence."""

import argparse
import hashlib
import json
import os
import subprocess
import sys

from pathlib import Path
from http.server import ThreadingHTTPServer

ROOT = Path(__file__).resolve().parents[1]

MANIFEST = ROOT / "containers/bundle_manifest.json"


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_bundle():
    if not MANIFEST.is_file():
        raise RuntimeError(
            "Bundle manifest missing. Run build_context.py first."
        )

    manifest = json.loads(
        MANIFEST.read_text(encoding="utf-8")
    )

    expected = {
        item["path"]: item
        for item in manifest["files"]
    }

    actual = {
        p.relative_to(ROOT).as_posix()
        for p in ROOT.rglob("*")
        if p.is_file() and p != MANIFEST
    }

    assert actual == set(expected), (
        actual - set(expected),
        set(expected) - actual
    )

    total_bytes = 0

    for name, item in expected.items():

        path = ROOT / name

        assert not path.is_symlink(), name
        assert path.resolve() == path.absolute(), name
        assert path.stat().st_size == item["bytes"], name
        assert sha256(path) == item["sha256"], name

        total_bytes += item["bytes"]

    print("PASS: Exact execution bundle inventory")
    print("PASS: All bundle checksums verified")
    print("Files:", len(expected))
    print("Bytes:", total_bytes)
    print("Source commit:", manifest["source_commit"])

    return manifest


def run_checks():
    verify_bundle()

    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"

    commands = [
        [
            sys.executable,
            "notebooks/build_notebooks.py",
            "--check"
        ],
        [
            sys.executable,
            "-m", "unittest",
            "discover",
            "-s", "dashboard/tests",
            "-v"
        ],
        [
            sys.executable,
            "-m", "unittest",
            "discover",
            "-s", "notebooks/tests",
            "-v"
        ]
    ]

    for command in commands:
        subprocess.run(
            command,
            cwd=ROOT,
            env=env,
            check=True
        )

    verify_bundle()

    print("PASS: Isolated runtime verification")
    print("PASS: Notebook output reproduction")
    print("PASS: Dashboard HTTP validation")
    print("PASS: Execution bundle remained unchanged")


def serve(host, port):
    verify_bundle()

    sys.path.insert(0, str(ROOT / "dashboard"))

    from serve import ResearchHandler

    server = ThreadingHTTPServer(
        (host, port),
        ResearchHandler
    )

    print(
        f"Research dashboard listening on {host}:{port}",
        flush=True
    )

    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        server.server_close()


def main():
    parser = argparse.ArgumentParser()

    sub = parser.add_subparsers(
        dest="command",
        required=True
    )

    sub.add_parser("verify")
    sub.add_parser("check")

    serving = sub.add_parser("serve")

    serving.add_argument(
        "--host",
        default="127.0.0.1"
    )

    serving.add_argument(
        "--port",
        type=int,
        default=8765
    )

    args = parser.parse_args()

    if args.command == "verify":
        verify_bundle()

    elif args.command == "check":
        run_checks()

    elif args.command == "serve":
        serve(args.host, args.port)


if __name__ == "__main__":
    sys.dont_write_bytecode = True
    main()
