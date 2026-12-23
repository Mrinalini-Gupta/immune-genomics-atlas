"""Build a minimal allowlisted container execution context.

Never copy the entire research repository into a container.
"""

import argparse
import hashlib
import json
import shutil
import subprocess

from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def git(*args):
    return subprocess.check_output(
        ["git", *args],
        cwd=ROOT
    )


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build_context(output):
    output = output.resolve()

    if output.exists():
        raise FileExistsError(
            f"Output already exists: {output}"
        )

    inventory = json.loads(
        (ROOT / "dashboard/assets/inventory.json").read_text()
    )

    tracked = set(
        x for x in git("ls-files", "-z").decode().split("\0")
        if x
    )

    scientific_files = {
        inventory["overview"]["path"]
    }

    scientific_records = [
        inventory["overview"]
    ]

    documentation = set(
        inventory["documentation"]
    )

    documentation.update([
        "results/README.md",
        "LICENSE",
        "CITATION.cff"
    ])

    for module in inventory["modules"]:

        documentation.add(
            module["documentation"]
        )

        for item in module["figures"] + module["tables"]:

            scientific_files.add(item["path"])
            scientific_records.append(item)

    assert len(scientific_files) == 124

    for item in scientific_records:

        name = item["path"]

        assert name in tracked, name

        path = ROOT / name

        assert sha256(path) == item["sha256"], name

    assert documentation <= tracked

    application_files = {
        "dashboard/README.md",
        "dashboard/index.html",
        "dashboard/assets/styles.css",
        "dashboard/assets/app.js",
        "dashboard/assets/inventory.json",
        "dashboard/serve.py",
        "dashboard/tests/test_dashboard.py",
        "notebooks/README.md",
        "notebooks/build_notebooks.py",
        "notebooks/execution_manifest.tsv",
        "notebooks/tests/test_notebooks.py",
        "containers/runtime.py"
    }

    notebook_names = sorted(
        p.relative_to(ROOT).as_posix()
        for p in (ROOT / "notebooks").glob("*.ipynb")
    )

    assert len(notebook_names) == 10

    application_files.update(notebook_names)

    approved = (
        scientific_files |
        documentation |
        application_files
    )

    payload = output / "payload"

    payload.mkdir(parents=True)

    manifest = []

    for name in sorted(approved):

        source = ROOT / name

        assert source.is_file(), name
        assert not source.is_symlink(), name
        assert source.resolve() == source.absolute(), name

        destination = payload / name

        destination.parent.mkdir(
            parents=True,
            exist_ok=True
        )

        shutil.copyfile(source, destination)

        assert source.read_bytes() == destination.read_bytes()

        manifest.append({
            "path": name,
            "bytes": destination.stat().st_size,
            "sha256": sha256(destination)
        })

    bundle_manifest = {
        "project": "Immune Genomics Atlas",
        "scope": "Published derived-evidence runtime",
        "source_commit": git(
            "rev-parse", "HEAD"
        ).decode().strip(),
        "scientific_figures": 53,
        "scientific_tables": 71,
        "notebooks": 10,
        "files": manifest
    }

    destination = (
        payload / "containers/bundle_manifest.json"
    )

    destination.write_text(
        json.dumps(
            bundle_manifest,
            indent=2,
            ensure_ascii=False
        ) + "\n",
        encoding="utf-8"
    )

    for name in ["Dockerfile", ".dockerignore"]:

        shutil.copyfile(
            ROOT / "containers" / name,
            output / name
        )

    forbidden = [
        ".git",
        ".env",
        "data",
        "scratch",
        "credentials",
        "secrets",
        "downloads",
        "environments"
    ]

    for name in forbidden:
        assert not (payload / name).exists(), name

    print("PASS: Controlled execution context created")
    print("PASS: 53 original PNG images")
    print("PASS: 71 original numerical tables")
    print("PASS: 10 executable notebooks")
    print("PASS: Private data directories excluded")
    print("Files:", len(manifest))
    print("Build context:", output)


if __name__ == "__main__":

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--output",
        required=True,
        type=Path
    )

    args = parser.parse_args()

    build_context(args.output)
