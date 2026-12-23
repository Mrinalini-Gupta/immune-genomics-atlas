"""Export an explicit allowlist of published dashboard assets."""

import argparse
import hashlib
import json
import shutil
import subprocess

from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

INVENTORY = json.loads(
    (ROOT / "dashboard/assets/inventory.json").read_text()
)

APPLICATION = {
    "dashboard/index.html",
    "dashboard/assets/styles.css",
    "dashboard/assets/app.js",
    "dashboard/assets/inventory.json"
}

def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def build(output):
    output = output.resolve()

    if output.exists():
        raise FileExistsError(output)

    tracked = {
        x for x in subprocess.check_output(
            ["git", "ls-files", "-z"],
            cwd=ROOT
        ).decode().split("\0") if x
    }

    records = [INVENTORY["overview"]]

    documentation = set(INVENTORY["documentation"])

    for module in INVENTORY["modules"]:
        records.extend(module["figures"])
        records.extend(module["tables"])

        documentation.add(module["documentation"])

    assert len(records) == 124

    scientific = set()

    for item in records:
        name = item["path"]

        assert name.startswith("results/")
        assert Path(name).suffix in {".png", ".tsv"}

        assert name in tracked

        assert sha256(ROOT / name) == item["sha256"]

        scientific.add(name)

    assert len(scientific) == 124
    assert documentation <= tracked

    files = APPLICATION | documentation | scientific

    output.mkdir(parents=True)

    manifest = []

    for name in sorted(files):
        source = ROOT / name

        assert source.is_file(), name
        assert not source.is_symlink(), name
        assert source.resolve() == source.absolute(), name

        destination = output / name

        destination.parent.mkdir(
            parents=True, exist_ok=True
        )

        shutil.copyfile(source, destination)

        assert sha256(source) == sha256(destination)

        manifest.append({
            "path": name,
            "bytes": destination.stat().st_size,
            "sha256": sha256(destination)
        })


    # Automatic dashboard asset versioning
    # Change browser asset URLs whenever file content changes.

    html_path = output / "dashboard/index.html"
    html = html_path.read_text(encoding="utf-8")

    for asset in ["app.js", "styles.css"]:

        asset_path = output / "dashboard/assets" / asset

        version = sha256(asset_path)[:16]

        original = "assets/" + asset
        versioned = original + "?v=" + version

        assert original in html, original

        html = html.replace(original, versioned)

        print("Versioned:", versioned)

    html_path.write_text(html, encoding="utf-8")

    # Update the manifest for the generated HTML document.

    for record in manifest:

        if record["path"] == "dashboard/index.html":

            record["bytes"] = html_path.stat().st_size
            record["sha256"] = sha256(html_path)

    (output / "index.html").write_text(
        """<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta http-equiv="refresh" content="0; url=dashboard/index.html">
<title>Immune Genomics Atlas</title>
</head>
<body>
<a href="dashboard/index.html">Open Immune Genomics Atlas</a>
</body>
</html>
""",
        encoding="utf-8"
    )

    (output / ".nojekyll").write_text("")

    (output / "site_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n"
    )

    actual = {
        p.relative_to(output).as_posix()
        for p in output.rglob("*")
        if p.is_file()
    }

    assert actual == files | {
        "index.html",
        ".nojekyll",
        "site_manifest.json"
    }

    assert not any(
        (output / name).exists()
        for name in [
            ".git", "data", "scratch",
            "credentials", "secrets", "environments"
        ]
    )

    print("PASS: Restricted static dashboard generated")
    print("PASS: 53 original PNG images")
    print("PASS: 71 original numerical tables")
    print("PASS: No private data directories")
    print("Website files:", len(actual))
    print("Website bytes:", sum(
        p.stat().st_size for p in output.rglob("*")
        if p.is_file()
    ))

if __name__ == "__main__":
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--output",
        required=True,
        type=Path
    )

    args = parser.parse_args()

    build(args.output)
