#!/usr/bin/env python3

"""Validate Apple Silicon Conda locks against installed packages."""

import json
import re
import subprocess
from pathlib import Path
from urllib.parse import urlsplit, unquote

ROOT = Path(__file__).resolve().parents[1]

environments = {
    "core": "iga-core",
    "snakemake": "iga-snakemake",
    "ngs": "iga-ngs",
    "genetics": "iga-genetics",
}

total = 0

for short, environment in environments.items():

    path = ROOT / "environments" / "locks" / (
        f"{short}-osx-arm64.lock.txt"
    )

    lines = path.read_text().splitlines()

    assert "@EXPLICIT" in lines, path

    urls = [
        line.strip()
        for line in lines
        if line.strip()
        and not line.startswith("#")
        and line.strip() != "@EXPLICIT"
    ]

    assert urls, f"Empty lockfile: {path}"

    locked = set()

    for url in urls:

        parsed = urlsplit(url)

        assert parsed.scheme == "https"
        assert parsed.netloc == "conda.anaconda.org"
        assert not parsed.query

        assert re.fullmatch(
            r"[a-fA-F0-9]{32}",
            parsed.fragment
        ), f"Invalid package checksum: {url}"

        parts = parsed.path.strip("/").split("/")

        assert len(parts) == 3
        assert parts[0] in {"conda-forge", "bioconda"}
        assert parts[1] in {"osx-arm64", "noarch"}

        filename = unquote(parts[-1])

        if filename.endswith(".conda"):
            filename = filename[:-6]
        elif filename.endswith(".tar.bz2"):
            filename = filename[:-8]
        else:
            raise ValueError(filename)

        locked.add(filename)

    assert len(locked) == len(urls)

    installed_records = json.loads(
        subprocess.check_output(
            [
                "conda", "list",
                "--name", environment,
                "--json"
            ],
            text=True
        )
    )

    installed = {
        f"{r['name']}-{r['version']}-"
        f"{r.get('build_string') or r['build']}"
        for r in installed_records
    }

    missing = installed - locked
    extra = locked - installed

    if missing or extra:
        print("Missing from lock:", sorted(missing))
        print("Missing from environment:", sorted(extra))
        raise RuntimeError(
            f"Environment mismatch: {environment}"
        )

    total += len(locked)

    print(
        f"PASS: {environment} | "
        f"{len(locked)} exact package builds"
    )

print(f"\nTotal Conda package records: {total}")
print("PASS: All four platform locks validated.")
