"""Integrity, configuration and CLI regression tests."""

import hashlib
import json
import math
import shutil
import subprocess
import sys
import tempfile
import unittest

from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]

RUNNER = ROOT / "src/python/singlecell/run_qc_benchmark.py"

EVID = ROOT / "benchmarks/singlecell"

def read(path):
    return json.loads(Path(path).read_text())

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def execute(runner, *args):
    return subprocess.run(
        [
            sys.executable, "-I", "-B",
            str(runner), *map(str, args)
        ],
        cwd=runner.parents[3],
        capture_output=True,
        text=True
    )

class ReleaseTests(unittest.TestCase):

    def test_source_manifest(self):

        manifest = read(
            EVID / "release_source_manifest.json"
        )["files"]

        for relative, expected in manifest.items():
            path = ROOT / relative

            self.assertTrue(path.is_file())
            self.assertFalse(path.is_symlink())
            self.assertEqual(sha(path), expected)

        actual = {
            str(p.relative_to(ROOT))
            for p in ROOT.rglob("*")
            if p.is_file()
            and not p.relative_to(ROOT).parts[0] == "scratch"
        }

        actual.discard(
            "benchmarks/singlecell/release_source_manifest.json"
        )

        # A complete repository can contain unrelated modules.
        # Check that every declared release file exists.
        self.assertTrue(set(manifest).issubset(actual))

    def test_historical_sources(self):

        folder = (
            ROOT / "src/python/singlecell/benchmark_sources"
        )

        sources = list(folder.rglob("*.py"))

        self.assertEqual(len(sources), 21)

        self.assertEqual(
            len({sha(p) for p in sources}), 18
        )

        for source in sources:
            compile(
                source.read_text(),
                source.name,
                "exec"
            )

    def test_frozen_model(self):

        spec = read(
            ROOT / "configs/singlecell-qc/"
            "frozen_candidate_specification.json"
        )

        self.assertEqual(
            spec["selected_method"], "M05_hybrid_25"
        )

        self.assertEqual(spec["scrublet_weight"], 0.25)

        self.assertEqual(
            spec["threshold"], 0.8424556213017751
        )

        self.assertEqual(
            spec["threshold_rule"], "strictly_greater_than"
        )

        self.assertFalse(spec["approved_for_real_data"])

        source = (
            ROOT / "src/python/singlecell/benchmark_sources/"
            "hybrid/develop_hybrid_doublet_score.py"
        )

        self.assertEqual(
            sha(source), spec["score_source_sha256"]
        )

    def test_locked_environment_inventory(self):

        packages = read(
            ROOT / "environments/"
            "singlecell-package-inventory.json"
        )

        self.assertEqual(len(packages), 171)

        records = [
            read(p)
            for p in (
                Path(sys.prefix) / "conda-meta"
            ).glob("*.json")
        ]

        actual = {
            r["name"]: {
                "version": r["version"],
                "build": r["build"],
                "platform": r["subdir"]
            }
            for r in records
        }

        self.assertEqual(actual, packages)

    def test_historical_scientific_outcomes(self):

        data = read(
            EVID / "historical_benchmark_metrics.json"
        )

        self.assertEqual(
            set(data),
            {"development", "independent", "stress"}
        )

        expected_totals = {
            "development": 7555613,
            "independent": 6600308,
            "stress": 7055617
        }

        for scenario, total in expected_totals.items():

            row = data[scenario]

            self.assertEqual(
                row["challenge_count_total"], total
            )

            m = row["candidate"]

            accepted = (
                m["clean_singlet_retention"] >= 0.95
                and m["heterotypic_removal"] >= 0.80
                and m["overall_abnormality_removal"] >= 0.80
                and m["auroc"] >= 0.85
            )

            self.assertEqual(
                accepted,
                row["model_targets_met"]
            )

        self.assertTrue(data["development"]["model_targets_met"])
        self.assertTrue(data["independent"]["model_targets_met"])
        self.assertFalse(data["stress"]["model_targets_met"])

    def test_verify_only(self):

        result = execute(RUNNER, "--verify-only")

        self.assertEqual(
            result.returncode, 0, result.stderr
        )

        self.assertIn(
            "Release source manifest verified",
            result.stdout
        )

    def test_cli_help(self):

        result = execute(RUNNER, "--help")

        self.assertEqual(result.returncode, 0)

        for scenario in [
            "development", "independent", "stress"
        ]:
            self.assertIn(scenario, result.stdout)

    def test_existing_output_rejected(self):

        with tempfile.TemporaryDirectory() as directory:

            target = Path(directory)

            sentinel = target / "sentinel.txt"
            sentinel.write_text("preserve")

            result = execute(
                RUNNER,
                "--scenario", "development",
                "--output", target
            )

            self.assertNotEqual(result.returncode, 0)

            self.assertIn(
                "Output directory must not already exist",
                result.stdout + result.stderr
            )

            self.assertEqual(
                sentinel.read_text(), "preserve"
            )

    def test_tampered_source_rejected(self):

        with tempfile.TemporaryDirectory() as directory:

            copy_root = Path(directory) / "release"
            copy_root.mkdir()

            manifest = read(
                EVID / "release_source_manifest.json"
            )

            names = list(manifest["files"]) + [
                "benchmarks/singlecell/release_source_manifest.json"
            ]

            for relative in names:
                target = copy_root / relative
                target.parent.mkdir(
                    parents=True, exist_ok=True
                )
                shutil.copyfile(ROOT / relative, target)

            damaged = (
                copy_root / "configs/singlecell-qc/"
                "qc_configuration.json"
            )

            with damaged.open("a") as f:
                f.write("\n")

            result = execute(
                copy_root / "src/python/singlecell/"
                "run_qc_benchmark.py",
                "--verify-only"
            )

            self.assertNotEqual(result.returncode, 0)

            self.assertIn(
                "Source verification failed",
                result.stdout + result.stderr
            )

if __name__ == "__main__":
    unittest.main(verbosity=2)
