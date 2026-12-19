"""Regression tests for the synthetic discovery release."""

import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
import unittest

from pathlib import Path

BASE = Path(__file__).resolve().parents[3]
SRC = BASE / "src/python/singlecell/discovery"
EVID = BASE / "benchmarks/singlecell/discovery"
CFG = BASE / "configs/singlecell-discovery"

RUNNER = SRC / "run_discovery_benchmark.py"
MANIFEST = EVID / "release_source_manifest.json"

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
        capture_output=True,
        text=True
    )

class DiscoveryReleaseTests(unittest.TestCase):

    def test_source_integrity(self):

        for name, expected in read(MANIFEST)["files"].items():

            path = BASE / name

            self.assertTrue(path.is_file())
            self.assertFalse(path.is_symlink())
            self.assertEqual(sha(path), expected)

    def test_analytical_sources(self):

        scripts = list(SRC.glob("*.py"))

        self.assertEqual(len(scripts), 5)

        for path in scripts:
            compile(path.read_text(), path.name, "exec")

    def test_source_lineage(self):

        lineage = read(EVID / "source_lineage.json")

        self.assertEqual(len(lineage), 4)

        for item in lineage:

            self.assertEqual(
                sha(SRC / item["source_name"]),
                item["portable_sha256"]
            )

    def test_discovery_configuration(self):

        cfg = read(CFG / "discovery_configuration.json")

        for key, expected in {
            "target_counts": 10000,
            "n_highly_variable_genes": 1500,
            "n_pcs": 30,
            "n_neighbors": 15,
            "primary_resolution": 0.5,
            "primary_seed": 180431
        }.items():
            self.assertEqual(cfg[key], expected)

        self.assertFalse(
            cfg["ground_truth_used_for_clustering"]
        )

    def test_marker_configuration(self):

        cfg = read(CFG / "annotation_configuration.json")

        panels = cfg["marker_panels"]

        self.assertEqual(len(panels), 6)

        markers = [
            gene
            for panel in panels.values()
            for gene in panel
        ]

        self.assertEqual(len(markers), 240)
        self.assertEqual(len(set(markers)), 240)

        self.assertEqual(
            cfg["minimum_top_two_score_margin"], 0.25
        )

        self.assertEqual(
            cfg["minimum_confident_cell_support"], 0.65
        )

        self.assertFalse(cfg["forced_one_to_one_assignment"])

    def test_historical_outcomes(self):

        evidence = read(
            EVID / "historical_discovery_metrics.json"
        )

        expected = {
            "A_baseline_qc": (8527, 8516, 422),
            "B_hybrid_qc": (8127, 8117, 141),
            "C_clean_reference": (9000, 8987, 0)
        }

        results = evidence[
            "annotation_evaluation"
        ]["arm_results"]

        for arm, values in expected.items():

            result = results[arm]
            methods = result["methods"]

            self.assertEqual(
                methods["cluster_annotation"]
                ["clean_singlets"]["correct"],
                values[0]
            )

            self.assertEqual(
                methods["cell_marker_annotation"]
                ["clean_singlets"]["correct"],
                values[1]
            )

            self.assertEqual(
                result["residual_doublets"],
                values[2]
            )

        self.assertFalse(
            evidence["limitations"]["real_data_approved"]
        )

    def test_verify_only(self):

        result = execute(RUNNER, "--verify-only")

        self.assertEqual(
            result.returncode, 0,
            result.stdout + result.stderr
        )

    def test_cli_help(self):

        result = execute(RUNNER, "--help")

        self.assertEqual(result.returncode, 0)
        self.assertIn("--output", result.stdout)
        self.assertIn("--verify-only", result.stdout)

    def test_existing_output_rejected(self):

        with tempfile.TemporaryDirectory() as directory:

            sentinel = Path(directory) / "sentinel.txt"

            sentinel.write_text("preserve")

            result = execute(
                RUNNER, "--output", directory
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

            clone = Path(directory) / "candidate"
            clone.mkdir()

            files = list(read(MANIFEST)["files"])

            files.append(str(MANIFEST.relative_to(BASE)))

            for name in files:

                target = clone / name

                target.parent.mkdir(
                    parents=True, exist_ok=True
                )

                shutil.copyfile(BASE / name, target)

            damaged = (
                clone / "configs/singlecell-discovery/"
                "annotation_configuration.json"
            )

            with damaged.open("a") as stream:
                stream.write("\n")

            result = execute(
                clone / RUNNER.relative_to(BASE),
                "--verify-only"
            )

            self.assertNotEqual(result.returncode, 0)

            self.assertIn(
                "Discovery source verification failed",
                result.stdout + result.stderr
            )

if __name__ == "__main__":
    unittest.main(verbosity=2)
