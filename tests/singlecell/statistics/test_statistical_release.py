#!/usr/bin/env python3
"""Permanent synthetic statistical release regression tests."""

import csv
import hashlib
import json
import runpy
import tempfile
import unittest

from pathlib import Path


ROOT = Path(__file__).resolve().parents[3]

BENCH = ROOT / "benchmarks/singlecell/statistics"

PY = ROOT / "src/python/singlecell/statistics"

MANIFEST = BENCH / "release_source_manifest.json"


def sha(path):

    return hashlib.sha256(
        path.read_bytes()
    ).hexdigest()


def read(path):

    return json.loads(path.read_text())


class StatisticalReleaseTests(unittest.TestCase):

    def test_01_release_manifest(self):

        mapping = read(MANIFEST)

        self.assertGreater(len(mapping), 26)

        for name, expected in mapping.items():

            path = ROOT / name

            self.assertEqual(path.resolve(), path)

            self.assertTrue(
                path.is_relative_to(ROOT)
            )

            self.assertTrue(path.is_file(), name)

            self.assertEqual(
                sha(path), expected, name
            )

    def test_02_python_source_syntax(self):

        programs = sorted(PY.glob("*.py"))

        self.assertEqual(len(programs), 11)

        for path in programs:

            compile(
                path.read_text(),
                str(path), "exec"
            )

    def test_03_source_lineage(self):

        records = read(
            BENCH / "source_lineage.json"
        )

        self.assertEqual(len(records), 11)

        r_sources = 0

        for row in records:

            path = ROOT / row["portable_source"]

            self.assertEqual(
                sha(path),
                row["portable_sha256"]
            )

            if path.suffix == ".R":

                r_sources += 1

                self.assertEqual(
                    row["historical_sha256"],
                    row["portable_sha256"]
                )

        self.assertEqual(r_sources, 3)

    def test_04_exact_reproducibility_reference(self):

        module = runpy.run_path(
            str(PY / "verify_statistical_replay.py")
        )

        rows = module["load_reference"]()

        self.assertEqual(len(rows), 107)

        self.assertEqual(
            sum(int(r["rows"]) for r in rows),
            1289005
        )

        self.assertEqual(
            sum(int(r["cells_compared"]) for r in rows),
            29087479
        )

    def test_05_primary_scientific_results(self):

        evidence = read(
            BENCH / "historical_statistical_metrics.json"
        )

        self.assertEqual(
            evidence["gene_tests_per_method"],
            210993
        )

        expected = {
            "edgeR_dataset": (63, 3),
            "edgeR_family": (94, 7),
            "DESeq2_dataset": (71, 14),
            "DESeq2_family": (93, 12),
            "consensus_dataset": (58, 3)
        }

        observed = {
            row["policy"]: (
                row["programmed_signal_discoveries"],
                row["programmed_null_discoveries"]
            )
            for row in evidence["primary_signal_recovery"]
        }

        self.assertEqual(observed, expected)

    def test_06_no_real_data_approval(self):

        evidence = read(
            BENCH / "reproducibility_results.json"
        )

        self.assertTrue(
            evidence["synthetic_only"]
        )

        self.assertFalse(
            evidence["real_data_approved"]
        )

        self.assertFalse(
            evidence["hybrid_model_approved"]
        )

        self.assertFalse(
            evidence["independent_biological_replication"]
        )

        self.assertFalse(
            evidence["cross_platform_reproducibility_verified"]
        )

    def test_07_manifest_tampering_rejected(self):

        module = runpy.run_path(
            str(PY / "create_statistical_contract.py")
        )

        verify = module["verify_mapping"]

        with tempfile.TemporaryDirectory() as directory:

            folder = Path(directory).resolve()

            path = folder / "test.tsv"

            path.write_text("gene_id\tcount\nG1\t10\n")

            mapping = {
                "test.tsv": sha(path)
            }

            verify(folder, mapping, 1)

            path.write_text("gene_id\tcount\nG1\t11\n")

            with self.assertRaises(RuntimeError):

                verify(folder, mapping, 1)

    def test_08_manifest_path_traversal_rejected(self):

        module = runpy.run_path(
            str(PY / "create_statistical_contract.py")
        )

        with tempfile.TemporaryDirectory() as directory:

            folder = Path(directory).resolve()

            with self.assertRaises(RuntimeError):

                module["verify_mapping"](
                    folder,
                    {"../unexpected.tsv": "0" * 64},
                    1
                )

    def test_09_exact_table_discrepancy_rejected(self):

        module = runpy.run_path(
            str(PY / "verify_statistical_replay.py")
        )

        with tempfile.TemporaryDirectory() as directory:

            path = Path(directory) / "scientific.tsv"

            path.write_text("gene\tlogFC\nG1\t1.0\n")

            expected = sha(path)

            module["verify_table"](path, expected)

            path.write_text("gene\tlogFC\nG1\t1.1\n")

            with self.assertRaises(RuntimeError):

                module["verify_table"](path, expected)

    def test_10_aggregate_benchmark_integrity(self):

        records = read(
            BENCH / "aggregate_benchmark_lineage.json"
        )

        self.assertEqual(len(records), 34)

        for row in records:

            self.assertEqual(
                sha(BENCH / row["artifact"]),
                row["sha256"]
            )


if __name__ == "__main__":

    unittest.main(verbosity=2)

