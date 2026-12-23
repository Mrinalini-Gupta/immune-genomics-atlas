import hashlib
import json
import sys
import tempfile
import unittest

from pathlib import Path

sys.path.insert(
    0,
    str(Path(__file__).resolve().parents[1])
)

from iga_evidence.cli import (
    IntegrityError,
    boolean,
    number,
    rank_gene_records,
    safe_path,
    sha256,
    verify_checkpoints,
    verify_file,
    weighted_score
)


class EvidenceTests(unittest.TestCase):

    def setUp(self):

        self.temp = tempfile.TemporaryDirectory()

        self.root = Path(self.temp.name).resolve()

        self.file = self.root / "fixture.txt"
        self.file.write_text("synthetic\n")

    def tearDown(self):

        self.temp.cleanup()

    def test_sha256(self):

        self.assertEqual(
            sha256(self.file),
            hashlib.sha256(
                b"synthetic\n"
            ).hexdigest()
        )

    def test_valid_checksum(self):

        verify_file(
            self.file,
            sha256(self.file),
            {}
        )

    def test_changed_file_rejected(self):

        expected = sha256(self.file)

        self.file.write_text("changed")

        with self.assertRaises(IntegrityError):

            verify_file(
                self.file,
                expected,
                {}
            )

    def test_missing_file_rejected(self):

        with self.assertRaises(IntegrityError):

            verify_file(
                self.root / "missing",
                "0"*64,
                {}
            )

    def test_valid_relative_path(self):

        self.assertEqual(
            safe_path(self.root, "fixture.txt"),
            self.file
        )

    def test_parent_traversal_rejected(self):

        with self.assertRaises(IntegrityError):

            safe_path(self.root, "../outside")

    def test_absolute_path_rejected(self):

        with self.assertRaises(IntegrityError):

            safe_path(self.root, self.file)

    def test_symlink_escape_rejected(self):

        with tempfile.TemporaryDirectory() as outside:

            link = self.root / "external"

            link.symlink_to(outside)

            with self.assertRaises(IntegrityError):

                safe_path(self.root, "external")

    def test_weighted_score(self):

        self.assertAlmostEqual(
            weighted_score(
                {"a": ".4", "b": ".8"},
                {"a": .25, "b": .75}
            ),
            .7
        )

    def test_invalid_weights_rejected(self):

        with self.assertRaises(IntegrityError):

            weighted_score(
                {"a": ".5"},
                {"a": .8}
            )

    def test_invalid_dimension_rejected(self):

        with self.assertRaises(IntegrityError):

            weighted_score(
                {"a": "1.2"},
                {"a": 1.}
            )

    def test_nonfinite_rejected(self):

        with self.assertRaises(IntegrityError):

            number("nan")

    def test_boolean_parser(self):

        self.assertTrue(boolean("True"))
        self.assertFalse(boolean("False"))

        with self.assertRaises(IntegrityError):

            boolean("unknown")

    def test_competition_ranks(self):

        rows = [
            {
                "gene_id": gene,
                "annotation": "Synthetic",
                "direction": "positive",
                "score": score
            }
            for gene, score in [
                ("A", .8),
                ("B", .8),
                ("C", .6)
            ]
        ]

        ranks = rank_gene_records(
            rows,
            "score"
        )

        self.assertEqual(
            [ranks[g]["rank"] for g in ["A","B","C"]],
            [1,1,3]
        )

    def test_best_lineage_selection(self):

        rows = [
            {
                "gene_id": "A",
                "annotation": lineage,
                "direction": "positive",
                "score": score
            }
            for lineage, score in [
                ("Z", .4),
                ("B", .8),
                ("A", .8)
            ]
        ]

        rank = rank_gene_records(
            rows,
            "score"
        )

        self.assertEqual(
            rank["A"]["record_key"],
            ("A", "A", "positive")
        )

    def test_complete_synthetic_checkpoint(self):

        folder = (
            self.root / "scratch" / "synthetic"
        )

        folder.mkdir(parents=True)

        artifact = folder / "data.txt"

        artifact.write_text("synthetic fixture")

        manifest = folder / "validation.json"

        report = {
            "status": "synthetic_passed",
            "published_commit": "synthetic",
            "rows": 1,
            "output_checksums": {
                "data.txt": sha256(artifact)
            }
        }

        manifest.write_text(
            json.dumps(report)
        )

        contract = {
            "checkpoints": {
                "test": {
                    "relative_path":
                        "scratch/synthetic",
                    "manifest_sha256":
                        sha256(manifest),
                    "status":
                        "synthetic_passed",
                    "published_commit":
                        "synthetic",
                    "expected_metrics": {
                        "rows": 1
                    },
                    "protected_inventory_required":
                        False
                }
            }
        }

        result = verify_checkpoints(
            self.root,
            contract
        )

        self.assertEqual(
            result["checkpoints_verified"],
            1
        )

        artifact.write_text("corrupt fixture")

        with self.assertRaises(IntegrityError):

            verify_checkpoints(
                self.root,
                contract
            )


if __name__ == "__main__":
    unittest.main(verbosity=2)
