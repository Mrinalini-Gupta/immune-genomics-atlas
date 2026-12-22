import hashlib
import importlib.util
import tempfile
import unittest

from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]

SOURCE = (
    ROOT /
    "src/python/singlecell/real_synovial/verify_checkpoint.py"
)

spec = importlib.util.spec_from_file_location(
    "verify_checkpoint",
    SOURCE
)

module = importlib.util.module_from_spec(spec)

spec.loader.exec_module(module)


class CheckpointVerifierTests(unittest.TestCase):

    def setUp(self):

        self.temp = tempfile.TemporaryDirectory()

        self.root = Path(self.temp.name)

        self.file = self.root / "synthetic.txt"

        self.file.write_bytes(b"synthetic test\n")

        self.digest = hashlib.sha256(
            self.file.read_bytes()
        ).hexdigest()

    def tearDown(self):

        self.temp.cleanup()

    def test_exact_checksum(self):

        self.assertEqual(
            module.sha256(self.file),
            self.digest
        )

    def test_valid_file(self):

        module.verify_file(
            self.file,
            self.digest,
            {}
        )

    def test_changed_file_rejected(self):

        self.file.write_bytes(b"changed\n")

        with self.assertRaises(RuntimeError):

            module.verify_file(
                self.file,
                self.digest,
                {}
            )

    def test_missing_file_rejected(self):

        with self.assertRaises(RuntimeError):

            module.verify_file(
                self.root / "missing.txt",
                self.digest,
                {}
            )

    def test_relative_path(self):

        self.assertEqual(
            module.safe_path(
                self.root, "synthetic.txt"
            ),
            self.file.resolve()
        )

    def test_parent_traversal_rejected(self):

        with self.assertRaises(RuntimeError):

            module.safe_path(
                self.root, "../outside.txt"
            )

    def test_absolute_path_rejected(self):

        with self.assertRaises(RuntimeError):

            module.safe_path(
                self.root,
                self.file.resolve()
            )

    def test_symlink_escape_rejected(self):

        with tempfile.TemporaryDirectory() as outside:

            path = Path(outside) / "external.txt"

            path.write_text("synthetic external file")

            link = self.root / "external_link"

            link.symlink_to(path)

            with self.assertRaises(RuntimeError):

                module.safe_path(
                    self.root, link.name
                )

    def test_manifest_output_verification(self):

        module.verify_outputs(
            self.root,
            {
                "output_checksums": {
                    "synthetic.txt": self.digest
                }
            },
            {}
        )

    def test_manifest_corruption_rejected(self):

        with self.assertRaises(RuntimeError):

            module.verify_outputs(
                self.root,
                {
                    "output_checksums": {
                        "synthetic.txt": "0" * 64
                    }
                },
                {}
            )


if __name__ == "__main__":

    unittest.main(verbosity=2)
