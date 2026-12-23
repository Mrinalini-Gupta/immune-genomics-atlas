import csv
import hashlib
import json
import re
import subprocess
import sys
import unittest

from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
NOTEBOOKS = ROOT / "notebooks"

class ScientificNotebookTests(unittest.TestCase):

    def test_notebook_count(self):
        files = sorted(NOTEBOOKS.glob("*.ipynb"))
        self.assertEqual(len(files), 10)

    def test_notebook_structure(self):
        for path in NOTEBOOKS.glob("*.ipynb"):
            notebook = json.loads(path.read_text())

            self.assertEqual(notebook["nbformat"], 4)
            self.assertEqual(notebook["nbformat_minor"], 5)

            ids = [c["id"] for c in notebook["cells"]]

            self.assertEqual(len(ids), len(set(ids)))

            for cell in notebook["cells"]:
                if cell["cell_type"] == "code":
                    self.assertIsInstance(
                        cell["execution_count"], int
                    )

                    compile(
                        cell["source"], path.name, "exec"
                    )

                    for output in cell["outputs"]:
                        self.assertNotEqual(
                            output["output_type"], "error"
                        )

    def test_documentation_links(self):
        for path in NOTEBOOKS.glob("*.ipynb"):
            notebook = json.loads(path.read_text())

            for cell in notebook["cells"]:
                if cell["cell_type"] != "markdown":
                    continue

                links = re.findall(
                    r"\[[^\]]+\]\(([^)]+)\)",
                    cell["source"]
                )

                for link in links:
                    if link.startswith("../"):
                        self.assertTrue(
                            (path.parent / link).is_file(),
                            (path.name, link)
                        )

    def test_manifest(self):
        with (
            NOTEBOOKS / "execution_manifest.tsv"
        ).open(newline="") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))

        self.assertEqual(len(rows), 10)

        for row in rows:
            path = NOTEBOOKS / row["notebook"]

            self.assertEqual(
                hashlib.sha256(path.read_bytes()).hexdigest(),
                row["sha256"]
            )

            self.assertEqual(
                row["code_cells"],
                row["executed_cells"]
            )

    def test_deterministic_reexecution(self):
        subprocess.run(
            [
                sys.executable,
                "notebooks/build_notebooks.py",
                "--check"
            ],
            cwd=ROOT,
            check=True,
            capture_output=True
        )

if __name__ == "__main__":
    unittest.main(verbosity=2)
