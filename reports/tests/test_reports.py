import hashlib
import json
import re
import subprocess
import sys
import unittest

from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
REPORTS = ROOT / "reports"

class ReportTests(unittest.TestCase):

    def test_report_count(self):

        reports = list(
            REPORTS.glob("[0-9][0-9]_*.md")
        )

        self.assertEqual(len(reports), 8)

    def test_manifest(self):

        manifest = json.loads(
            (REPORTS / "report_manifest.json").read_text()
        )

        self.assertEqual(len(manifest), 8)

        for item in manifest:

            path = REPORTS / item["report"]

            self.assertEqual(
                hashlib.sha256(
                    path.read_bytes()
                ).hexdigest(),
                item["sha256"]
            )

            self.assertGreater(item["words"], 300)

    def test_local_links(self):

        tracked = set(
            subprocess.check_output(
                ["git", "ls-files", "-z"],
                cwd=ROOT
            ).decode().split("\0")
        )

        for report in REPORTS.glob("*.md"):

            text = report.read_text()

            text = re.sub(
                r"```[^\n]*\n.*?```",
                "",
                text,
                flags=re.S
            )

            links = re.findall(
                r"\[[^\]]+\]\(([^)]+)\)",
                text
            )

            for link in links:

                if link.startswith((
                    "https://",
                    "http://",
                    "#"
                )):
                    continue

                path = (
                    report.parent / link.split("#")[0]
                ).resolve()

                self.assertTrue(
                    path.is_file(),
                    (report.name, link)
                )

                relative = path.relative_to(
                    ROOT
                ).as_posix()

                if relative.startswith("results/"):

                    self.assertIn(relative, tracked)

    def test_png_only_figures(self):

        total = 0

        for report in REPORTS.glob("*.md"):

            images = re.findall(
                r"!\[[^\]]*\]\(([^)]+)\)",
                report.read_text()
            )

            for image in images:

                self.assertTrue(
                    image.endswith(".png")
                )

                path = (
                    report.parent / image
                ).resolve()

                self.assertEqual(
                    path.read_bytes()[:8],
                    b"\x89PNG\r\n\x1a\n"
                )

                total += 1

        self.assertGreater(total, 15)

    def test_no_placeholder_reports(self):

        for report in REPORTS.glob("*.md"):

            text = report.read_text()

            self.assertNotIn(
                "Architecture established. Implementation pending.",
                text
            )

    def test_deterministic_generation(self):

        subprocess.run(
            [
                sys.executable,
                "reports/build_reports.py",
                "--check"
            ],
            cwd=ROOT,
            check=True,
            capture_output=True
        )

if __name__ == "__main__":
    unittest.main(verbosity=2)
