import hashlib
import json
import sys
import threading
import unittest
import urllib.request
import urllib.error
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]

sys.path.insert(0, str(ROOT / "dashboard"))

from serve import ResearchHandler, allowed, inventory
from http.server import ThreadingHTTPServer

class DashboardTests(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.server = ThreadingHTTPServer(
            ("127.0.0.1", 0),
            ResearchHandler
        )
        cls.thread = threading.Thread(
            target=cls.server.serve_forever,
            daemon=True
        )
        cls.thread.start()
        cls.base = f"http://127.0.0.1:{cls.server.server_port}"

    @classmethod
    def tearDownClass(cls):
        cls.server.shutdown()
        cls.server.server_close()
        cls.thread.join()

    def test_inventory_counts(self):
        self.assertEqual(inventory["counts"]["modules"], 10)
        self.assertEqual(inventory["counts"]["figures"], 53)
        self.assertEqual(inventory["counts"]["tables"], 71)

    def test_source_hashes(self):
        records = [inventory["overview"]]

        for module in inventory["modules"]:
            records.extend(module["figures"])
            records.extend(module["tables"])

        for item in records:
            observed = hashlib.sha256(
                (ROOT / item["path"]).read_bytes()
            ).hexdigest()

            self.assertEqual(observed, item["sha256"], item["path"])

    def test_all_published_assets(self):
        for name in sorted(allowed):
            with urllib.request.urlopen(
                self.base + "/" + name,
                timeout=15
            ) as response:
                self.assertEqual(response.status, 200)
                self.assertEqual(
                    response.read(),
                    (ROOT / name).read_bytes()
                )

    def test_private_files_not_served(self):
        for name in [
            ".git/config",
            ".env",
            "credentials/",
            "scratch/",
            "data/raw/",
            "environments/r/renv/library/",
            "dashboard/../.git/config",
            "dashboard/%2e%2e/.git/config"
        ]:
            with self.assertRaises(urllib.error.HTTPError) as context:
                urllib.request.urlopen(self.base + "/" + name)

            self.assertEqual(context.exception.code, 404)

    def test_chart_values(self):
        import math

        for module in inventory["modules"]:
            for chart in module["charts"]:
                self.assertIn(chart["source"], allowed)
                self.assertTrue(chart["points"])

                for point in chart["points"]:
                    self.assertTrue(math.isfinite(point["value"]))

if __name__ == "__main__":
    unittest.main(verbosity=2)
