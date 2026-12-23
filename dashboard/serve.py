"""Serve only published dashboard assets and approved research files."""

import argparse
import json
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import unquote, urlsplit

ROOT = Path(__file__).resolve().parents[1]

inventory = json.loads(
    (ROOT / "dashboard/assets/inventory.json").read_text()
)

allowed = {
    "dashboard/index.html",
    "dashboard/assets/styles.css",
    "dashboard/assets/app.js",
    "dashboard/assets/inventory.json",
    inventory["overview"]["path"],
    *inventory["documentation"]
}

for module in inventory["modules"]:
    allowed.add(module["documentation"])
    allowed.update(x["path"] for x in module["figures"])
    allowed.update(x["path"] for x in module["tables"])

class ResearchHandler(SimpleHTTPRequestHandler):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, directory=str(ROOT), **kwargs)

    def send_head(self):
        name = unquote(urlsplit(self.path).path).lstrip("/")

        if name in {"", "dashboard", "dashboard/"}:
            self.send_response(302)
            self.send_header("Location", "/dashboard/index.html")
            self.end_headers()
            return None

        if name not in allowed:
            self.send_error(404)
            return None

        path = ROOT / name

        if path.resolve() != path.absolute() or not path.is_file():
            self.send_error(404)
            return None

        return super().send_head()

    def end_headers(self):
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header(
            "Content-Security-Policy",
            "default-src 'self'; style-src 'self' 'unsafe-inline'; "
            "object-src 'none'; base-uri 'none'; frame-ancestors 'none'"
        )
        super().end_headers()

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--port", type=int, default=8765)
    args = parser.parse_args()

    server = ThreadingHTTPServer(
        ("127.0.0.1", args.port),
        ResearchHandler
    )

    print(
        f"Dashboard: http://127.0.0.1:{args.port}/dashboard/",
        flush=True
    )

    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        server.server_close()

if __name__ == "__main__":
    main()
