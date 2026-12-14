"""Serve the talk with caching off, so a rebuilt figure shows on a plain reload.

    python3 talk/serve.py            # http://127.0.0.1:8000
    python3 talk/serve.py 8080
"""
import functools
import http.server
import sys
from pathlib import Path


class NoCache(http.server.SimpleHTTPRequestHandler):
    def end_headers(self):
        self.send_header("Cache-Control", "no-store, max-age=0")
        super().end_headers()


port = int(sys.argv[1]) if len(sys.argv) > 1 else 8000
handler = functools.partial(NoCache, directory=str(Path(__file__).resolve().parent))
print(f"http://127.0.0.1:{port}  (no-cache)")
http.server.ThreadingHTTPServer(("127.0.0.1", port), handler).serve_forever()
