"""A tiny local web front-end, standard library only.

    python3 -m bgv_noise_repo.server          then open http://localhost:8000

The page web/index.html (the folder next to this package) does no computing of
its own: it sends every question to POST /api/estimate, so the numbers it shows
are always those of this Python package.

POST /api/estimate takes a JSON object

    input    a polynomial, a circuit, or a command SM(f) / BSGS(f)
    mode     "polynomial" or "circuit" (default); a command overrides it
    method   "sm", "bsgs" or "both" (default), for a polynomial
    n, t, sigma, hamming, D, alpha, margin    the scheme parameters

and answers {"ok": true, "result": ...} or {"ok": false, "error": "..."}.
"""

from __future__ import annotations

import json
import math
import os
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

from . import estimate_circuit, estimate_polynomial, parse_command
from .params import Params

WEB = Path(__file__).resolve().parent.parent / "web"

MIME = {"html": "text/html", "css": "text/css", "js": "text/javascript",
        "json": "application/json", "svg": "image/svg+xml", "png": "image/png",
        "txt": "text/plain", "md": "text/plain", "ico": "image/x-icon"}


def _flag(value, default: bool) -> bool:
    """A JSON boolean, but also the strings a form may send: "false" is false."""
    if value is None:
        return default
    if isinstance(value, str):
        return value.strip().lower() not in ("false", "0", "no", "off", "")
    return bool(value)


def _params(d: dict) -> Params:
    h = d.get("hamming")
    return Params(
        n=int(d.get("n", 8192)),
        t=int(d.get("t", 65537)),
        sigma=float(d.get("sigma", 3.19)),
        key="hamming" if h else "ternary",
        h=int(h) if h else None,
        D=float(d.get("D", 8.0)),
        alpha=float(d.get("alpha", 0.01)),
        margin=_flag(d.get("margin"), True),
    )


def estimate(req: dict) -> dict:
    """One question from the page, answered as the CLI would answer it."""
    p = _params(req)
    text = str(req.get("input", ""))
    cmd = parse_command(text)                    # SM(f) / BSGS(f), in either box
    if cmd:
        method, spec = cmd
        return estimate_polynomial(spec, p, method=method)
    if req.get("mode") == "polynomial":
        return estimate_polynomial(text, p, method=req.get("method", "both"))
    return estimate_circuit(text, p)


def _finite(x):
    """JSON has no infinity: a failure probability below the smallest double
    comes out as log2 = -inf, which the browser could not parse.  It becomes
    null, and the page says so in words."""
    if isinstance(x, float) and not math.isfinite(x):
        return None
    if isinstance(x, dict):
        return {k: _finite(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_finite(v) for v in x]
    return x


class Handler(BaseHTTPRequestHandler):
    def log_message(self, *args):          # keep the console quiet
        pass

    def do_GET(self):
        path = self.path.split("?", 1)[0].split("#", 1)[0].lstrip("/") or "index.html"
        f = (WEB / path).resolve()
        if f.is_dir():
            f = f / "index.html"
        if not f.is_file() or WEB not in f.parents:
            self.send_error(404, explain=f"no file {path} in {WEB}")
            return
        body = f.read_bytes()
        ctype = MIME.get(f.suffix.lstrip("."), "application/octet-stream")
        self.send_response(200)
        self.send_header("Content-Type", f"{ctype}; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")   # an edited page shows at once
        self.end_headers()
        self.wfile.write(body)

    def do_POST(self):
        if self.path != "/api/estimate":
            self.send_error(404)
            return
        length = int(self.headers.get("Content-Length", 0))
        try:
            req = json.loads(self.rfile.read(length) or b"{}")
            payload = {"ok": True, "result": estimate(req)}
        except Exception as exc:                 # every failure reaches the page as text
            payload = {"ok": False, "error": str(exc) or type(exc).__name__}
        body = json.dumps(_finite(payload), default=str, allow_nan=False).encode()
        self.send_response(200)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)


def main(port: int = 8000) -> None:
    ort = int(os.environ.get("PORT", port))
    server = ThreadingHTTPServer(("0.0.0.0", port), Handler)
    print(f"BGV noise estimator running on http://localhost:{port}  (ctrl-C to stop)")
    if not (WEB / "index.html").is_file():
        print(f"note: {WEB / 'index.html'} is missing, so only the API is available")
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nstopped")


if __name__ == "__main__":
    import sys
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 8000)
