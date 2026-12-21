"""A tiny local web interface (standard library only).

Run:  python -m mutsim web      -> opens http://127.0.0.1:8000 in the browser.
The server listens on this computer only (127.0.0.1).
"""

import difflib
import json
import tempfile
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

from . import experiments
from .distance import edit_distance
from .mutations import KINDS
from .sequence import read_fasta, validate_dna
from .simulator import MutationSimulator
from .translation import classify_effect, is_valid_cds

STATIC = Path(__file__).resolve().parent / "static"
DATA = Path(__file__).resolve().parent.parent / "data"
MAX_LENGTH = 3000        # keeps the page fast
MAX_MUTATIONS = 200
MAX_REPLICATES = 200
MAX_BODY = 200_000


def _to_int(value, name, low=0, high=None):
    if isinstance(value, bool):
        raise ValueError(f"{name} must be a number.")
    if isinstance(value, str):
        value = value.strip()
        if value == "":
            value = 0
    try:
        number = int(value)
    except (TypeError, ValueError):
        raise ValueError(f"{name} must be a whole number.") from None
    if number < low or (high is not None and number > high):
        raise ValueError(f"{name} must be between {low} and {high}.")
    return number


def run_mutation(payload):
    """Run one simulation from a JSON-like dictionary and describe the result."""
    if not isinstance(payload, dict):
        raise ValueError("Request must be a JSON object.")
    sequence = validate_dna(payload.get("sequence", ""))
    if len(sequence) > MAX_LENGTH:
        raise ValueError(f"Sequence is too long for the web page (max {MAX_LENGTH}).")
    seed = _to_int(payload.get("seed", 42), "seed", low=0, high=2**31)

    simulator = MutationSimulator(sequence, seed=seed)
    if payload.get("mode") == "random":
        number = _to_int(payload.get("n_random", 5), "n_random", high=MAX_MUTATIONS)
        result = simulator.simulate(n_random=number)
    else:
        raw = payload.get("counts") or {}
        counts = {kind: _to_int(raw.get(kind, 0), kind, high=MAX_MUTATIONS) for kind in KINDS}
        if sum(counts.values()) > MAX_MUTATIONS:
            raise ValueError(f"At most {MAX_MUTATIONS} mutations in total.")
        result = simulator.simulate(counts=counts)

    matcher = difflib.SequenceMatcher(None, result.original, result.mutated, autojunk=False)
    ok, reason = is_valid_cds(result.original)
    data = {
        "original": result.original,
        "mutated": result.mutated,
        "seed": seed,
        "net_length_change": result.net_length_change,
        "edit_distance": edit_distance(result.original, result.mutated),
        "events": result.log_rows(),
        "diff": [list(op) for op in matcher.get_opcodes()],   # for colouring only
        "coding": ok,
        "reason": reason,
    }
    if ok:
        data["effect"] = classify_effect(result.original, result.mutated).to_dict()
    return data


def run_experiments(payload):
    if not isinstance(payload, dict):
        raise ValueError("Request must be a JSON object.")
    replicates = _to_int(payload.get("replicates", 30), "replicates", low=1, high=MAX_REPLICATES)
    seed = _to_int(payload.get("seed", 42), "seed", high=2**31)
    with tempfile.TemporaryDirectory() as tmp:
        text = experiments.run_all(tmp, replicates=replicates, seed=seed)
    return {"summary": text}


def samples():
    coding = dict(read_fasta(DATA / "coding.fasta"))
    noncoding = dict(read_fasta(DATA / "noncoding.fasta"))
    return {
        "gene_demo": coding["gene_demo"],
        "gene_300": coding["gene_300"],
        "noncoding_300": noncoding["noncoding_300"],
    }


class Handler(BaseHTTPRequestHandler):
    def _send(self, code, body, content_type):
        self.send_response(code)
        self.send_header("Content-Type", content_type)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def _json(self, code, data):
        self._send(code, json.dumps(data).encode("utf-8"), "application/json; charset=utf-8")

    def do_GET(self):
        if self.path in ("/", "/index.html"):
            page = (STATIC / "index.html").read_bytes()
            self._send(200, page, "text/html; charset=utf-8")
        elif self.path == "/api/samples":
            self._json(200, samples())
        else:
            self._json(404, {"error": "Not found"})

    def do_POST(self):
        routes = {"/api/mutate": run_mutation, "/api/experiments": run_experiments}
        handler = routes.get(self.path)
        if handler is None:
            self._json(404, {"error": "Not found"})
            return
        try:
            length = int(self.headers.get("Content-Length", 0))
        except ValueError:
            length = 0
        if length > MAX_BODY:
            self._json(413, {"error": "Request too large."})
            return
        try:
            payload = json.loads(self.rfile.read(length) or b"{}")
            self._json(200, handler(payload))
        except (ValueError, TypeError, RuntimeError) as err:
            self._json(400, {"error": str(err)})

    def log_message(self, *args):
        pass  # keep the terminal quiet


def serve(port=8000, open_browser=True):
    server = ThreadingHTTPServer(("127.0.0.1", port), Handler)
    url = f"http://127.0.0.1:{port}"
    print(f"Mutation Simulator is running at {url}")
    print("Press Ctrl+C in this window to stop it.")
    if open_browser:
        webbrowser.open(url)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nStopped.")
    finally:
        server.server_close()
