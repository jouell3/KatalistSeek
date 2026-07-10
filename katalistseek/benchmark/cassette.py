"""Record/replay httpx transport for the discovery pipeline's DB fetches. The cassette is a
RECORDING of real calls (each carrying its provenance) — never hand-edited to insert an id."""
from __future__ import annotations
import base64, hashlib, json, os
import httpx

_DROP_HEADERS = {"content-encoding", "content-length", "transfer-encoding"}


class CassetteMiss(RuntimeError):
    """No recorded response for a request during replay."""


def _key(method: str, url: str, content: bytes) -> str:
    # Identical (method, url, body) collapse to one entry (last write wins). Fine for the
    # idempotent GET/POST DB lookups here; a future author recording a STATEFUL endpoint
    # (paged/counter responses to the same request) would need an ordinal in the key.
    h = hashlib.sha256(content or b"").hexdigest()[:16]
    return f"{method} {url} {h}"


def _response(entry: dict, request: httpx.Request) -> httpx.Response:
    content = base64.b64decode(entry["content_b64"])
    headers = [(k, v) for k, v in (entry.get("headers") or []) if k.lower() not in _DROP_HEADERS]
    return httpx.Response(entry["status"], headers=headers, content=content, request=request)


class Cassette:
    def __init__(self, path: str):
        self.path = path
        self.entries: dict[str, dict] = {}

    @classmethod
    def load(cls, path: str) -> "Cassette":
        c = cls(path)
        if os.path.exists(path):
            for e in json.load(open(path, encoding="utf-8")):
                c.entries[e["key"]] = e
        return c

    def save(self) -> None:
        os.makedirs(os.path.dirname(self.path) or ".", exist_ok=True)
        rows = [self.entries[k] for k in sorted(self.entries)]   # sorted -> stable diffs
        with open(self.path, "w", encoding="utf-8") as fh:
            json.dump(rows, fh, indent=2, sort_keys=True)


class _RecordTransport(httpx.BaseTransport):
    def __init__(self, cassette: Cassette):
        self.cassette = cassette
        self.upstream = httpx.HTTPTransport()

    def handle_request(self, request: httpx.Request) -> httpx.Response:
        key = _key(request.method, str(request.url), request.content)
        if key in self.cassette.entries:
            return _response(self.cassette.entries[key], request)
        resp = self.upstream.handle_request(request)
        body = resp.read()
        if resp.status_code < 400:               # never cache a transient error — it would replay
            self.cassette.entries[key] = {       # forever and poison the corpus. Let errors pass
                "key": key, "method": request.method, "url": str(request.url),   # through live so a
                "status": resp.status_code,                                       # retry re-hits them.
                "headers": [[k, v] for k, v in resp.headers.items() if k.lower() not in _DROP_HEADERS],
                "content_b64": base64.b64encode(body).decode("ascii")}
        return httpx.Response(resp.status_code,
                              headers=[(k, v) for k, v in resp.headers.items()
                                       if k.lower() not in _DROP_HEADERS],
                              content=body, request=request)


class _ReplayTransport(httpx.BaseTransport):
    def __init__(self, cassette: Cassette):
        self.cassette = cassette
        self.upstream = None   # never used on replay; kept for test monkeypatch symmetry

    def handle_request(self, request: httpx.Request) -> httpx.Response:
        key = _key(request.method, str(request.url), request.content)
        entry = self.cassette.entries.get(key)
        if entry is None:
            raise CassetteMiss(f"no recorded response for {key}")
        return _response(entry, request)


def build_client(path: str, *, mode: str):
    """Return (httpx.Client, Cassette). mode='record' delegates misses to the network and stores
    them (call cassette.save() after); mode='replay' serves only from disk and raises CassetteMiss
    on an unrecorded request; mode='replay_or_fetch' serves cached hits from disk and, on a miss,
    fetches live from the network and records it (purely additive — never overwrites an existing
    cached entry) instead of raising. Used by the --scorecard CLI so a non-deterministic LLM band
    fetching an un-recorded DB call (e.g. a pocket) self-heals the cassette instead of aborting the
    whole run; the strict offline regression (tests/corpus/test_corpus_regression.py) must keep
    using 'replay' so drift/misses still hard-fail there."""
    cas = Cassette.load(path)
    transport = _RecordTransport(cas) if mode in ("record", "replay_or_fetch") else _ReplayTransport(cas)
    client = httpx.Client(transport=transport, follow_redirects=True, timeout=60.0)
    return client, cas
