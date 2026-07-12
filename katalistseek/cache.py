"""Persistent HTTP-response cache for immutable external API fetches (PubChem, COCONUT, Rhea,
UniProt, AlphaFold). An httpx transport: serve a matching prior response from disk, else fetch
live and record it. Stateful/model endpoints are excluded (see _NEVER_CACHE). Mirrors the
record/replay approach of benchmark/cassette.py but as an app-level, directory-backed cache.
THE ONE RULE: a cached entry is a verbatim recording of a real call — never hand-edited to
insert an id. (Provenance.retrieved_at on a replayed response reflects replay time, not the
original fetch; the identifier/url/source are faithful.)"""
from __future__ import annotations
import base64
import hashlib
import json
from pathlib import Path
import httpx

# URL substrings whose requests are NEVER cached (always live):
#  - /api/chat, :11434     -> local Ollama model calls must stay fresh (model.py routes them here)
#  - /Tools/services/rest/ -> EBI async job dispatcher (BLAST + Clustal Omega): stateful submit/poll
#  - ftp.expasy.org/databases/rhea -> the large Rhea bulk file, fetched only on index (re)build
_NEVER_CACHE = ("/api/chat", ":11434", "/Tools/services/rest/", "ftp.expasy.org/databases/rhea")

_DROP_HEADERS = {"content-encoding", "content-length", "transfer-encoding"}


def _excluded(url: str) -> bool:
    return any(s in url for s in _NEVER_CACHE)


def _key(method: str, url: str, content: bytes) -> str:
    """Stable cache key: method + url + body hash, so distinct POST bodies to the same URL don't
    collide (mirrors benchmark/cassette.py's keying)."""
    h = hashlib.sha256(content or b"").hexdigest()[:16]
    return hashlib.sha256(f"{method} {url} {h}".encode()).hexdigest()


def _clean_headers(items) -> list[list[str]]:
    return [[k, v] for k, v in items if k.lower() not in _DROP_HEADERS]


def _read_entry(path: Path, request: httpx.Request):
    """Reconstruct a stored httpx.Response, or None if absent/corrupt (-> treat as a miss; a bad
    cache file must never crash the request)."""
    try:
        entry = json.loads(path.read_text(encoding="utf-8"))
        content = base64.b64decode(entry["content_b64"])
        headers = [(k, v) for k, v in (entry.get("headers") or [])]
        return httpx.Response(entry["status"], headers=headers, content=content, request=request)
    except Exception:
        return None


def _write_entry(path: Path, request: httpx.Request, response: httpx.Response, body: bytes) -> None:
    """Best-effort write of one entry; a filesystem failure degrades to no-cache, never raises."""
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        entry = {"method": request.method, "url": str(request.url), "status": response.status_code,
                 "headers": _clean_headers(response.headers.items()),
                 "content_b64": base64.b64encode(body).decode("ascii")}
        path.write_text(json.dumps(entry), encoding="utf-8")
    except Exception:
        pass


class CachingTransport(httpx.BaseTransport):
    """Serve-on-hit / record-on-miss httpx transport. Excluded URLs and >=400 responses pass
    through live and are never stored."""

    def __init__(self, cache_dir, *, upstream: httpx.BaseTransport | None = None):
        self.cache_dir = Path(cache_dir)
        self.upstream = upstream or httpx.HTTPTransport()

    def handle_request(self, request: httpx.Request) -> httpx.Response:
        url = str(request.url)
        if _excluded(url):
            return self.upstream.handle_request(request)
        path = self.cache_dir / f"{_key(request.method, url, request.content)}.json"
        if path.exists():
            hit = _read_entry(path, request)
            if hit is not None:
                return hit
        resp = self.upstream.handle_request(request)
        body = resp.read()
        if resp.status_code < 400:
            _write_entry(path, request, resp, body)
        return httpx.Response(resp.status_code, headers=_clean_headers(resp.headers.items()),
                              content=body, request=request)


def clear_dir(cache_dir) -> int:
    """Delete every cache entry file under cache_dir; return the count removed. Safe if absent."""
    n = 0
    for f in Path(cache_dir).glob("*.json"):
        try:
            f.unlink(); n += 1
        except OSError:
            pass
    return n


def cache_stats(cache_dir) -> dict:
    """{'entries', 'bytes'} for the cache dir (0/0 if absent)."""
    d = Path(cache_dir)
    files = list(d.glob("*.json")) if d.exists() else []
    return {"entries": len(files), "bytes": sum(f.stat().st_size for f in files)}
