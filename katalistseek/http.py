"""Shared HTTP helper. One place for tests to inject a transport via `client`."""
from __future__ import annotations
import time
import httpx
from pathlib import Path
from .cache import CachingTransport, clear_dir, cache_stats

_RETRY_BACKOFF = 1.0   # seconds between retry attempts after a timeout

# Identify the tool + a contact on every outbound request. PubChem's WAF (and EBI etiquette) throttle
# or 503 unidentified library user-agents (httpx's default is "python-httpx/x"), especially from
# datacenter IPs — which broke name->SMILES resolution once deployed to Cloud Run. A descriptive UA
# is the documented courtesy for these free services.  Override the contact via KATALISTSEEK_EMAIL.
import os as _os
_CONTACT = _os.environ.get("KATALISTSEEK_EMAIL", "katalistseek@example.com")
_DEFAULT_HEADERS = {"User-Agent": f"KatalistSeek/1.0 (+https://katalistseek.web.app; mailto:{_CONTACT})"}


def _retrying(retries, send):
    """Call send(); on an httpx TIMEOUT (a slow/unresponsive server), retry up to `retries` more
    times with a short backoff. Non-timeout errors (HTTP status, other transport failures) are NOT
    retried — they are not transient slowness. Used to harden flaky external DB reads (e.g. Rhea)."""
    for attempt in range(retries + 1):
        try:
            return send()
        except httpx.TimeoutException:
            if attempt >= retries:
                raise
            time.sleep(_RETRY_BACKOFF)

# <repo>/data/http_cache  (this file is katalistseek/http.py -> parents[1] is the repo root)
DEFAULT_CACHE_DIR = Path(__file__).resolve().parents[1] / "data" / "http_cache"

_CACHE_CLIENT: httpx.Client | None = None   # shared, cached default client when caching is ON
_CACHE_DIR: Path | None = None
# Generous default ceiling for the SHARED cached client, matching the longest per-call bound (the
# local Ollama model call, which routes through this client with client=None). It is only a safety
# net: each helper below passes its own per-call `timeout` on the request itself, so per-endpoint
# bounds are preserved whether the cache is on or off. Without a generous default, the shared client
# would inherit httpx's stingy 5s default and silently strangle model generation + large downloads.
_SHARED_TIMEOUT = 600.0


def enable_http_cache(cache_dir=DEFAULT_CACHE_DIR, *, upstream=None) -> None:
    """Turn on the persistent HTTP cache: subsequent client=None fetches route through a shared
    cached client. `upstream` is for tests (a MockTransport).

    IDEMPOTENT: the app calls this from app.py, which Streamlit re-executes on EVERY rerun. Rebuilding
    (close + new) the shared client each time would close it out from under an in-flight background
    worker mid-request (e.g. a Clustal Omega MSA / BLAST poll that spans many reruns) -> "Cannot send
    a request, as the client has been closed." So when already enabled for the same dir, keep the
    live client. Tests pass `upstream` and always rebuild (they disable_http_cache between)."""
    global _CACHE_CLIENT, _CACHE_DIR
    cache_dir = Path(cache_dir)
    if _CACHE_CLIENT is not None and _CACHE_DIR == cache_dir and upstream is None:
        return   # already enabled for this dir -> keep the live client (background workers use it)
    if _CACHE_CLIENT is not None:
        _CACHE_CLIENT.close()
    _CACHE_DIR = cache_dir
    _CACHE_CLIENT = httpx.Client(transport=CachingTransport(_CACHE_DIR, upstream=upstream),
                                 timeout=_SHARED_TIMEOUT, follow_redirects=True, headers=_DEFAULT_HEADERS)


def disable_http_cache() -> None:
    """Turn the cache off (revert to ephemeral per-call clients). Used by tests."""
    global _CACHE_CLIENT, _CACHE_DIR
    if _CACHE_CLIENT is not None:
        _CACHE_CLIENT.close()
    _CACHE_CLIENT = None
    _CACHE_DIR = None


def clear_http_cache() -> int:
    """Delete all cache entries; return the count removed."""
    return clear_dir(_CACHE_DIR) if _CACHE_DIR is not None else 0


def cache_status() -> dict:
    """{'entries', 'bytes'} for the active cache (0/0 when disabled)."""
    return cache_stats(_CACHE_DIR) if _CACHE_DIR is not None else {"entries": 0, "bytes": 0}


def get_json(url: str, params: dict | None = None,
             timeout: float = 10.0, client: httpx.Client | None = None, retries: int = 0) -> dict:
    owns = client is None and _CACHE_CLIENT is None
    client = client or _CACHE_CLIENT or httpx.Client(timeout=timeout, follow_redirects=True, headers=_DEFAULT_HEADERS)

    def _send():
        resp = client.get(url, params=params, timeout=timeout)
        resp.raise_for_status()
        return resp.json()
    try:
        return _retrying(retries, _send)
    finally:
        if owns:
            client.close()


def get(url: str, params: dict | None = None,
        timeout: float = 10.0, client: httpx.Client | None = None, retries: int = 0) -> httpx.Response:
    """Like get_json, but returns the raw httpx.Response so callers can inspect status_code.
    Needed for endpoints that signal 'nothing here' with 204 No Content (empty body), which
    get_json cannot parse. Routes through the shared cached client when one is enabled."""
    owns = client is None and _CACHE_CLIENT is None
    client = client or _CACHE_CLIENT or httpx.Client(timeout=timeout, follow_redirects=True, headers=_DEFAULT_HEADERS)

    def _send():
        resp = client.get(url, params=params, timeout=timeout)
        resp.raise_for_status()   # 204 is a success status -> not raised
        return resp
    try:
        return _retrying(retries, _send)
    finally:
        if owns:
            client.close()


def post_json(url: str, json_body: dict,
              timeout: float = 120.0, client: httpx.Client | None = None, retries: int = 0) -> dict:
    owns = client is None and _CACHE_CLIENT is None
    client = client or _CACHE_CLIENT or httpx.Client(timeout=timeout, follow_redirects=True, headers=_DEFAULT_HEADERS)

    def _send():
        resp = client.post(url, json=json_body, timeout=timeout)
        resp.raise_for_status()
        return resp.json()
    try:
        return _retrying(retries, _send)
    finally:
        if owns:
            client.close()


def get_text(url: str, params: dict | None = None,
             timeout: float = 30.0, client: httpx.Client | None = None, retries: int = 0) -> str:
    owns = client is None and _CACHE_CLIENT is None
    client = client or _CACHE_CLIENT or httpx.Client(timeout=timeout, follow_redirects=True, headers=_DEFAULT_HEADERS)

    def _send():
        resp = client.get(url, params=params, timeout=timeout)
        resp.raise_for_status()
        return resp.text
    try:
        return _retrying(retries, _send)
    finally:
        if owns:
            client.close()


def post_form(url: str, data: dict,
              timeout: float = 30.0, client: httpx.Client | None = None) -> str:
    owns = client is None and _CACHE_CLIENT is None
    client = client or _CACHE_CLIENT or httpx.Client(timeout=timeout, follow_redirects=True, headers=_DEFAULT_HEADERS)
    try:
        resp = client.post(url, data=data, timeout=timeout)  # httpx form-encodes a dict passed as data=
        resp.raise_for_status()
        return resp.text
    finally:
        if owns:
            client.close()
