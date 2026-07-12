import httpx
import pytest
from katalistseek import http


@pytest.fixture(autouse=True)
def _reset_cache():
    http.disable_http_cache()
    yield
    http.disable_http_cache()


def _upstream(counter):
    def handler(request):
        counter["n"] += 1
        return httpx.Response(200, json={"ok": True, "url": str(request.url)})
    return httpx.MockTransport(handler)


def test_enabled_cache_serves_second_identical_call(tmp_path):
    calls = {"n": 0}
    http.enable_http_cache(tmp_path, upstream=_upstream(calls))
    a = http.get_json("https://example.org/x")
    b = http.get_json("https://example.org/x")
    assert a == b and calls["n"] == 1                        # second served from cache
    assert http.cache_status()["entries"] == 1


def test_clear_forces_refetch(tmp_path):
    calls = {"n": 0}
    http.enable_http_cache(tmp_path, upstream=_upstream(calls))
    http.get_json("https://example.org/x")
    assert http.clear_http_cache() == 1
    http.get_json("https://example.org/x")
    assert calls["n"] == 2                                   # refetched after clear


def test_ollama_calls_are_never_cached(tmp_path):
    calls = {"n": 0}
    http.enable_http_cache(tmp_path, upstream=_upstream(calls))
    http.post_json("http://localhost:11434/api/chat", {"a": 1})
    http.post_json("http://localhost:11434/api/chat", {"a": 1})
    assert calls["n"] == 2                                   # model calls stay live
    assert http.cache_status()["entries"] == 0


def test_default_off_leaves_no_shared_client():
    assert http._CACHE_CLIENT is None                        # disabled by the fixture
    assert http.cache_status() == {"entries": 0, "bytes": 0}


def test_shared_client_has_generous_timeout(tmp_path):
    # C1 regression: without an explicit timeout the shared client inherits httpx's 5s default,
    # which would strangle the 600s local-model call (Ollama routes through the shared client).
    http.enable_http_cache(tmp_path, upstream=httpx.MockTransport(lambda r: httpx.Response(200, json={})))
    assert http._CACHE_CLIENT.timeout.read >= 120       # generous, not httpx's stingy 5s


def test_per_call_timeout_survives_the_shared_client(tmp_path):
    # Each helper must pass its own per-call timeout on the request so per-endpoint bounds hold even
    # through the shared cached client (a hung GET still fails fast; a slow model POST still gets its
    # long bound). httpx records the effective timeout on request.extensions.
    seen = {}
    def handler(req):
        seen["timeout"] = req.extensions.get("timeout")
        return httpx.Response(200, json={"ok": True})
    http.enable_http_cache(tmp_path, upstream=httpx.MockTransport(handler))
    http.post_json("https://example.org/slow", {"a": 1}, timeout=120.0)
    assert seen["timeout"]["read"] == 120.0             # per-call bound, not the shared default
