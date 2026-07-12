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
