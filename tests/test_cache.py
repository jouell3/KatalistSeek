import base64
import json
import httpx
from katalistseek import cache


def _upstream(counter, status=200, body=None):
    def handler(request):
        counter["n"] += 1
        return httpx.Response(status, json=(body if body is not None else {"hello": "world"}))
    return httpx.MockTransport(handler)


def test_records_on_miss_then_serves_on_hit(tmp_path):
    calls = {"n": 0}
    t = cache.CachingTransport(tmp_path, upstream=_upstream(calls))
    client = httpx.Client(transport=t)
    r1 = client.get("https://example.org/data")
    r2 = client.get("https://example.org/data")
    assert r1.json() == {"hello": "world"} and r2.json() == {"hello": "world"}
    assert calls["n"] == 1                                   # second served from disk
    assert cache.cache_stats(tmp_path)["entries"] == 1


def test_errors_are_not_cached(tmp_path):
    calls = {"n": 0}
    t = cache.CachingTransport(tmp_path, upstream=_upstream(calls, status=503))
    client = httpx.Client(transport=t)
    client.get("https://example.org/boom")
    client.get("https://example.org/boom")
    assert calls["n"] == 2                                   # >=400 never stored -> always live
    assert cache.cache_stats(tmp_path)["entries"] == 0


def test_excluded_urls_always_live(tmp_path):
    calls = {"n": 0}
    t = cache.CachingTransport(tmp_path, upstream=_upstream(calls))
    client = httpx.Client(transport=t)
    for url in ("http://localhost:11434/api/chat",
                "https://www.ebi.ac.uk/Tools/services/rest/ncbiblast/status/x",
                "https://ftp.expasy.org/databases/rhea/tsv/rhea-chebi-smiles.tsv"):
        client.get(url); client.get(url)
    assert calls["n"] == 6                                   # 3 urls x 2 calls, never cached
    assert cache.cache_stats(tmp_path)["entries"] == 0


def test_distinct_post_bodies_get_distinct_entries(tmp_path):
    calls = {"n": 0}
    t = cache.CachingTransport(tmp_path, upstream=_upstream(calls))
    client = httpx.Client(transport=t)
    client.post("https://example.org/q", json={"a": 1})
    client.post("https://example.org/q", json={"a": 2})
    assert cache.cache_stats(tmp_path)["entries"] == 2       # body is part of the key


def test_corrupt_entry_is_treated_as_miss(tmp_path):
    calls = {"n": 0}
    t = cache.CachingTransport(tmp_path, upstream=_upstream(calls))
    client = httpx.Client(transport=t)
    client.get("https://example.org/data")                  # writes one entry
    entry = next(tmp_path.glob("*.json"))
    entry.write_text("{ not json", encoding="utf-8")        # corrupt it
    r = client.get("https://example.org/data")
    assert r.json() == {"hello": "world"} and calls["n"] == 2   # re-fetched, no crash


def test_clear_dir_removes_entries(tmp_path):
    calls = {"n": 0}
    t = cache.CachingTransport(tmp_path, upstream=_upstream(calls))
    client = httpx.Client(transport=t)
    client.get("https://example.org/a"); client.get("https://example.org/b")
    assert cache.clear_dir(tmp_path) == 2
    assert cache.cache_stats(tmp_path)["entries"] == 0
    assert cache.clear_dir(tmp_path / "nope") == 0          # absent dir is safe
