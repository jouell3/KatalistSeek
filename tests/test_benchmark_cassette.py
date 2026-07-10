import json
import httpx
import pytest
from katalistseek.benchmark import cassette as C


def _fake_upstream(handler):
    # an httpx transport whose handle_request delegates to a MockTransport handler
    return httpx.MockTransport(handler)


def test_record_then_replay_roundtrip(tmp_path, monkeypatch):
    calls = {"n": 0}
    def handler(request):
        calls["n"] += 1
        return httpx.Response(200, json={"echo": str(request.url), "hit": calls["n"]})
    path = str(tmp_path / "card.cassette.json")

    # record: transport delegates to the fake upstream and writes the cassette
    client, cas = C.build_client(path, mode="record")
    monkeypatch.setattr(client._transport, "upstream", _fake_upstream(handler))
    r1 = client.get("https://example.org/a")
    assert r1.json()["echo"] == "https://example.org/a"
    cas.save()
    assert calls["n"] == 1
    assert json.load(open(path))                      # cassette non-empty

    # replay: no upstream, served from disk, upstream never called again
    client2, _ = C.build_client(path, mode="replay")
    r2 = client2.get("https://example.org/a")
    assert r2.json()["echo"] == "https://example.org/a"
    assert calls["n"] == 1                             # upstream not hit on replay


def test_replay_miss_raises(tmp_path):
    path = str(tmp_path / "empty.cassette.json")
    client, _ = C.build_client(path, mode="replay")
    with pytest.raises(C.CassetteMiss):
        client.get("https://example.org/never-recorded")


def test_key_includes_post_body(tmp_path, monkeypatch):
    def handler(request):
        body = json.loads(request.content or b"{}")
        return httpx.Response(200, json={"got": body.get("q")})
    path = str(tmp_path / "post.cassette.json")
    client, cas = C.build_client(path, mode="record")
    monkeypatch.setattr(client._transport, "upstream", _fake_upstream(handler))
    client.post("https://example.org/search", json={"q": "alpha"})
    client.post("https://example.org/search", json={"q": "beta"})
    cas.save()
    entries = json.load(open(path))
    assert len(entries) == 2                            # different bodies -> different keys


def test_error_response_not_recorded(tmp_path, monkeypatch):
    # a transient upstream error (500) must NOT be cached — else replay would serve it forever.
    def handler(request):
        return httpx.Response(500, json={"err": "boom"})
    path = str(tmp_path / "err.cassette.json")
    client, cas = C.build_client(path, mode="record")
    monkeypatch.setattr(client._transport, "upstream", _fake_upstream(handler))
    r = client.get("https://example.org/flaky")
    assert r.status_code == 500
    assert cas.entries == {}            # not cached -> a retry re-hits the network live


def test_replay_or_fetch_serves_cached_and_fetches_on_miss(tmp_path, monkeypatch):
    calls = {"n": 0}
    def handler(request):
        calls["n"] += 1
        return httpx.Response(200, json={"echo": str(request.url), "hit": calls["n"]})
    path = str(tmp_path / "card.cassette.json")

    # pre-seed the cassette with one cached entry (as if recorded during --generate)
    client, cas = C.build_client(path, mode="record")
    monkeypatch.setattr(client._transport, "upstream", _fake_upstream(handler))
    r1 = client.get("https://example.org/cached")
    assert r1.json()["hit"] == 1
    cas.save()
    assert calls["n"] == 1

    # replay_or_fetch: cached key served from disk (no upstream hit); missing key fetched live and recorded
    client2, cas2 = C.build_client(path, mode="replay_or_fetch")
    monkeypatch.setattr(client2._transport, "upstream", _fake_upstream(handler))

    r_cached = client2.get("https://example.org/cached")
    assert r_cached.json()["hit"] == 1          # served from cache, not a fresh upstream hit
    assert calls["n"] == 1                      # upstream NOT called for the cached key

    r_miss = client2.get("https://example.org/uncached")
    assert r_miss.json()["hit"] == 2            # fetched live from the (mocked) upstream
    assert calls["n"] == 2
    assert "https://example.org/uncached" in json.dumps(cas2.entries)   # added, not raised

    cas2.save()
    entries_on_disk = json.load(open(path))
    urls = {e["url"] for e in entries_on_disk}
    assert "https://example.org/cached" in urls
    assert "https://example.org/uncached" in urls        # additive: original entry preserved + new one added


def test_replay_still_raises_on_miss_unchanged(tmp_path):
    path = str(tmp_path / "empty2.cassette.json")
    client, _ = C.build_client(path, mode="replay")
    with pytest.raises(C.CassetteMiss):
        client.get("https://example.org/never-recorded")
