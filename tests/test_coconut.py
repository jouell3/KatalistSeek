import httpx
from katalistseek.clients.coconut import is_natural_product


def _client(handler):
    return httpx.Client(transport=httpx.MockTransport(handler))


def test_hit_returns_natural_signal_with_provenance():
    def handler(req):
        if req.url.path.endswith("/search"):
            return httpx.Response(200, json={"data": {"data": [
                {"identifier": "CNP0TEST", "name": "test-natural-product"}]}})
        return httpx.Response(200, json={"name": "test-natural-product",
                                         "about": {"taxonomicRange": ["Testus organismus"]},
                                         "citation": []})
    out = is_natural_product("CCO", client=_client(handler))
    assert out["natural"] is True
    assert out["label"] == "natural"
    assert out["coconut_id"] == "CNP0TEST"
    assert out["provenance"].source == "COCONUT"
    assert out["provenance"].record_id == "COCONUT:CNP0TEST"
    assert out["organisms"] == ["Testus organismus"]


def test_miss_returns_neutral_signal_no_provenance():
    def handler(req):
        return httpx.Response(200, json={"data": {"data": []}})
    out = is_natural_product("CCO", client=_client(handler))
    assert out["natural"] is False
    assert out["label"] == "not-natural"
    assert out["provenance"] is None  # neutral: absence is NOT a hard stop


def test_unparseable_smiles_is_error():
    out = is_natural_product("not-a-smiles!!", client=_client(lambda r: httpx.Response(200, json={})))
    assert "error" in out


def test_hit_with_failing_detail_still_returns_natural():
    def handler(req):
        if req.url.path.endswith("/search"):
            return httpx.Response(200, json={"data": {"data": [
                {"identifier": "CNP0TEST", "name": "test-natural-product"}]}})
        return httpx.Response(500)   # detail fetch fails
    out = is_natural_product("CCO", client=_client(handler))
    assert out["natural"] is True
    assert out["coconut_id"] == "CNP0TEST"


def test_hit_without_identifier_is_error():
    def handler(req):
        return httpx.Response(200, json={"data": {"data": [{"name": "no-id"}]}})
    out = is_natural_product("CCO", client=_client(handler))
    assert "error" in out
