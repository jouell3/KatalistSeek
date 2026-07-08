import json
from pathlib import Path
import httpx
from katalistseek.clients.coconut import is_natural_product, similar_molecules
from katalistseek.provenance import Claim

_FX = Path(__file__).parent / "fixtures"
_SIM = json.loads((_FX / "coconut_similarity_naringenin.json").read_text())
_REC = json.loads((_FX / "coconut_record.json").read_text())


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


def test_similar_molecules_dedupes_and_wraps_provenance():
    def handler(req):
        if req.url.path.endswith("/api/search"):
            return httpx.Response(200, json=_SIM)
        return httpx.Response(200, json=_REC)  # bioschemas record for organisms
    out = similar_molecules("C1C(OC2=CC(=CC(=C2C1=O)O)O)C3=CC=C(C=C3)O", client=_client(handler))
    assert "error" not in out
    assert out["shown"] == len(out["analogues"])
    blocks = [a["block"] for a in out["analogues"]]
    assert len(blocks) == len(set(blocks))                 # deduped
    a0 = out["analogues"][0]
    assert isinstance(a0["analogue"], Claim) and a0["analogue"].label == "grounded"
    assert a0["analogue"].provenance.source == "COCONUT"
    assert isinstance(a0["organisms"], list)


def test_similar_molecules_respects_max_analogues():
    def handler(req):
        if req.url.path.endswith("/api/search"):
            return httpx.Response(200, json=_SIM)
        return httpx.Response(200, json=_REC)
    out = similar_molecules("C1C(OC2=CC(=CC(=C2C1=O)O)O)C3=CC=C(C=C3)O", max_analogues=3, client=_client(handler))
    assert out["shown"] <= 3


def test_similar_molecules_error_on_bad_target():
    out = similar_molecules("not-a-smiles((", client=_client(lambda r: httpx.Response(200, json={})))
    assert "error" in out
