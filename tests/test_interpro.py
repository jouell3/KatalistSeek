import httpx
import pytest
from katalistseek.clients.interpro import domains_for_accession
from katalistseek.provenance import Provenance


def _client(handler):
    return httpx.Client(transport=httpx.MockTransport(handler))


_TWO_DOMAINS = {"results": [
    {"metadata": {"accession": "PF00107", "name": "ADH_zinc_N", "source_database": "pfam"},
     "proteins": [{"accession": "x1", "protein_length": 380, "entry_protein_locations": [
         {"fragments": [{"start": 200, "end": 320}], "model": "PF00107"}]}]},
    {"metadata": {"accession": "PF08240", "name": "ADH_N", "source_database": "pfam"},
     "proteins": [{"accession": "x1", "protein_length": 380, "entry_protein_locations": [
         {"fragments": [{"start": 30, "end": 150}], "model": "PF08240"}]}]},
]}


def test_domains_parsed_and_ordered_by_start():
    def handler(req):
        assert "P00001" in req.url.path
        return httpx.Response(200, json=_TWO_DOMAINS)
    out = domains_for_accession("P00001", client=_client(handler))
    assert out["error"] is None
    assert [d["pfam_acc"] for d in out["domains"]] == ["PF08240", "PF00107"]  # sorted by start
    assert out["domains"][0]["start"] == 30 and out["domains"][0]["end"] == 150
    assert out["length"] == 380                          # protein length for track scaling
    assert isinstance(out["provenance"], Provenance)
    assert out["provenance"].source == "InterPro"


def test_204_has_no_length():
    out = domains_for_accession("P00099", client=_client(lambda r: httpx.Response(204)))
    assert out["domains"] == [] and out["length"] is None and out["error"] is None


def test_multi_fragment_instance_uses_min_start_max_end():
    body = {"results": [{"metadata": {"accession": "PF00001", "name": "x", "source_database": "pfam"},
        "proteins": [{"accession": "x1", "entry_protein_locations": [
            {"fragments": [{"start": 90, "end": 120}, {"start": 10, "end": 40}], "model": "PF00001"}]}]}]}
    out = domains_for_accession("P00002", client=_client(lambda r: httpx.Response(200, json=body)))
    assert out["domains"] == [{"pfam_acc": "PF00001", "name": "x", "start": 10, "end": 120}]


def test_204_is_grounded_empty_not_error():
    out = domains_for_accession("P00003", client=_client(lambda r: httpx.Response(204)))
    assert out["error"] is None
    assert out["domains"] == []
    assert isinstance(out["provenance"], Provenance)   # we DID retrieve; InterPro says "no Pfam"


def test_transport_error_becomes_error_not_empty():
    def boom(req):
        raise httpx.ConnectError("down")
    out = domains_for_accession("P00004", client=_client(boom), attempts=1)   # attempts=1: no retry/sleep
    assert out["error"] is not None
    assert "ConnectError" in out["error"]          # the REAL error is surfaced, not a generic string
    assert out["domains"] == []
    assert out["provenance"] is None


def test_retries_transient_failure_then_succeeds(monkeypatch):
    """A single transient blip must not fail the fetch — the second attempt succeeds."""
    import katalistseek.clients.interpro as ip
    monkeypatch.setattr(ip.time, "sleep", lambda *_a, **_k: None)   # no real backoff in the test
    calls = {"n": 0}

    def handler(req):
        calls["n"] += 1
        if calls["n"] == 1:
            raise httpx.ConnectError("transient")
        return httpx.Response(200, json=_TWO_DOMAINS)
    out = domains_for_accession("P00009", client=_client(handler), attempts=3)
    assert calls["n"] == 2                          # retried once, then succeeded
    assert out["error"] is None
    assert [d["pfam_acc"] for d in out["domains"]] == ["PF08240", "PF00107"]


def test_empty_accession_short_circuits():
    out = domains_for_accession("  ", client=_client(lambda r: httpx.Response(200, json={})))
    assert out["domains"] == [] and out["error"]


@pytest.mark.live
def test_domains_live_p41088():
    out = domains_for_accession("P41088")   # Arabidopsis CHI — has PF02431
    assert out["error"] is None
    assert any(d["pfam_acc"] == "PF02431" for d in out["domains"])
    print("LIVE P41088 ->", [d["pfam_acc"] for d in out["domains"]])
