import pytest
import httpx
from katalistseek.clients.uniprot import enzymes_by_ec
from katalistseek.provenance import Claim

_UNIPROT = {"results": [{
    "primaryAccession": "X99999",
    "proteinDescription": {"recommendedName": {"fullName": {"value": "test isomerase"},
                                               "ecNumbers": [{"value": "9.9.9.9"}]}},
    "organism": {"scientificName": "Testus organismus"},
    "entryType": "UniProtKB reviewed (Swiss-Prot)"}]}


def _client(handler):
    return httpx.Client(transport=httpx.MockTransport(handler))


def test_enzymes_by_ec_returns_grounded_enzymes():
    def handler(req):
        assert "ec:9.9.9.9" in (req.url.params.get("query") or "")
        return httpx.Response(200, json=_UNIPROT)
    out = enzymes_by_ec("9.9.9.9", client=_client(handler))
    assert len(out) == 1
    assert isinstance(out[0]["accession"], Claim)
    assert out[0]["accession"].value == "X99999"
    assert out[0]["accession"].provenance.source == "UniProt"
    assert out[0]["ec"].value == "9.9.9.9"
    assert out[0]["reviewed"] is True


def test_enzymes_by_ec_empty_ec_returns_empty():
    out = enzymes_by_ec("", client=_client(lambda r: httpx.Response(200, json={})))
    assert out == []


def test_enzymes_by_ec_propagates_transport_error():
    """Network failure must propagate — the caller (modes.py) decides how to handle it."""
    def raising_handler(req):
        raise httpx.ConnectError("boom")
    with pytest.raises(Exception):
        enzymes_by_ec("9.9.9.9", client=_client(raising_handler))


def test_enzymes_by_ec_genuine_empty_returns_empty_list():
    """A successful call returning zero results yields [] (not an error)."""
    out = enzymes_by_ec("9.9.9.9", client=_client(lambda r: httpx.Response(200, json={"results": []})))
    assert out == []
