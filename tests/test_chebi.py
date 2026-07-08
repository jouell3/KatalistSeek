import httpx
from katalistseek.clients.chebi import chebi_smiles


def _client(handler):
    return httpx.Client(transport=httpx.MockTransport(handler))


def test_chebi_smiles_returns_first_smiles_string():
    def handler(req):
        assert "CHEBI_111" in req.url.path  # obo iri carries the numeric id
        return httpx.Response(200, json={"annotation": {"smiles_string": ["CCO", "C-C-O"]}})
    assert chebi_smiles("CHEBI:111", client=_client(handler)) == "CCO"


def test_chebi_smiles_accepts_bare_number():
    def handler(req):
        return httpx.Response(200, json={"annotation": {"smiles_string": ["CCC"]}})
    assert chebi_smiles("111", client=_client(handler)) == "CCC"


def test_chebi_smiles_none_when_absent():
    def handler(req):
        return httpx.Response(200, json={"annotation": {}})
    assert chebi_smiles("CHEBI:111", client=_client(handler)) is None


def test_chebi_smiles_none_on_http_error():
    def handler(req):
        return httpx.Response(404, text="nope")
    assert chebi_smiles("CHEBI:111", client=_client(handler)) is None


import pytest


@pytest.mark.live
def test_chebi_smiles_live():
    smi = chebi_smiles("CHEBI:17846")  # a real ChEBI id; assert only that SOMETHING resolves
    assert isinstance(smi, str) and smi
    print("LIVE CHEBI:17846 ->", smi)
