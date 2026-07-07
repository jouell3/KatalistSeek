import httpx
from katalistseek.clients.pubchem import name_to_smiles
from katalistseek.provenance import Claim


def _client(handler):
    return httpx.Client(transport=httpx.MockTransport(handler))


# Synthetic PubChem property shape -- values are non-biological plumbing fixtures.
_PROP = {"PropertyTable": {"Properties": [{
    "CID": 99999, "SMILES": "CCO", "CanonicalSMILES": "CCO",
    "IUPACName": "test-compound", "MolecularFormula": "C2H6O",
    "MolecularWeight": "46.07", "InChIKey": "FAKEKEY-TESTONLY-N",
}]}}


def test_name_to_smiles_returns_grounded_claim():
    def handler(req):
        return httpx.Response(200, json=_PROP)
    out = name_to_smiles("test-compound", client=_client(handler))
    assert out["cid"] == 99999
    smiles = out["smiles"]
    assert isinstance(smiles, Claim)
    assert smiles.value == "CCO"
    assert smiles.label == "grounded"
    assert smiles.provenance.source == "PubChem"
    assert smiles.provenance.record_id == "CID:99999"
    assert "99999" in smiles.provenance.url
    assert smiles.provenance.retrieved_at  # stamped


def test_name_to_smiles_error_on_no_match():
    def handler(req):
        return httpx.Response(200, json={"PropertyTable": {"Properties": []}})
    out = name_to_smiles("nonexistent", client=_client(handler))
    assert "error" in out


def test_name_to_smiles_error_on_http_failure():
    def handler(req):
        return httpx.Response(404, text="not found")
    out = name_to_smiles("boom", client=_client(handler))
    assert "error" in out


import pytest


@pytest.mark.live
def test_name_to_smiles_live_naringenin():
    out = name_to_smiles("naringenin")
    assert "error" not in out, out
    assert out["smiles"].label == "grounded"
    assert out["smiles"].value  # non-empty SMILES from a live call
    assert out["smiles"].provenance.url.startswith("https://pubchem.ncbi.nlm.nih.gov/compound/")
    print("LIVE naringenin ->", out["smiles"].value, out["smiles"].provenance.record_id)
