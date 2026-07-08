import httpx
import pytest
from katalistseek.clients.alphafold import fetch_prediction, fetch_structure
from katalistseek.provenance import Claim

_PRED = [{
    "entryId": "AF-X99999-F1", "uniprotAccession": "X99999",
    "cifUrl": "https://alphafold.ebi.ac.uk/files/AF-X99999-F1-model_v6.cif",
    "pdbUrl": "https://alphafold.ebi.ac.uk/files/AF-X99999-F1-model_v6.pdb",
    "uniprotSequence": "MKTAYIAKQR", "globalMetricValue": 88.5, "latestVersion": 6,
}]


def _client(handler):
    return httpx.Client(transport=httpx.MockTransport(handler))


def test_fetch_prediction_returns_grounded_structure():
    out = fetch_prediction("X99999", client=_client(lambda r: httpx.Response(200, json=_PRED)))
    assert isinstance(out["structure"], Claim)
    assert out["structure"].label == "grounded"
    assert out["structure"].provenance.source == "AlphaFold"
    assert out["structure"].provenance.record_id == "X99999"
    assert out["sequence"] == "MKTAYIAKQR"
    assert out["cif_url"].endswith(".cif")
    assert out["mean_plddt"] == 88.5


def test_fetch_prediction_404_returns_error_not_fabrication():
    out = fetch_prediction("X00000", client=_client(lambda r: httpx.Response(404, text="Not Found")))
    assert "error" in out and "404" in out["error"]
    assert "structure" not in out


def test_fetch_prediction_empty_accession_returns_error():
    out = fetch_prediction("", client=_client(lambda r: httpx.Response(200, json=[])))
    assert "error" in out


def test_fetch_prediction_propagates_transport_error():
    def boom(r):
        raise httpx.ConnectError("boom")
    with pytest.raises(Exception):
        fetch_prediction("X99999", client=_client(boom))


def test_fetch_structure_downloads_cif_text():
    cif = "data_AF\n# minimal cif"
    out = fetch_structure("https://alphafold.ebi.ac.uk/files/AF-X99999-F1-model_v6.cif",
                          client=_client(lambda r: httpx.Response(200, text=cif)))
    assert out == cif
