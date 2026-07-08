import httpx
import pytest
from katalistseek.clients.alphafold import fetch_prediction, fetch_structure
from katalistseek.core.pocket import resolve_pocket, _plddt_by_position

pytestmark = pytest.mark.live


def _live_accession_with_binding_site():
    """Ground an accession from a LIVE UniProt search — never recall one."""
    r = httpx.get("https://rest.uniprot.org/uniprotkb/search",
                  params={"query": "(reviewed:true) AND (ft_binding:*) AND (ec:*)",
                          "fields": "accession", "format": "json", "size": 1},
                  timeout=30, follow_redirects=True)
    r.raise_for_status()
    return r.json()["results"][0]["primaryAccession"]


@pytest.fixture(scope="module")
def annotated_accession():
    """Resolve live accession once per module and share across tests."""
    return _live_accession_with_binding_site()


def test_live_fetch_prediction_and_structure(annotated_accession):
    pred = fetch_prediction(annotated_accession)
    if "error" in pred:
        pytest.skip(f"no AlphaFold model for {annotated_accession}")
    assert pred.get("structure") and pred["sequence"]
    cif = fetch_structure(pred["cif_url"])
    plddt = _plddt_by_position(cif)
    assert len(plddt) == len(pred["sequence"])   # one pLDDT per residue


def test_live_resolve_pocket_is_grounded_for_annotated_entry(annotated_accession):
    p = resolve_pocket(annotated_accession)
    if p.structure is None:
        pytest.skip(f"no AlphaFold model for {annotated_accession}")
    assert p.tier == "grounded"
    assert p.residues and all(r.residue.provenance.source == "UniProt" for r in p.residues)
    assert p.structure.provenance.source == "AlphaFold"
