import httpx
from katalistseek.clients.rhea import query_rhea
from katalistseek.provenance import Claim

# Synthetic fixtures -- non-biological plumbing values only.
_UNICHEM = {"sources": [{"shortName": "chebi", "compoundId": "99999"}]}
# Rhea search: two reactions. In RXN-A the target (CHEBI:99999) is on the RIGHT
# (produces); in RXN-B it is on the LEFT (consumes). htmlequation uses ' = ' as arrow
# and data-molid="chebi:<n>" per side.
_RHEA_SEARCH = {"results": [
    {"id": "11111", "equation": "A = target",
     "htmlequation": '<span data-molid="chebi:88888"></span> = <span data-molid="chebi:99999"></span>'},
    {"id": "22222", "equation": "target = B",
     "htmlequation": '<span data-molid="chebi:99999"></span> = <span data-molid="chebi:77777"></span>'},
]}
_UNIPROT = {"results": [{
    "primaryAccession": "X99999",
    "proteinDescription": {"recommendedName": {"fullName": {"value": "test enzyme"},
                                               "ecNumbers": [{"value": "9.9.9.9"}]}},
    "organism": {"scientificName": "Testus organismus"},
    "entryType": "UniProtKB reviewed (Swiss-Prot)",
}]}


def _handler(req):
    host, path = req.url.host, req.url.path
    if "unichem" in path:  # www.ebi.ac.uk/unichem/... -- unichem is in path, not host
        return httpx.Response(200, json=_UNICHEM)
    if "rhea-db.org" in host:
        return httpx.Response(200, json=_RHEA_SEARCH)
    if "uniprot.org" in host:
        return httpx.Response(200, json=_UNIPROT)
    return httpx.Response(404, text="unexpected")


def _client():
    return httpx.Client(transport=httpx.MockTransport(_handler))


def test_query_rhea_grounds_ec_and_accession_and_sorts_produces_first():
    out = query_rhea("CCO", client=_client())
    assert out["molecule_chebi"] == "CHEBI:99999"
    assert out["n_matches"] == 2
    first = out["matches"][0]
    assert first["direction"] == "produces"      # produces-direction ranked first
    assert first["rhea_id"] == "RHEA:11111"
    assert first["rhea_url"].endswith("/11111")
    enz = first["enzymes"][0]
    assert isinstance(enz["accession"], Claim)
    assert enz["accession"].value == "X99999"
    assert enz["accession"].label == "grounded"
    assert enz["accession"].provenance.source == "UniProt"
    assert enz["ec"].value == "9.9.9.9"
    assert isinstance(first["ec"], Claim)
    assert first["ec"].provenance.source == "Rhea"


def test_query_rhea_no_chebi_returns_empty():
    def handler(req):
        return httpx.Response(200, json={"sources": []})  # no ChEBI form
    out = query_rhea("CCO", client=httpx.Client(transport=httpx.MockTransport(handler)))
    assert out["n_matches"] == 0
    assert out["matches"] == []


import pytest


@pytest.mark.live
def test_query_rhea_live_naringenin_produces_a_reaction():
    # naringenin SMILES fetched live, then queried live -- no hardcoded biology.
    from katalistseek.clients.pubchem import name_to_smiles
    smi = name_to_smiles("naringenin")["smiles"].value
    out = query_rhea(smi)
    assert "error" not in out, out
    produces = [m for m in out["matches"] if m["direction"] == "produces"]
    assert produces, "expected >=1 produces-direction reaction for naringenin"
    top = produces[0]
    assert top["rhea_url"].startswith("https://www.rhea-db.org/rhea/")
    # Log for demo confirmation (money shot: this should be CHI / EC 5.5.1.6, verified live).
    ec = top["ec"].value if top["ec"] else None
    accs = [e["accession"].value for e in top["enzymes"][:3]]
    print("LIVE naringenin produces:", top["rhea_id"], "EC", ec, "enzymes", accs)
