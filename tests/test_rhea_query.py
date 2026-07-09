import pytest
import httpx
from katalistseek.clients import rhea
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
        if req.url.params.get("format") == "tsv":
            # reaction -> EC (TSV). Return synthetic EC for the produces reaction id 11111.
            num = (req.url.params.get("query") or "").split(":")[-1]
            return httpx.Response(200, text=f"Reaction identifier\tEC number\nRHEA:{num}\tEC:9.9.9.9\n")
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


def test_reaction_ec_parses_tsv_and_grounds_to_rhea():
    from katalistseek.clients.rhea import reaction_ec
    def handler(req):
        assert req.url.params.get("format") == "tsv"
        return httpx.Response(200, text="Reaction identifier\tEC number\nRHEA:11111\tEC:9.9.9.9\n")
    c = httpx.Client(transport=httpx.MockTransport(handler))
    claim = reaction_ec("11111", client=c)
    assert claim is not None
    assert claim.value == "9.9.9.9"          # "EC:" prefix stripped
    assert claim.label == "grounded"
    assert claim.provenance.source == "Rhea"
    assert claim.provenance.record_id == "RHEA:11111"


def test_reaction_ec_none_when_no_ec_row():
    from katalistseek.clients.rhea import reaction_ec
    def handler(req):
        return httpx.Response(200, text="Reaction identifier\tEC number\n")  # header only
    c = httpx.Client(transport=httpx.MockTransport(handler))
    assert reaction_ec("11111", client=c) is None


def test_reaction_ec_propagates_transport_error():
    """Transport failure in reaction_ec must propagate; caller decides how to handle."""
    from katalistseek.clients.rhea import reaction_ec
    def handler(req):
        raise httpx.ConnectError("TSV endpoint unreachable")
    with pytest.raises(Exception):
        reaction_ec("11111", client=httpx.Client(transport=httpx.MockTransport(handler)))


def test_query_rhea_surfaces_error_when_reaction_ec_tsv_fails():
    """When reaction_ec raises inside query_rhea, query_rhea returns {"error": ...}."""
    def handler(req):
        if "unichem" in req.url.path:
            return httpx.Response(200, json=_UNICHEM)
        if "rhea-db.org" in req.url.host:
            if req.url.params.get("format") == "tsv":
                raise httpx.ConnectError("TSV endpoint unreachable")
            return httpx.Response(200, json=_RHEA_SEARCH)
        if "uniprot.org" in req.url.host:
            return httpx.Response(200, json=_UNIPROT)
        return httpx.Response(404, text="unexpected")
    out = query_rhea("CCO", client=httpx.Client(transport=httpx.MockTransport(handler)))
    assert "error" in out
    assert "rhea" in out["error"].lower() or "failed" in out["error"].lower()


def test_match_carries_side_chebis():
    html = '<span data-molid="chebi:15377"></span> = <span data-molid="chebi:57776"></span>'
    left, right = rhea._sides_chebis(html)
    assert left == {"CHEBI:15377"} and right == {"CHEBI:57776"}


def test_query_rhea_matches_carry_left_right_chebis():
    """Each match dict from query_rhea must include left_chebis and right_chebis sets."""
    out = query_rhea("CCO", client=_client())
    assert out["n_matches"] == 2
    for m in out["matches"]:
        assert "left_chebis" in m and isinstance(m["left_chebis"], set)
        assert "right_chebis" in m and isinstance(m["right_chebis"], set)
    # RXN-11111: target (CHEBI:99999) is on the RIGHT -> produces; left has CHEBI:88888
    produces = next(m for m in out["matches"] if m["direction"] == "produces")
    assert "CHEBI:88888" in produces["left_chebis"]
    assert "CHEBI:99999" in produces["right_chebis"]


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


from katalistseek.clients.rhea import rhea_reactions_for_chebis


def test_rhea_reactions_for_chebis_produces_first_and_no_unichem():
    # Given already-resolved ChEBI ids, it hits Rhea/UniProt but NEVER UniChem.
    def handler(req):
        assert "unichem" not in req.url.path, "must not call UniChem when ids are pre-resolved"
        if "rhea-db.org" in req.url.host:
            if req.url.params.get("format") == "tsv":
                num = (req.url.params.get("query") or "").split(":")[-1]
                return httpx.Response(200, text=f"Reaction identifier\tEC number\nRHEA:{num}\tEC:9.9.9.9\n")
            return httpx.Response(200, json=_RHEA_SEARCH)
        if "uniprot.org" in req.url.host:
            return httpx.Response(200, json=_UNIPROT)
        return httpx.Response(404, text="unexpected")
    c = httpx.Client(transport=httpx.MockTransport(handler))
    out = rhea_reactions_for_chebis(["CHEBI:99999"], client=c)
    assert out["molecule_chebi"] == "CHEBI:99999"
    assert [m["direction"] for m in out["matches"]][0] == "produces"   # produces ranked first
    assert out["matches"][0]["rhea_id"] == "RHEA:11111"


def test_rhea_reactions_for_chebis_empty_ids():
    out = rhea_reactions_for_chebis([], client=None)
    assert out == {"molecule_chebi": None, "matches": []}
