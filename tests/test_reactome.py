"""Tests for clients/reactome.py -- captured/trimmed Reactome ContentService fixtures (see
katalistseek/clients/reactome.py's module docstring for the live spike this is built from).
ChEBI->SMILES resolution is monkeypatched to a deterministic no-op (None) so these tests never
hit the network: the point here is Reactome parsing/ordering, not SMILES resolution (covered
elsewhere). THE ONE RULE governs live retrieval; these ids are a synthetic test scaffold except
where noted "real" (captured from a live call)."""
from __future__ import annotations

import httpx
import pytest

import katalistseek.clients.reactome as reactome


def _client(handler):
    return httpx.Client(transport=httpx.MockTransport(handler))


def _route_handler(mapping=None, contained=None, query=None):
    mapping = mapping or {}
    contained = contained or {}
    query = query or {}

    def handler(req: httpx.Request) -> httpx.Response:
        path = req.url.path
        if "/data/mapping/UniProt/" in path:
            acc = path.rstrip("/").split("/")[-2]
            if acc not in mapping:
                return httpx.Response(404, json={"code": 404, "reason": "NOT_FOUND"})
            return httpx.Response(200, json=mapping[acc])
        if path.endswith("/containedEvents"):
            stid = path[:-len("/containedEvents")].rsplit("/", 1)[-1]
            if stid not in contained:
                return httpx.Response(404, json={"code": 404, "reason": "NOT_FOUND"})
            return httpx.Response(200, json=contained[stid])
        if "/data/query/" in path:
            id_ = path.rstrip("/").split("/")[-1]
            if id_ not in query:
                return httpx.Response(404, json={"code": 404, "reason": "NOT_FOUND"})
            return httpx.Response(200, json=query[id_])
        return httpx.Response(404)

    return handler


@pytest.fixture(autouse=True)
def _no_network_smiles(monkeypatch):
    """Every test here exercises Reactome parsing, not SMILES resolution -- keep both SMILES
    fallbacks (local index, live ChEBI) inert so no test can accidentally hit the network."""
    monkeypatch.setattr(reactome.rhea_index, "load_index", lambda: None)
    monkeypatch.setattr(reactome.chebi, "chebi_smiles", lambda cid, client=None: None)


# ---- pathways_for_uniprot ------------------------------------------------------------------

# Captured + trimmed from a live call: GET .../data/mapping/UniProt/P19367/pathways
_P19367_MAPPING = [
    {"dbId": 446205, "displayName": "Synthesis of GDP-mannose", "stId": "R-HSA-446205",
     "speciesName": "Homo sapiens", "schemaClass": "Pathway"},
    {"dbId": 5619056, "displayName": "Defective HK1 causes hexokinase deficiency (HK deficiency)",
     "stId": "R-HSA-5619056", "speciesName": "Homo sapiens", "schemaClass": "Pathway"},
    {"dbId": 70171, "displayName": "Glycolysis", "stId": "R-HSA-70171",
     "speciesName": "Homo sapiens", "schemaClass": "Pathway"},
]


def test_pathways_for_uniprot_parses_mapping_fixture():
    handler = _route_handler(mapping={"P19367": _P19367_MAPPING})
    out = reactome.pathways_for_uniprot("P19367", client=_client(handler))
    assert out == [
        {"stId": "R-HSA-446205", "name": "Synthesis of GDP-mannose"},
        {"stId": "R-HSA-5619056", "name": "Defective HK1 causes hexokinase deficiency (HK deficiency)"},
        {"stId": "R-HSA-70171", "name": "Glycolysis"},
    ]


def test_pathways_for_uniprot_species_param_passed_through():
    seen = {}

    def handler(req):
        seen["species"] = req.url.params.get("species")
        return httpx.Response(200, json=_P19367_MAPPING)
    reactome.pathways_for_uniprot("P19367", species="9606", client=_client(handler))
    assert seen["species"] == "9606"


def test_pathways_for_uniprot_no_mapping_is_grounded_empty():
    """Reactome signals 'no pathway for this accession' with a 404, not an empty 200 list --
    that must come back as a grounded empty result, not an error."""
    handler = _route_handler(mapping={})   # accession absent -> 404
    out = reactome.pathways_for_uniprot("Q00000", client=_client(handler))
    assert out == []


def test_pathways_for_uniprot_empty_accession_short_circuits():
    out = reactome.pathways_for_uniprot("   ", client=_client(lambda r: httpx.Response(200, json=[])))
    assert out == []


def test_pathways_for_uniprot_transport_error_propagates():
    def boom(req):
        raise httpx.ConnectError("down")
    with pytest.raises(httpx.ConnectError):
        reactome.pathways_for_uniprot("P19367", client=_client(boom))


def test_pathways_for_uniprot_non_404_http_error_propagates():
    def handler(req):
        return httpx.Response(500, json={"code": 500})
    with pytest.raises(httpx.HTTPStatusError):
        reactome.pathways_for_uniprot("P19367", client=_client(handler))


# ---- ordered_reactions --------------------------------------------------------------------
# A tiny synthetic 2-step "glycolysis-shaped" pathway, modelled directly on the live spike:
#   FAKE-R1: Glc + [HK1/HK2 candidate set] -> G6P   (RHEA:111, EC 2.7.1.1)
#   FAKE-R2: G6P + [GPI homodimer]         -> F6P   (RHEA:222, EC 5.3.1.9)
# containedEvents deliberately lists FAKE-R2 (a full dict) BEFORE FAKE-R1 (a bare int) --
# proving the returned order comes from precedingEvent, not list position. A schemaClass
# "Pathway" child (dbId 500) is also mixed in to prove it's dropped without a query/500 fetch.

_CONTAINED_EVENTS = [
    {"dbId": 200, "stId": "FAKE-R2", "displayName": "GPI isomerizes G6P to F6P",
     "schemaClass": "Reaction"},
    {"dbId": 500, "stId": "FAKE-SUB", "displayName": "Regulation of glycolysis (fake)",
     "schemaClass": "Pathway"},
    100,
]

_QUERY_FIXTURES = {
    "100": {"dbId": 100, "stId": "FAKE-R1", "displayName": "HK phosphorylates Glc",
            "schemaClass": "Reaction",
            "input": [{"dbId": 10}], "output": [{"dbId": 11}],
            "catalystActivity": [{"dbId": 900}],
            "crossReference": [{"databaseName": "RHEA", "identifier": "111"}],
            "precedingEvent": []},
    "200": {"dbId": 200, "stId": "FAKE-R2", "displayName": "GPI isomerizes G6P to F6P",
            "schemaClass": "Reaction",
            "input": [{"dbId": 11}], "output": [{"dbId": 12}],
            "catalystActivity": [{"dbId": 901}],
            "crossReference": [{"databaseName": "RHEA", "identifier": "222"}],
            "precedingEvent": [{"dbId": 100, "stId": "FAKE-R1"}]},
    # ChEBI-bearing SimpleEntity participants
    "10": {"dbId": 10, "displayName": "Glc [cytosol]",
           "referenceEntity": {"databaseName": "ChEBI", "identifier": "4167",
                               "name": ["D-glucopyranose"]}},
    "11": {"dbId": 11, "displayName": "G6P [cytosol]",
           "referenceEntity": {"databaseName": "ChEBI", "identifier": "61548",
                               "name": ["D-glucose 6-phosphate"]}},
    "12": {"dbId": 12, "displayName": "F6P [cytosol]",
           "referenceEntity": {"databaseName": "ChEBI", "identifier": "61527",
                               "name": ["D-fructose 6-phosphate"]}},
    # catalystActivity 900 -> a CandidateSet of two isozymes (models the real GCK/HK1-3 case)
    "900": {"dbId": 900, "activity": {"ecNumber": "2.7.1.1"}, "physicalEntity": 800},
    "800": {"dbId": 800, "schemaClass": "Set",
            "hasMember": [{"dbId": 801}, {"dbId": 802}]},
    "801": {"dbId": 801, "displayName": "HK1",
            "referenceEntity": {"databaseName": "UniProt", "identifier": "P00001"}},
    "802": {"dbId": 802, "displayName": "HK2",
            "referenceEntity": {"databaseName": "UniProt", "identifier": "P00002"}},
    # catalystActivity 901 -> a homodimer Complex (models the real TPI1-dimer case); the same
    # component dbId (811) listed twice, as Reactome does for a homodimer -- must dedupe.
    "901": {"dbId": 901, "activity": {"ecNumber": "5.3.1.9"}, "physicalEntity": {"dbId": 810}},
    "810": {"dbId": 810, "schemaClass": "Complex",
            "hasComponent": [{"dbId": 811}, {"dbId": 811}]},
    "811": {"dbId": 811, "displayName": "GPI",
            "referenceEntity": {"databaseName": "UniProt", "identifier": "P00003"}},
}


def _fake_pathway_client():
    return _client(_route_handler(contained={"FAKE-P1": _CONTAINED_EVENTS},
                                  query=_QUERY_FIXTURES))


def test_ordered_reactions_orders_by_preceding_event_not_list_order():
    out = reactome.ordered_reactions("FAKE-P1", client=_fake_pathway_client())
    assert len(out) == 2
    # FAKE-R1 (dbId 100) must come first even though FAKE-R2 (dbId 200) appears first in
    # containedEvents -- order is derived from precedingEvent, not encounter order.
    assert out[0]["rhea_id"] == "RHEA:111"
    assert out[1]["rhea_id"] == "RHEA:222"


def test_ordered_reactions_extracts_chebi_substrates_and_products_and_chains_between_steps():
    out = reactome.ordered_reactions("FAKE-P1", client=_fake_pathway_client())
    assert out[0]["substrates"] == [{"chebi": "CHEBI:4167", "name": "D-glucopyranose", "smiles": None}]
    assert out[0]["products"] == [{"chebi": "CHEBI:61548", "name": "D-glucose 6-phosphate", "smiles": None}]
    # product of step 1 (G6P) = substrate of step 2 -- same ChEBI id, chained correctly
    assert out[1]["substrates"][0]["chebi"] == "CHEBI:61548"
    assert out[1]["products"][0]["chebi"] == "CHEBI:61527"


def test_ordered_reactions_resolves_candidate_set_catalyst_with_ec():
    out = reactome.ordered_reactions("FAKE-P1", client=_fake_pathway_client())
    enzymes = out[0]["enzymes"]
    assert sorted(e["accession"] for e in enzymes) == ["P00001", "P00002"]
    assert all(e["ec"] == "2.7.1.1" for e in enzymes)
    assert {e["name"] for e in enzymes} == {"HK1", "HK2"}


def test_ordered_reactions_dedupes_homodimer_catalyst_members():
    out = reactome.ordered_reactions("FAKE-P1", client=_fake_pathway_client())
    enzymes = out[1]["enzymes"]
    assert enzymes == [{"accession": "P00003", "name": "GPI", "ec": "5.3.1.9"}]


def test_ordered_reactions_drops_pathway_schema_children_without_fetching_them():
    """dbId 500 (schemaClass Pathway) has no query/500 fixture -- if the client tried to
    fetch it, the mock would 404 and (since 500 isn't itself a Reaction) that's silently
    fine either way, but the real assertion is that it never shows up as a step."""
    out = reactome.ordered_reactions("FAKE-P1", client=_fake_pathway_client())
    assert all(r["rhea_id"] in ("RHEA:111", "RHEA:222") for r in out)
    assert len(out) == 2


def test_ordered_reactions_unknown_pathway_is_grounded_empty():
    handler = _route_handler(contained={})   # stId absent -> 404
    out = reactome.ordered_reactions("R-HSA-NOPE", client=_client(handler))
    assert out == []


def test_ordered_reactions_empty_stid_short_circuits():
    out = reactome.ordered_reactions("  ", client=_client(lambda r: httpx.Response(200, json=[])))
    assert out == []


def test_ordered_reactions_transport_error_propagates():
    def boom(req):
        raise httpx.ConnectError("down")
    with pytest.raises(httpx.ConnectError):
        reactome.ordered_reactions("FAKE-P1", client=_client(boom))


def test_ordered_reactions_non_404_http_error_propagates():
    def handler(req):
        return httpx.Response(503, json={"code": 503})
    with pytest.raises(httpx.HTTPStatusError):
        reactome.ordered_reactions("FAKE-P1", client=_client(handler))


def test_ordered_reactions_retries_429_then_succeeds(monkeypatch):
    """A single burst-throttle 429 on one /data/query/{id} fetch (routine when a pathway
    needs dozens of per-entity calls) must not fail the whole ordered_reactions call."""
    monkeypatch.setattr(reactome.time, "sleep", lambda *_a, **_k: None)
    calls = {"n": 0}

    def handler(req):
        path = req.url.path
        if path.endswith("/containedEvents"):
            return httpx.Response(200, json=_CONTAINED_EVENTS)
        if path.rstrip("/").split("/")[-1] == "100":
            calls["n"] += 1
            if calls["n"] == 1:
                return httpx.Response(429, json={"code": 429, "reason": "Too Many Requests"})
        id_ = path.rstrip("/").split("/")[-1]
        return (httpx.Response(200, json=_QUERY_FIXTURES[id_]) if id_ in _QUERY_FIXTURES
               else httpx.Response(404))
    out = reactome.ordered_reactions("FAKE-P1", client=_client(handler))
    assert calls["n"] == 2                       # retried once, then succeeded
    assert len(out) == 2
    assert out[0]["rhea_id"] == "RHEA:111"


def test_ordered_reactions_persistent_429_propagates_after_retries_exhausted(monkeypatch):
    """A persistently-throttled entity fetch must still fail loud (not silently drop the
    step) once _fetch's retry budget is exhausted."""
    monkeypatch.setattr(reactome.time, "sleep", lambda *_a, **_k: None)

    def handler(req):
        path = req.url.path
        if path.endswith("/containedEvents"):
            return httpx.Response(200, json=_CONTAINED_EVENTS)
        return httpx.Response(429, json={"code": 429, "reason": "Too Many Requests"})
    with pytest.raises(httpx.HTTPStatusError):
        reactome.ordered_reactions("FAKE-P1", client=_client(handler))


# ---- live -----------------------------------------------------------------------------------

@pytest.mark.live
def test_pathways_and_reactions_live_glycolysis():
    pathways = reactome.pathways_for_uniprot("P19367")   # human PFKL (or similar glycolysis enzyme)
    assert any(p["stId"] == "R-HSA-70171" for p in pathways)
    reactions = reactome.ordered_reactions("R-HSA-70171")
    assert len(reactions) >= 5
    assert any(r["rhea_id"] for r in reactions)
    assert any(r["enzymes"] for r in reactions)
    assert any(s.get("chebi") for r in reactions for s in r["substrates"])
    print("LIVE R-HSA-70171 -> ", len(reactions), "reactions; first:", reactions[0])
