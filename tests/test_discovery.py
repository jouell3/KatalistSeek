from katalistseek.core.modes import build_candidates
from katalistseek.core import discovery as D
from katalistseek.provenance import Claim, Provenance


def _prov(x): return Provenance("Rhea", x, f"https://www.rhea-db.org/rhea/{x}", "t")
def _acc(a): return Claim(a, "grounded", Provenance("UniProt", a, f"u/{a}", "t"))
def _enz(a, ec=None, reviewed=True, org="Escherichia coli"):
    return {"accession": _acc(a), "protein_name": "P", "ec": (Claim(ec, "grounded", _prov("1")) if ec else None),
            "organism": org, "reviewed": reviewed}


def test_build_candidates_rhea_reaction_and_ec_bridge(monkeypatch):
    import katalistseek.core.modes as M
    monkeypatch.setattr(M, "enzymes_by_ec", lambda ec, client=None: [_enz("BRIDGE1", ec="5.5.1.6")])
    producing = [{"rhea_id": "RHEA:1", "rhea_url": "u/1", "equation": "a = b", "direction": "produces",
                  "ec": Claim("5.5.1.6", "grounded", _prov("1")), "enzymes": [_enz("DIRECT1")]}]
    cands, errors = build_candidates(producing, client=None)
    assert errors == []
    groundings = {c["accession"].value: c["grounding"] for c in cands}
    assert groundings == {"DIRECT1": "rhea-reaction", "BRIDGE1": "ec"}  # both paths, deduped


def test_build_candidates_records_ec_bridge_error(monkeypatch):
    import katalistseek.core.modes as M
    def boom(ec, client=None): raise RuntimeError("uniprot down")
    monkeypatch.setattr(M, "enzymes_by_ec", boom)
    producing = [{"rhea_id": "RHEA:2", "rhea_url": "u/2", "equation": "a = b", "direction": "produces",
                  "ec": Claim("1.1.1.1", "grounded", _prov("2")), "enzymes": []}]
    cands, errors = build_candidates(producing, client=None)
    assert cands == [] and len(errors) == 1 and "1.1.1.1" in errors[0]


def _analog(cid, smiles, name="a"):
    return {"analogue": Claim(cid, "grounded", Provenance("COCONUT", cid, f"u/{cid}", "t")),
            "smiles": smiles, "name": name, "organisms": [], "block": cid}


def _rhea_producing():
    return {"query": "x", "n_matches": 1, "matches": [
        {"rhea_id": "RHEA:9", "rhea_url": "u/9", "equation": "p = analog", "direction": "produces",
         "ec": None,
         "enzymes": [{"accession": Claim("E1", "grounded", Provenance("UniProt", "E1", "u/E1", "t")),
                      "protein_name": "P", "ec": None, "organism": "E. coli", "reviewed": True}],
         "left_chebis": set(), "right_chebis": set()}]}


def test_discover_routes_bridges_to_producing_analog(monkeypatch):
    # target = phenol; one analog = benzene (high core fraction), grounds as a producer
    monkeypatch.setattr(D, "similar_molecules", lambda s, **k: {"analogues": [_analog("A1", "c1ccccc1")], "total": 1, "shown": 1})
    monkeypatch.setattr(D, "query_rhea", lambda s, client=None: _rhea_producing())
    out = D.discover_routes("Oc1ccccc1", tau=0.5)
    assert out["refused"] is False and len(out["routes"]) == 1
    r = out["routes"][0]
    assert r["analog"].value == "A1" and r["core_fraction"] >= 0.5
    assert [c["accession"].value for c in r["candidates"]] == ["E1"]      # surrogate enzyme, grounded


def test_discover_routes_tau_gate_drops_distant_analog(monkeypatch):
    # analog shares too little of the target skeleton -> dropped before any Rhea call
    called = {"rhea": 0}
    def spy_rhea(s, client=None): called["rhea"] += 1; return _rhea_producing()
    monkeypatch.setattr(D, "similar_molecules", lambda s, **k: {"analogues": [_analog("A2", "CCO")], "total": 1, "shown": 1})
    monkeypatch.setattr(D, "query_rhea", spy_rhea)
    out = D.discover_routes("Oc1ccccc1", tau=0.5)            # ethanol vs phenol: tiny shared core
    assert out["routes"] == [] and called["rhea"] == 0        # τ gate fired before the network call


def test_discover_routes_substrate_only_is_set_aside(monkeypatch):
    consuming = {"n_matches": 1, "matches": [{"rhea_id": "RHEA:7", "rhea_url": "u/7", "equation": "analog = q",
        "direction": "consumes", "ec": None, "enzymes": [], "left_chebis": set(), "right_chebis": set()}]}
    monkeypatch.setattr(D, "similar_molecules", lambda s, **k: {"analogues": [_analog("A3", "c1ccccc1")], "total": 1, "shown": 1})
    monkeypatch.setattr(D, "query_rhea", lambda s, client=None: consuming)
    out = D.discover_routes("Oc1ccccc1", tau=0.5)
    assert out["routes"] == [] and len(out["substrate_only"]) == 1 and out["refused"] is False


def test_discover_routes_refuses_when_nothing_grounds(monkeypatch):
    monkeypatch.setattr(D, "similar_molecules", lambda s, **k: {"analogues": [_analog("A4", "c1ccccc1")], "total": 1, "shown": 1})
    monkeypatch.setattr(D, "query_rhea", lambda s, client=None: {"n_matches": 0, "matches": []})
    out = D.discover_routes("Oc1ccccc1", tau=0.5)
    assert out["routes"] == [] and out["substrate_only"] == [] and out["refused"] is True
    assert "novel" in out["message"].lower()


def test_discover_routes_propagates_coconut_error(monkeypatch):
    monkeypatch.setattr(D, "similar_molecules", lambda s, **k: {"error": "COCONUT down"})
    out = D.discover_routes("Oc1ccccc1")
    assert "error" in out


class _ClassifyLLM:
    backend = "ollama"; model = "stub"
    def __init__(self, results): self._results = results
    def respond(self, system, messages, tools, **k):
        return {"stop_reason": "tool_use", "content": [{"type": "tool_use",
                "name": "classify_transformations", "input": {"results": self._results}}]}


def _route(cid, smiles="c1ccccc1"):
    return {"analog": Claim(cid, "grounded", Provenance("COCONUT", cid, f"u/{cid}", "t")),
            "analog_smiles": smiles, "analog_name": "a", "core_fraction": 0.9,
            "delta": {"summary": "adds OH"}, "producing": [], "candidates": [], "retrieval_errors": []}


def test_triage_flags_one_step_survivors():
    routes = [_route("A1"), _route("A2")]
    llm = _ClassifyLLM([
        {"index": 0, "direction": "target_is_product", "reaction_class": "hydroxylation", "rationale": "x", "one_step": True},
        {"index": 1, "direction": "either", "reaction_class": "polymerization", "rationale": "y", "one_step": False}])
    out = D.triage_routes(routes, "Oc1ccccc1", llm=llm)
    assert out[0]["survivor"] is True and out[0]["transformation"]["reaction_class"] == "hydroxylation"
    assert out[1]["survivor"] is False


def test_triage_empty_routes_returns_empty():
    assert D.triage_routes([], "Oc1ccccc1", llm=_ClassifyLLM([])) == []
