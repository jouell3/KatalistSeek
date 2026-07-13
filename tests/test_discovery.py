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


def test_discover_routes_propagates_coconut_error(monkeypatch):
    monkeypatch.setattr(D, "similar_molecules", lambda s, **k: {"error": "COCONUT down"})
    out = D.discover_routes("Oc1ccccc1")
    assert "error" in out


def _grounded(*ids):
    return lambda s, index: {"chebi_ids": list(ids) or ["CHEBI:1"], "grounded": True, "provenance": None}


def _ungrounded():
    return lambda s, index: {"chebi_ids": [], "grounded": False, "provenance": None}


def _route_out(cid, producing=True):
    """What run_one_route returns for a grounded analog (stubbed in discover_routes tests)."""
    r = {"analog": Claim(cid, "grounded", Provenance("COCONUT", cid, f"u/{cid}", "t")),
         "analog_smiles": "c1ccccc1", "analog_name": "a", "core_fraction": 0.9,
         "delta": {"summary": "s"}, "retrieval_errors": []}
    r["producing"] = [{"rhea_id": "RHEA:9", "direction": "produces"}] if producing else []
    r["candidates"] = [{"accession": _acc("E1")}] if producing else []
    return r


def test_discover_routes_grounds_producing_analog(monkeypatch):
    monkeypatch.setattr(D, "similar_molecules", lambda s, **k: {"analogues": [_analog("A1", "c1ccccc1")], "total": 1, "shown": 1})
    monkeypatch.setattr(D, "resolve_local", _grounded())
    monkeypatch.setattr(D, "run_one_route", lambda e, t, **k: _route_out("A1", producing=True))
    out = D.discover_routes("Oc1ccccc1", index={})
    assert out["refused"] is False and len(out["routes"]) == 1 and out["grid"] == []
    assert out["routes"][0]["analog"].value == "A1"


def test_discover_routes_ungrounded_goes_to_grid_not_processed(monkeypatch):
    calls = {"run": 0}
    monkeypatch.setattr(D, "similar_molecules", lambda s, **k: {"analogues": [_analog("A2", "CCO")], "total": 1, "shown": 1})
    monkeypatch.setattr(D, "resolve_local", _ungrounded())
    monkeypatch.setattr(D, "run_one_route", lambda e, t, **k: calls.__setitem__("run", calls["run"] + 1) or _route_out("A2"))
    out = D.discover_routes("Oc1ccccc1", index={})
    assert out["routes"] == [] and len(out["grid"]) == 1        # ungrounded -> grid, kept (drop-nothing)
    assert calls["run"] == 0 and out["refused"] is False        # not auto-processed; grid non-empty -> not refused


def test_discover_routes_oligomer_grounded_goes_to_grid(monkeypatch):
    calls = {"run": 0}
    monkeypatch.setattr(D, "similar_molecules", lambda s, **k: {"analogues": [_analog("A5", "c1ccccc1")], "total": 1, "shown": 1})
    monkeypatch.setattr(D, "resolve_local", _grounded())
    monkeypatch.setattr(D, "oligomer_verdict", lambda t, a: {"drop": True, "reason": "dimer", "size_ratio": 2.1, "core_repeats": 2})
    monkeypatch.setattr(D, "run_one_route", lambda e, t, **k: calls.__setitem__("run", calls["run"] + 1) or _route_out("A5"))
    out = D.discover_routes("Oc1ccccc1", index={})
    assert len(out["grid"]) == 1 and out["routes"] == [] and calls["run"] == 0   # oligomer excluded from auto


def test_discover_routes_auto_caps_at_top_n(monkeypatch):
    analogs = [_analog(f"A{i}", "c1ccccc1", name=f"a{i}") for i in range(12)]
    monkeypatch.setattr(D, "similar_molecules", lambda s, **k: {"analogues": analogs, "total": 12, "shown": 12})
    monkeypatch.setattr(D, "resolve_local", _grounded())
    calls = {"run": 0}
    monkeypatch.setattr(D, "run_one_route", lambda e, t, **k: calls.__setitem__("run", calls["run"] + 1) or _route_out(e["analog"].value))
    out = D.discover_routes("Oc1ccccc1", index={})
    assert D.AUTO_N == 10 and calls["run"] == 10               # only the top-10 auto-processed
    assert len(out["routes"]) == 10 and len(out["grid"]) == 2  # the other 2 wait in the grid


def test_discover_routes_substrate_only_aside(monkeypatch):
    monkeypatch.setattr(D, "similar_molecules", lambda s, **k: {"analogues": [_analog("A3", "c1ccccc1")], "total": 1, "shown": 1})
    monkeypatch.setattr(D, "resolve_local", _grounded())
    monkeypatch.setattr(D, "run_one_route", lambda e, t, **k: _route_out("A3", producing=False))
    out = D.discover_routes("Oc1ccccc1", index={})
    assert out["routes"] == [] and len(out["substrate_only"]) == 1 and out["refused"] is False


def test_discover_routes_refuses_only_when_no_analogs(monkeypatch):
    monkeypatch.setattr(D, "similar_molecules", lambda s, **k: {"analogues": [], "total": 0, "shown": 0})
    out = D.discover_routes("Oc1ccccc1")
    assert out["routes"] == [] and out["substrate_only"] == [] and out["grid"] == [] and out["refused"] is True
    assert "novel" in out["message"].lower()


def test_discover_routes_missing_index_all_grid(monkeypatch):
    calls = {"run": 0}
    monkeypatch.setattr(D, "similar_molecules", lambda s, **k: {"analogues": [_analog("A6", "c1ccccc1")], "total": 1, "shown": 1})
    monkeypatch.setattr(D, "load_index", lambda path=None: None)        # no cache on disk
    monkeypatch.setattr(D, "run_one_route", lambda e, t, **k: calls.__setitem__("run", calls["run"] + 1) or _route_out("A6"))
    out = D.discover_routes("Oc1ccccc1")                                # index=None -> load_index()->None->{} -> all ungrounded
    assert len(out["grid"]) == 1 and out["routes"] == [] and calls["run"] == 0 and out["refused"] is False


def _route(cid, smiles="c1ccccc1"):
    return {"analog": Claim(cid, "grounded", Provenance("COCONUT", cid, f"u/{cid}", "t")),
            "analog_smiles": smiles, "analog_name": "a", "core_fraction": 0.9,
            "delta": {"summary": "adds OH"}, "producing": [], "candidates": [], "retrieval_errors": []}


import katalistseek.core.discovery as _D


def _survivor_with_candidates():
    acc = lambda a: Claim(a, "grounded", Provenance("UniProt", a, f"u/{a}", "t"))
    ec = Claim("5.5.1.6", "grounded", Provenance("Rhea", "RHEA:9", "u/9", "t"))
    cands = [{"accession": acc("E1"), "protein_name": "P1", "ec": ec, "organism": "E. coli",
              "reviewed": True, "rhea_id": "RHEA:9", "rhea_url": "u/9", "reaction_ec": ec,
              "reaction_equation": "p = analog", "grounding": "ec"}]
    r = _route("A1"); r["candidates"] = cands; r["survivor"] = True
    r["transformation"] = {"reaction_class": "hydroxylation", "direction": "target_is_product", "rationale": "x", "one_step": True}
    r["producing"] = [{"rhea_id": "RHEA:9", "direction": "produces",
                       "left_chebis": {"CHEBI:SUB"}}]
    return r


class _TransferLLM:
    backend = "ollama"; model = "stub"
    def __init__(self, results): self._results = results
    def respond(self, system, messages, tools, **k):
        return {"stop_reason": "tool_use", "content": [{"type": "tool_use",
                "name": "assess_transfer", "input": {"results": self._results}}]}


class _FakePocket:
    def __init__(self, tier): self.tier = tier


def _fake_resolver(candidates, *, client=None, resolver=None):
    # one class, pocket tier "grounded"
    return [{"ec": "5.5.1.6", "representative": "E1", "protein_name": "P1",
             "members": [{"accession": "E1", "protein_name": "P1", "reviewed": True}],
             "pocket": _FakePocket("grounded")}]


def _fake_substrate(match, analog_smiles, index):
    return {"smiles": "c1ccccc1", "chebi": "CHEBI:SUB",
            "provenance": Provenance("Rhea", "Rhea:release-1", "u", "t")}


def _compatible_resolver(llm, substrate_smiles, analog_smiles, target_smiles):
    return {"compatible": "compatible", "confidence": "high", "rationale": "reaction site untouched"}


def test_transfer_returns_rationale_for_plausible_and_unlikely(monkeypatch):
    monkeypatch.setattr(_D, "resolve_representative_pockets", _fake_resolver)
    monkeypatch.setattr(_D, "resolve_native_substrate", _fake_substrate)
    for verdict in ("plausible", "unlikely"):
        llm = _TransferLLM([{"index": 0, "feasible": verdict, "confidence": "medium",
                             "rationale": "pocket has room", "pocket_features": "roomy hydrophobic cleft"}])
        out = _D.transfer_feasibility([_survivor_with_candidates()], "Oc1ccccc1", llm=llm, index={},
                                      compat_resolver=_compatible_resolver)
        v = out[0]["classes"][0]["verdict"]
        assert v.feasible == verdict and v.rationale                       # reason-don't-refuse
        assert v.claim.label == "inferred" and v.claim.provenance is None  # ONE RULE (the judgment)
        assert v.substrate_smiles == "c1ccccc1"                            # reasoned over the substrate
        assert v.substrate.label == "grounded" and v.substrate.provenance.source == "Rhea"


def test_transfer_caps_confidence_low_when_no_pocket(monkeypatch):
    monkeypatch.setattr(_D, "resolve_representative_pockets",
        lambda c, **k: [{"ec": "5.5.1.6", "representative": "E1", "protein_name": "P1",
                         "members": [], "pocket": _FakePocket("none")}])
    monkeypatch.setattr(_D, "resolve_native_substrate", _fake_substrate)
    llm = _TransferLLM([{"index": 0, "feasible": "plausible", "confidence": "high",
                         "rationale": "r", "pocket_features": "f"}])
    out = _D.transfer_feasibility([_survivor_with_candidates()], "Oc1ccccc1", llm=llm, index={},
                                  compat_resolver=_compatible_resolver)
    v = out[0]["classes"][0]["verdict"]
    assert v.confidence == "low" and "structural reasoning unavailable" in v.pocket_features.lower()


def test_transfer_resolves_pockets_only_for_survivors(monkeypatch):
    calls = {"n": 0}
    def spy(c, **k):
        calls["n"] += 1
        return [{"ec": "5.5.1.6", "representative": "E1", "protein_name": "P1", "members": [], "pocket": _FakePocket("grounded")}]
    monkeypatch.setattr(_D, "resolve_representative_pockets", spy)
    monkeypatch.setattr(_D, "resolve_native_substrate", _fake_substrate)
    llm = _TransferLLM([{"index": 0, "feasible": "plausible", "confidence": "medium", "rationale": "r", "pocket_features": "f"}])
    survivors = [_survivor_with_candidates()]
    _D.transfer_feasibility(survivors, "Oc1ccccc1", llm=llm, index={}, compat_resolver=_compatible_resolver)
    assert calls["n"] == 1                                                 # one survivor -> one resolve


def _producing_route(cid):
    ec = Claim("5.5.1.6", "grounded", Provenance("Rhea", "RHEA:9", "u/9", "t"))
    cand = {"accession": _acc("E1"), "protein_name": "P1", "ec": ec, "organism": "E. coli",
            "reviewed": True, "rhea_id": "RHEA:9", "rhea_url": "u/9", "reaction_ec": ec,
            "reaction_equation": "p = analog", "grounding": "ec"}
    return {"analog": Claim(cid, "grounded", Provenance("COCONUT", cid, f"u/{cid}", "t")),
            "analog_smiles": "c1ccccc1", "analog_name": "a", "core_fraction": 0.9,
            "delta": {"summary": "adds OH", "core_fraction": 0.9, "target_only": ["O"], "analogue_only": []},
            "appears_as_product": True, "appears_as_substrate": False,
            "producing": [{"rhea_id": "RHEA:9", "direction": "produces"}],
            "candidates": [cand], "retrieval_errors": []}


def test_run_discovery_end_to_end_tiers(monkeypatch):
    monkeypatch.setattr(D, "similar_molecules", lambda s, **k: {"analogues": [_analog("A1", "c1ccccc1")], "total": 1, "shown": 1})
    monkeypatch.setattr(D, "resolve_local", _grounded())
    monkeypatch.setattr(D, "run_one_route", lambda e, t, **k: _producing_route("A1"))
    monkeypatch.setattr(_D, "resolve_representative_pockets", _fake_resolver)
    monkeypatch.setattr(_D, "resolve_native_substrate", _fake_substrate)
    transfer = _TransferLLM([{"index": 0, "feasible": "plausible", "confidence": "medium", "rationale": "room", "pocket_features": "cleft"}])

    class _Router:
        backend = "ollama"; model = "stub"
        def respond(self, system, messages, tools, **k):
            if tools[0]["name"] == "assess_reaction_compatibility":
                return {"stop_reason": "tool_use", "content": [{"type": "tool_use",
                        "name": "assess_reaction_compatibility",
                        "input": {"compatible": "compatible", "confidence": "high", "rationale": "reaction site untouched"}}]}
            return transfer.respond(system, messages, tools, **k)
    out = D.run_discovery("Oc1ccccc1", llm=_Router())
    assert out["refused"] is False and out["reasoning_error"] is None
    assert len(out["product_homologue"]) == 1
    assert out["product_homologue"][0]["classes"][0]["verdict"].feasible == "plausible"


def test_run_discovery_reasoning_failure_recovers_per_call(monkeypatch):
    monkeypatch.setattr(D, "similar_molecules", lambda s, **k: {"analogues": [_analog("A1", "c1ccccc1")], "total": 1, "shown": 1})
    monkeypatch.setattr(D, "resolve_local", _grounded())
    monkeypatch.setattr(D, "run_one_route", lambda e, t, **k: _producing_route("A1"))
    monkeypatch.setattr(_D, "resolve_representative_pockets", _fake_resolver)   # isolate the LLM failure, no live network
    monkeypatch.setattr(_D, "resolve_native_substrate", _fake_substrate)
    class _Boom:
        backend = "ollama"; model = "stub"
        def respond(self, *a, **k): raise RuntimeError("llm down")
    out = D.run_discovery("Oc1ccccc1", llm=_Boom())
    # Per-call isolation: even a total LLM outage no longer sinks the molecule. Relevance and the
    # transfer pass each catch their own failure; the product homologue is recovered via the free
    # deterministic signals, every failure VISIBLY marked (not silently dropped, not silently guessed).
    assert out["reasoning_error"] is None                                   # transfer recovered -> nothing propagated
    assert out["relevance_error"] and "llm down" in out["relevance_error"]  # relevance caught its own failure
    assert len(out["product_homologue"]) == 1                              # recovered, not dumped to the grid
    assert out["substrate_homologue"] == [] and out["grid"] == []
    r0 = out["product_homologue"][0]
    assert "llm down" in r0["transfer_error"]                              # batched transfer failure marked
    rc = r0["classes"][0]["reaction_compat"]
    assert rc["reasoning_error"] == "llm down"                             # compat fell back to signals, marked
    assert rc["compatible"] in ("uncertain", "incompatible")             # deterministic gate never claims compatible


def test_classify_and_reason_routes_product_sibling_to_route_a(monkeypatch):
    import katalistseek.core.discovery as _mod
    # a product-sibling route (documented product, shares scaffold) with a producing reaction
    route = {"analog": Claim("A1", "grounded", Provenance("COCONUT", "A1", "u", "t")),
             "analog_smiles": "c1ccccc1", "analog_name": "a", "core_fraction": 0.9,
             "delta": {"core_fraction": 0.9, "target_only": ["O"], "analogue_only": []},
             "appears_as_product": True, "appears_as_substrate": False,
             "producing": [{"rhea_id": "RHEA:9", "direction": "produces", "left_chebis": {"CHEBI:S"}}],
             "candidates": [{"accession": Claim("E1", "grounded", Provenance("UniProt", "E1", "u", "t")),
                             "rhea_id": "RHEA:9", "protein_name": "p", "reviewed": True}],
             "retrieval_errors": []}
    monkeypatch.setattr(_mod, "rank_route_reactions", lambda routes, t, **k: routes)   # no relevance demotion
    monkeypatch.setattr(_mod, "transfer_feasibility", lambda survivors, t, **k: survivors)  # skip Piece B here
    out = _mod.classify_and_reason([route], [], [], "Oc1ccccc1", llm=object())
    assert [r["analog"].value for r in out["product_homologue"]] == ["A1"]
    assert out["substrate_homologue"] == []
    assert "survivors" not in out and "implausible" not in out


def test_classify_and_reason_flags_substrate_homologue(monkeypatch):
    import katalistseek.core.discovery as _mod
    # substructure analogue, no producing reaction -> Route-B flag, deferred (not processed)
    route = {"analog": Claim("B1", "grounded", Provenance("COCONUT", "B1", "u", "t")),
             "analog_smiles": "c1ccccc1", "analog_name": "b", "core_fraction": 0.8,
             "delta": {"core_fraction": 0.8, "target_only": ["C", "O"], "analogue_only": []},
             "appears_as_product": False, "appears_as_substrate": True,
             "producing": [], "candidates": [], "retrieval_errors": []}
    out = _mod.classify_and_reason([], [route], [], "Oc1ccccc1", llm=object())
    assert [r["analog"].value for r in out["substrate_homologue"]] == ["B1"]
    assert out["product_homologue"] == []


from katalistseek.core.discovery import rank_route_reactions
from katalistseek.provenance import Claim, Provenance


def _cand2(acc, rhea_id, ec):
    p = Provenance("UniProt", acc, f"u/{acc}", "t")
    ecp = Provenance("Rhea", rhea_id, f"u/{rhea_id}", "t")
    return {"accession": Claim(acc, "grounded", p), "protein_name": "P", "ec": Claim(ec, "grounded", ecp),
            "organism": "E. coli", "reviewed": True, "rhea_id": rhea_id, "rhea_url": f"u/{rhea_id}",
            "reaction_ec": Claim(ec, "grounded", ecp), "reaction_equation": f"eq {rhea_id}", "grounding": "ec"}


def _route2():
    # two reactions: RHEA:CHI (index 0) and RHEA:LAC (index 1)
    return {"analog": Claim("A1", "grounded", Provenance("COCONUT", "A1", "u", "t")),
            "analog_smiles": "c1ccccc1", "analog_name": "naringenin-ish", "core_fraction": 1.0,
            "delta": {"summary": "removes OH"},
            "producing": [{"rhea_id": "RHEA:CHI", "direction": "produces"},
                          {"rhea_id": "RHEA:LAC", "direction": "produces"}],
            "candidates": [_cand2("CHI1", "RHEA:CHI", "5.5.1.6"), _cand2("LAC1", "RHEA:LAC", "3.2.1.108")],
            "retrieval_errors": []}


class _RelevanceLLM:
    backend = "ollama"; model = "stub"
    def __init__(self, results): self._results = results
    def respond(self, system, messages, tools, **k):
        return {"stop_reason": "tool_use", "content": [{"type": "tool_use", "name": "rank_reactions",
                "input": {"results": self._results}}]}


def test_rank_route_reactions_attaches_tiers_by_rhea_id():
    llm = _RelevanceLLM([
        {"index": 0, "tier": "on_pathway_biosynthesis", "role": "ring closure", "rationale": "x", "on_pathway": True},
        {"index": 1, "tier": "incidental_release", "role": "hydrolysis", "rationale": "y", "on_pathway": False}])
    routes = rank_route_reactions([_route2()], "target", llm=llm)
    rel = routes[0]["reaction_relevance"]
    assert routes[0]["relevance_error"] is None
    assert rel["RHEA:CHI"].tier == "on_pathway_biosynthesis"
    assert rel["RHEA:LAC"].tier == "incidental_release"


def test_rank_route_reactions_degrades_on_llm_failure():
    class _Boom:
        backend = "ollama"; model = "s"
        def respond(self, *a, **k): raise RuntimeError("down")
    routes = rank_route_reactions([_route2()], "target", llm=_Boom())
    # rank_candidates catches internally and returns ranking_error; relevance map has None tiers
    assert routes[0]["relevance_error"] and all(v is None for v in routes[0]["reaction_relevance"].values())


import katalistseek.core.discovery as _D2


def test_split_route_relevant_vs_demoted():
    from katalistseek.core.relevance import ReactionRelevance
    route = _route2()
    onp = ReactionRelevance("on_pathway_biosynthesis", "r", "x", True, Claim("on_pathway_biosynthesis", "inferred", None), {})
    inc = ReactionRelevance("incidental_release", "r", "y", False, Claim("incidental_release", "inferred", None), {})
    route["reaction_relevance"] = {"RHEA:CHI": onp, "RHEA:LAC": inc}
    route["relevance_error"] = None
    _D2.split_route_by_relevance(route)
    assert [c["accession"].value for c in route["candidates_for_transfer"]] == ["CHI1"]     # relevant only
    dem = route["demoted_classes"]
    assert len(dem) == 1 and dem[0]["members"][0]["accession"] == "LAC1"
    assert dem[0]["relevance"].tier == "incidental_release" and dem[0]["verdict"] is None
    assert "not pursued" in dem[0]["note"]


def test_split_route_fallback_on_relevance_error():
    route = _route2(); route["reaction_relevance"] = {}; route["relevance_error"] = "down"
    _D2.split_route_by_relevance(route)
    assert len(route["candidates_for_transfer"]) == 2 and route["demoted_classes"] == []     # status quo, nothing demoted


def test_transfer_uses_candidates_for_transfer_when_present(monkeypatch):
    # transfer resolves pockets only for the relevant candidates it is given
    seen = {"accs": None}
    def spy(cands, **k):
        seen["accs"] = [c["accession"].value for c in cands]
        return [{"ec": "5.5.1.6", "representative": "CHI1", "protein_name": "P", "members": [], "pocket": type("P",(),{"tier":"grounded","residues":[]})()}]
    monkeypatch.setattr(_D2, "resolve_representative_pockets", spy)
    monkeypatch.setattr(_D2, "resolve_native_substrate", _fake_substrate)
    llm = _TransferLLM([{"index": 0, "feasible": "plausible", "confidence": "medium", "rationale": "r", "pocket_features": "f"}])
    route = _route2(); route["survivor"] = True
    route["candidates_for_transfer"] = [route["candidates"][0]]   # CHI only
    _D2.transfer_feasibility([route], "c1ccccc1", llm=llm, index={}, compat_resolver=_compatible_resolver)
    assert seen["accs"] == ["CHI1"]                                # lactase never resolved


def _entry(cid, smiles="c1ccccc1"):
    return {"analog": Claim(cid, "grounded", Provenance("COCONUT", cid, f"u/{cid}", "t")),
            "analog_smiles": smiles, "analog_name": "a", "core_fraction": 0.9,
            "delta": {"summary": "s"}}


def _matches(direction):
    return {"molecule_chebi": "CHEBI:1", "matches": [
        {"rhea_id": "RHEA:9", "rhea_url": "u/9", "equation": "p = analog", "direction": direction,
         "ec": None, "enzymes": [_enz("E1")], "left_chebis": set(), "right_chebis": set()}]}


def test_run_one_route_uses_local_ids_without_unichem(monkeypatch):
    called = {"variants": 0}
    monkeypatch.setattr(D, "chebi_variants", lambda s, client=None: called.__setitem__("variants", called["variants"] + 1) or [])
    monkeypatch.setattr(D, "rhea_reactions_for_chebis", lambda ids, client=None: _matches("produces"))
    route = D.run_one_route(_entry("A1"), "Oc1ccccc1", chebi_ids=["CHEBI:1"])
    assert called["variants"] == 0                              # local ids -> NO UniChem
    assert route["producing"] and route["producing"][0]["rhea_id"] == "RHEA:9"
    assert [c["accession"].value for c in route["candidates"]] == ["E1"]


def test_run_one_route_substrate_only_when_only_consumed(monkeypatch):
    monkeypatch.setattr(D, "rhea_reactions_for_chebis", lambda ids, client=None: _matches("consumes"))
    route = D.run_one_route(_entry("A2"), "Oc1ccccc1", chebi_ids=["CHEBI:1"])
    assert route["producing"] == [] and route["candidates"] == []


def test_run_one_route_live_fallback_when_ids_none(monkeypatch):
    called = {"variants": 0}
    def fake_variants(s, client=None):
        called["variants"] += 1
        return ["CHEBI:1"]
    monkeypatch.setattr(D, "chebi_variants", fake_variants)
    monkeypatch.setattr(D, "rhea_reactions_for_chebis", lambda ids, client=None: _matches("produces"))
    route = D.run_one_route(_entry("A3"), "Oc1ccccc1", chebi_ids=None)   # index-miss -> live fallback
    assert called["variants"] == 1 and route["producing"]


def test_run_one_route_none_when_ungroundable(monkeypatch):
    monkeypatch.setattr(D, "chebi_variants", lambda s, client=None: [])   # live fallback finds nothing
    assert D.run_one_route(_entry("A4"), "Oc1ccccc1", chebi_ids=None) is None


def _index_with_smiles():
    return {"provenance": {"source": "Rhea", "record_id": "Rhea:release-1",
                           "url": "https://ftp.expasy.org/x", "retrieved_at": "t"},
            "chebi_smiles": {
                "CHEBI:SCAF": "O=C(C=Cc1ccc(O)cc1)c1c(O)cc(O)cc1O",  # scaffold, ~ the analog product
                "CHEBI:CO1": "O",                                    # tiny co-substrate
                "CHEBI:CO2": "O=O"}}                                 # tiny co-substrate


def test_resolve_native_substrate_picks_scaffold_over_cosubstrates():
    match = {"rhea_id": "RHEA:9", "left_chebis": {"CHEBI:SCAF", "CHEBI:CO1", "CHEBI:CO2"}}
    analog = "O=C1CC(c2ccc(O)cc2)Oc2cc(O)cc(O)c21"   # closed flavanone (product side)
    out = D.resolve_native_substrate(match, analog, _index_with_smiles())
    assert out["chebi"] == "CHEBI:SCAF"
    assert out["smiles"] == "O=C(C=Cc1ccc(O)cc1)c1c(O)cc(O)cc1O"
    assert out["provenance"].source == "Rhea" and out["provenance"].record_id == "Rhea:release-1"


def test_resolve_native_substrate_none_when_no_concrete_smiles():
    # generic-participant edge: the left ChEBI is a class with no concrete structure in the index
    match = {"rhea_id": "RHEA:9", "left_chebis": {"CHEBI:GENERIC"}}
    assert D.resolve_native_substrate(match, "c1ccccc1", _index_with_smiles()) is None


def test_resolve_native_substrate_none_when_no_left_participants():
    assert D.resolve_native_substrate({"left_chebis": set()}, "c1ccccc1", _index_with_smiles()) is None


def test_match_for_class_maps_rep_to_producing_reaction():
    route = _route2()                                  # CHI1->RHEA:CHI, LAC1->RHEA:LAC in producing
    assert D._match_for_class(route, {"representative": "CHI1"})["rhea_id"] == "RHEA:CHI"
    assert D._match_for_class(route, {"representative": "LAC1"})["rhea_id"] == "RHEA:LAC"


def test_match_for_class_none_when_rep_absent():
    assert D._match_for_class(_route2(), {"representative": "NOPE"}) is None


def test_transfer_prompt_shows_substrate_and_delta():
    classes = [{"substrate": {"smiles": "c1ccccc1"}, "pocket": _FakePocket("grounded")}]
    prompt = _D._transfer_prompt("adds OH", classes)
    assert "adds OH" in prompt and "c1ccccc1" in prompt and "native substrate" in prompt.lower()


def test_transfer_skips_class_when_substrate_unresolvable(monkeypatch):
    monkeypatch.setattr(_D, "resolve_representative_pockets", _fake_resolver)
    monkeypatch.setattr(_D, "resolve_native_substrate", lambda *a, **k: None)   # generic-participant edge
    calls = {"llm": 0}
    class _NoCallLLM(_TransferLLM):
        def respond(self, *a, **k):
            calls["llm"] += 1
            return super().respond(*a, **k)
    out = _D.transfer_feasibility([_survivor_with_candidates()], "Oc1ccccc1",
                                  llm=_NoCallLLM([]), index={})
    c = out[0]["classes"][0]
    assert c["verdict"] is None
    assert "substrate-space fit check unavailable" in c["note"]
    assert calls["llm"] == 0                                       # no class to reason -> no LLM call


def _delta(core, target_only, analogue_only):
    return {"core_fraction": core, "target_only": target_only, "analogue_only": analogue_only}


def test_role_product_sibling_when_shares_scaffold_and_documented_product():
    # naringenin-like analogue: shares the target's scaffold, documented as a product.
    out = D.classify_analog_role(_delta(0.92, ["O"], ["O"]),
                                 appears_as_product=True, appears_as_substrate=False)
    assert out["is_product_sibling"] is True and out["role"] in ("product_sibling", "both")


def test_role_not_product_sibling_when_not_documented_product():
    # shares scaffold but never appears on a product side -> Route A cannot apply.
    out = D.classify_analog_role(_delta(0.92, ["O"], []),
                                 appears_as_product=False, appears_as_substrate=True)
    assert out["is_product_sibling"] is False


def test_role_not_product_sibling_when_scaffold_below_tau():
    # incidental small-molecule product that does NOT share the target scaffold (generality guard).
    out = D.classify_analog_role(_delta(0.20, ["C", "C", "N"], []),
                                 appears_as_product=True, appears_as_substrate=False)
    assert out["is_product_sibling"] is False


def test_role_substrate_eligible_when_positive_delta_or_substructure():
    # analogue is a substructure of the target (target = analogue + group) -> Route-B flag.
    out = D.classify_analog_role(_delta(0.80, ["C", "O"], []),   # analogue_only empty -> substructure
                                 appears_as_product=False, appears_as_substrate=True)
    assert out["is_substrate_eligible"] is True and out["role"] in ("substrate", "both")


def test_role_both_when_product_sibling_and_substrate_eligible():
    # sakuranetin vs naringenin: +methyl (positive Δ) AND product-sibling.
    out = D.classify_analog_role(_delta(0.90, ["C"], []),
                                 appears_as_product=True, appears_as_substrate=False)
    assert out["role"] == "both"
    assert out["is_product_sibling"] and out["is_substrate_eligible"]


def test_role_neither_when_no_scaffold_no_buildup():
    # not a scaffold sibling, target is smaller/equal and analogue not a substructure.
    out = D.classify_analog_role(_delta(0.20, [], ["C", "C"]),
                                 appears_as_product=True, appears_as_substrate=False)
    assert out["role"] == "neither"
    assert not out["is_product_sibling"] and not out["is_substrate_eligible"]


def test_role_rationale_is_nonempty_and_identifier_free():
    out = D.classify_analog_role(_delta(0.9, ["C"], []), appears_as_product=True, appears_as_substrate=False)
    assert out["rationale"]
    assert "EC" not in out["rationale"] and "CHEBI" not in out["rationale"].upper()


def test_run_one_route_sets_side_flags(monkeypatch):
    import katalistseek.core.discovery as _mod
    matches = [{"rhea_id": "RHEA:1", "direction": "produces", "left_chebis": {"CHEBI:S"}, "right_chebis": {"CHEBI:A"}},
               {"rhea_id": "RHEA:2", "direction": "consumes", "left_chebis": {"CHEBI:A"}, "right_chebis": {"CHEBI:X"}}]
    monkeypatch.setattr(_mod, "rhea_reactions_for_chebis", lambda ids, client=None: {"matches": matches})
    monkeypatch.setattr(_mod, "build_candidates", lambda producing, client=None: ([], []))
    entry = {"analog": Claim("A", "grounded", Provenance("COCONUT", "A", "u", "t")), "analog_smiles": "c1ccccc1",
             "analog_name": "a", "core_fraction": 0.9, "delta": {"summary": "d"}}
    route = _mod.run_one_route(entry, "Oc1ccccc1", chebi_ids=["CHEBI:A"], client=None)
    assert route["appears_as_product"] is True         # produces-direction match present
    assert route["appears_as_substrate"] is True        # consumes-direction match present


def test_run_one_route_substrate_only_flag_false_when_no_consumes(monkeypatch):
    import katalistseek.core.discovery as _mod
    matches = [{"rhea_id": "RHEA:1", "direction": "produces", "left_chebis": {"CHEBI:S"}, "right_chebis": {"CHEBI:A"}}]
    monkeypatch.setattr(_mod, "rhea_reactions_for_chebis", lambda ids, client=None: {"matches": matches})
    monkeypatch.setattr(_mod, "build_candidates", lambda producing, client=None: ([], []))
    entry = {"analog": Claim("A", "grounded", Provenance("COCONUT", "A", "u", "t")), "analog_smiles": "c1ccccc1",
             "analog_name": "a", "core_fraction": 0.9, "delta": {"summary": "d"}}
    route = _mod.run_one_route(entry, "Oc1ccccc1", chebi_ids=["CHEBI:A"], client=None)
    assert route["appears_as_product"] is True and route["appears_as_substrate"] is False


class _CompatLLM:
    backend = "ollama"; model = "stub"
    def __init__(self, verdict): self._v = verdict
    def respond(self, system, messages, tools, **k):
        return {"stop_reason": "tool_use", "content": [{"type": "tool_use",
            "name": "assess_reaction_compatibility",
            "input": {"compatible": self._v, "confidence": "high", "rationale": "r"}}]}


def test_reaction_compatibility_returns_verdict_and_is_not_steered():
    out = D.reaction_compatibility(_CompatLLM("incompatible"), "c1ccccc1", "Cc1ccccc1", "c1ccccc1")
    assert out["compatible"] == "incompatible" and out["rationale"]


def test_reaction_compatibility_prompt_has_raw_facts_not_signal_conclusions():
    seen = {}
    class _Spy(_CompatLLM):
        def respond(self, system, messages, tools, **k):
            seen["system"] = system; seen["user"] = messages[0]["content"]
            return super().respond(system, messages, tools, **k)
    # S=c1ccccc1, A=Cc1ccccc1 (adds a methyl -> honest fact is "adds 1 C"); A->T is same molecule
    # (S vs T here happens to differ by formula too, but we only assert on the two delta lines).
    D.reaction_compatibility(_Spy("uncertain"), "c1ccccc1", "Cc1ccccc1", "c1ccccc1")
    user = seen["user"].lower()
    # the three structures must still be present
    assert "c1ccccc1" in user and "cc1ccccc1" in user
    # honest net-atom-change facts (from net_atom_change), not the old MCS "shared core" language
    assert "adds 1 c" in user      # S -> A: benzene -> toluene
    assert "removes 1 c" in user   # A -> T: toluene -> benzene
    # the exact signal-A/B CONCLUSION strings, and old MCS-summary language, must never be fed to the model
    blob = (seen["system"] + seen["user"]).lower()
    for steer in ("coincides with the enzyme's reaction site",
                  "the analogue->target change is away from the reaction site",
                  "reaction centre", "reaction-centre", "overlap", "size peak",
                  "rule", "flag", "signal", "shared core"):
        assert steer not in blob


def test_reaction_compatibility_prompt_reads_rearrangement_and_removes_o_for_chi_case():
    # money-shot case: CHI native reaction is a ring closure (same formula -> "rearrangement");
    # the target modification (naringenin -> pinocembrin) removes exactly one oxygen. The fed
    # facts must read honestly, not as an MCS-derived "12 atoms changed" false alarm.
    seen = {}
    class _Spy(_CompatLLM):
        def respond(self, system, messages, tools, **k):
            seen["user"] = messages[0]["content"]
            return super().respond(system, messages, tools, **k)
    S = "O=C(/C=C/c1ccc(O)cc1)c1c(O)cc(O)cc1O"          # open chalcone (naringenin chalcone)
    A = "O=C1C[C@@H](c2ccc(O)cc2)Oc2cc(O)cc(O)c21"      # closed flavanone (naringenin)
    T = "C1[C@H](OC2=CC(=CC(=C2C1=O)O)O)C3=CC=CC=C3"    # pinocembrin
    D.reaction_compatibility(_Spy("uncertain"), S, A, T)
    user = seen["user"].lower()
    assert "rearrangement" in user     # S -> A
    assert "removes 1 o" in user       # A -> T


# --- Task 4: wire the reaction-compatibility pass into transfer_feasibility ---

def test_transfer_demotes_on_signal_verdict_not_llm(monkeypatch):
    # The GATE is the deterministic signals, not the LLM. Signals fire (overlap) -> demote,
    # even though the advisory LLM says compatible; the pocket LLM is never reached.
    monkeypatch.setattr(_D, "resolve_representative_pockets", _fake_resolver)
    monkeypatch.setattr(_D, "resolve_native_substrate", _fake_substrate)
    monkeypatch.setattr(_D, "reaction_centre_overlap", lambda s, a, t: {"overlap": True})
    monkeypatch.setattr(_D, "delta_direction_peak", lambda s, a, t: {"peak": False})
    calls = {"pocket_llm": 0}
    class _NoCallLLM(_TransferLLM):
        def respond(self, *a, **k):
            calls["pocket_llm"] += 1
            return super().respond(*a, **k)
    out = _D.transfer_feasibility([_survivor_with_candidates()], "Oc1ccccc1",
                                  llm=_NoCallLLM([]), index={}, compat_resolver=_compatible_resolver)
    c = out[0]["classes"][0]
    assert c["verdict"] is None
    assert c["note"].startswith("reaction-incompatible")
    assert calls["pocket_llm"] == 0                                # demoted before pocket reasoning
    assert c["reaction_compat"]["disagrees"] is True              # LLM (compatible) vs signals (incompatible)


def test_transfer_compatible_class_proceeds_to_pocket_reasoning(monkeypatch):
    monkeypatch.setattr(_D, "resolve_representative_pockets", _fake_resolver)
    monkeypatch.setattr(_D, "resolve_native_substrate", _fake_substrate)
    monkeypatch.setattr(_D, "reaction_centre_overlap", lambda s, a, t: {"overlap": False})
    monkeypatch.setattr(_D, "delta_direction_peak", lambda s, a, t: {"peak": False})
    llm = _TransferLLM([{"index": 0, "feasible": "plausible", "confidence": "medium",
                         "rationale": "pocket has room", "pocket_features": "roomy hydrophobic cleft"}])
    out = _D.transfer_feasibility([_survivor_with_candidates()], "Oc1ccccc1",
                                  llm=llm, index={}, compat_resolver=_compatible_resolver)
    c = out[0]["classes"][0]
    assert c["verdict"].feasible == "plausible" and c["verdict"].rationale   # normal pocket verdict


def test_transfer_attaches_reaction_compat_signals_to_class(monkeypatch):
    monkeypatch.setattr(_D, "resolve_representative_pockets", _fake_resolver)
    monkeypatch.setattr(_D, "resolve_native_substrate", _fake_substrate)
    llm = _TransferLLM([{"index": 0, "feasible": "plausible", "confidence": "medium", "rationale": "r", "pocket_features": "f"}])
    out = _D.transfer_feasibility([_survivor_with_candidates()], "Oc1ccccc1",
                                  llm=llm, index={}, compat_resolver=_compatible_resolver)
    c = out[0]["classes"][0]
    rc = c["reaction_compat"]
    assert rc["compatible"] == "compatible" and rc["confidence"] == "high" and rc["rationale"]
    assert set(rc["signals"]) == {"reaction_centre_overlap", "delta_direction_peak", "heteroatom_swap"}
    assert isinstance(rc["signals"]["reaction_centre_overlap"], bool)
    assert isinstance(rc["signals"]["delta_direction_peak"], bool)


def test_transfer_compat_resolver_receives_substrate_analog_target(monkeypatch):
    monkeypatch.setattr(_D, "resolve_representative_pockets", _fake_resolver)
    monkeypatch.setattr(_D, "resolve_native_substrate", _fake_substrate)
    seen = {}
    def spy(llm, substrate_smiles, analog_smiles, target_smiles):
        seen["args"] = (substrate_smiles, analog_smiles, target_smiles)
        return {"compatible": "compatible", "confidence": "high", "rationale": "ok"}
    llm = _TransferLLM([{"index": 0, "feasible": "plausible", "confidence": "medium", "rationale": "r", "pocket_features": "f"}])
    _D.transfer_feasibility([_survivor_with_candidates()], "Oc1ccccc1", llm=llm, index={}, compat_resolver=spy)
    substrate_smiles, analog_smiles, target_smiles = seen["args"]
    assert substrate_smiles == "c1ccccc1"          # native substrate resolved for the class
    assert analog_smiles == "c1ccccc1"             # route's analog_smiles
    assert target_smiles == "Oc1ccccc1"            # the discovery target


# --- signals-gate: signal_verdict + disagrees on reaction_compat (Task 1) ---

def test_compat_for_class_derives_signal_verdict_and_disagreement(monkeypatch):
    import katalistseek.core.discovery as _mod
    monkeypatch.setattr(_mod, "reaction_centre_overlap", lambda s, a, t: {"overlap": True})
    monkeypatch.setattr(_mod, "delta_direction_peak", lambda s, a, t: {"peak": False})
    llm_compat = lambda llm, s, a, t: {"compatible": "compatible", "confidence": "high", "rationale": "r"}
    rc = _mod._compat_for_class("S", "A", "T", compat=llm_compat, llm=object())
    assert rc["signal_verdict"] == "incompatible"
    assert rc["disagrees"] is True


def test_compat_for_class_agreement_not_flagged(monkeypatch):
    import katalistseek.core.discovery as _mod
    monkeypatch.setattr(_mod, "reaction_centre_overlap", lambda s, a, t: {"overlap": False})
    monkeypatch.setattr(_mod, "delta_direction_peak", lambda s, a, t: {"peak": False})
    llm_compat = lambda llm, s, a, t: {"compatible": "compatible", "confidence": "high", "rationale": "r"}
    rc = _mod._compat_for_class("S", "A", "T", compat=llm_compat, llm=object())
    assert rc["signal_verdict"] == "uncertain" and rc["disagrees"] is False   # gate no longer claims compatible


def test_compat_for_class_uncertain_signal_never_disagrees(monkeypatch):
    import katalistseek.core.discovery as _mod
    def _boom(s, a, t): raise ValueError("bad smiles")
    monkeypatch.setattr(_mod, "reaction_centre_overlap", _boom)
    llm_compat = lambda llm, s, a, t: {"compatible": "incompatible", "confidence": "low", "rationale": "r"}
    rc = _mod._compat_for_class("S", "A", "T", compat=llm_compat, llm=object())
    assert rc["signal_verdict"] == "uncertain" and rc["disagrees"] is False


# --- deterministic gate at fetch time (shown instantly, before the slow LLM) ---

def test_gate_route_computes_deterministic_verdict_per_ec(monkeypatch):
    import katalistseek.core.discovery as _mod
    from katalistseek.provenance import Claim, Provenance
    def _acc(a): return Claim(a, "grounded", Provenance("UniProt", a, f"u/{a}", "t"))
    def _ecc(e): return Claim(e, "grounded", Provenance("Rhea", e, f"u/{e}", "t"))
    route = {"analog_smiles": "c1ccccc1",
             "candidates": [{"accession": _acc("P1"), "ec": _ecc("1.1.1.1"), "reaction_ec": _ecc("1.1.1.1"),
                             "protein_name": "Enz1", "reaction_equation": "S = A", "reviewed": True,
                             "rhea_id": "RHEA:1"}],
             "producing": [{"rhea_id": "RHEA:1", "left_chebis": {"CHEBI:S"}}]}
    monkeypatch.setattr(_mod, "resolve_native_substrate", lambda match, a, idx: {"smiles": "CCO"})
    monkeypatch.setattr(_mod, "reaction_centre_overlap", lambda s, a, t: {"overlap": True})
    monkeypatch.setattr(_mod, "delta_direction_peak", lambda s, a, t: {"peak": False})
    gate = _mod.gate_route(route, "Oc1ccccc1", index={})
    assert len(gate) == 1
    assert gate[0]["signal_verdict"] == "incompatible"
    assert gate[0]["ec"] == "1.1.1.1" and gate[0]["protein_name"] == "Enz1"
    assert gate[0]["note"].startswith("reaction-incompatible")
    assert gate[0]["reaction_equation"] == "S = A"


def test_gate_route_uncertain_when_substrate_unresolvable(monkeypatch):
    import katalistseek.core.discovery as _mod
    from katalistseek.provenance import Claim, Provenance
    def _acc(a): return Claim(a, "grounded", Provenance("UniProt", a, f"u/{a}", "t"))
    route = {"analog_smiles": "c1ccccc1",
             "candidates": [{"accession": _acc("P1"), "ec": None, "reaction_ec": None,
                             "protein_name": "Enz1", "reviewed": True, "rhea_id": "RHEA:1"}],
             "producing": [{"rhea_id": "RHEA:1", "left_chebis": {"CHEBI:S"}}]}
    monkeypatch.setattr(_mod, "resolve_native_substrate", lambda match, a, idx: None)   # unresolvable
    gate = _mod.gate_route(route, "Oc1ccccc1", index={})
    assert gate[0]["signal_verdict"] == "uncertain" and gate[0]["note"] is None


# --- de-batch + streaming: one reaction per LLM call, results emitted as each analogue finishes ---

def test_transfer_debatches_one_class_per_llm_call(monkeypatch):
    monkeypatch.setattr(_D, "resolve_representative_pockets", lambda c, **k: [
        {"ec": "1.1.1.1", "representative": "E1", "protein_name": "P1",
         "members": [{"accession": "E1", "protein_name": "P1", "reviewed": True}], "pocket": _FakePocket("grounded")},
        {"ec": "2.2.2.2", "representative": "E2", "protein_name": "P2",
         "members": [{"accession": "E2", "protein_name": "P2", "reviewed": True}], "pocket": _FakePocket("grounded")}])
    monkeypatch.setattr(_D, "_match_for_class", lambda route, cls: {"left_chebis": {"CHEBI:SUB"}})
    monkeypatch.setattr(_D, "resolve_native_substrate", _fake_substrate)
    monkeypatch.setattr(_D, "reaction_centre_overlap", lambda s, a, t: {"overlap": False})
    monkeypatch.setattr(_D, "delta_direction_peak", lambda s, a, t: {"peak": False})
    sizes = []
    def _tc(llm, delta, classes):
        sizes.append(len(classes))
        return {0: {"feasible": "plausible", "confidence": "medium", "rationale": "r", "pocket_features": "f"}}
    monkeypatch.setattr(_D, "_transfer_classes", _tc)
    _D.transfer_feasibility([_survivor_with_candidates()], "Oc1ccccc1",
                            llm=_TransferLLM([]), index={}, compat_resolver=_compatible_resolver)
    assert sizes == [1, 1]           # two classes -> two calls, each with exactly ONE reaction (de-batched)


def test_transfer_feasibility_streams_on_progress_per_survivor(monkeypatch):
    monkeypatch.setattr(_D, "_reason_one_survivor", lambda r, t, **k: r.__setitem__("classes", []))
    calls = []
    _D.transfer_feasibility([_survivor_with_candidates(), _survivor_with_candidates()], "T",
                            llm=_TransferLLM([]), index={}, on_progress=lambda: calls.append(1))
    assert len(calls) == 2           # one emit per analogue reasoned


def test_classify_and_reason_emits_after_relevance_before_slow_reasoning(monkeypatch):
    route = {"analog": Claim("A", "grounded", Provenance("COCONUT", "A", "u", "t")),
             "analog_smiles": "c1ccccc1", "analog_name": "A", "core_fraction": 0.9,
             "delta": {"core_fraction": 0.9, "target_only": ["O"], "analogue_only": []},
             "appears_as_product": True, "appears_as_substrate": False,
             "producing": [{"rhea_id": "RHEA:1"}], "candidates": [], "retrieval_errors": []}
    monkeypatch.setattr(_D, "rank_route_reactions", lambda routes, t, **k: routes)
    monkeypatch.setattr(_D, "split_route_by_relevance", lambda r: r)
    order = []
    def _tf(survivors, t, on_progress=None, **k):
        order.append("transfer")
        return survivors
    monkeypatch.setattr(_D, "transfer_feasibility", _tf)
    _D.classify_and_reason([route], [], [], "T", llm=object(), on_progress=lambda partial: order.append("emit"))
    assert order[0] == "emit" and "transfer" in order   # gate previews emitted BEFORE the slow reasoning


def test_survey_one_analog_splits_sides_and_scores_product_reactions(monkeypatch):
    idx = {"provenance": {"source": "Rhea", "record_id": "r", "url": "u", "retrieved_at": "t"},
           "chebi_smiles": {"CHEBI:S": "O=C(C=Cc1ccc(O)cc1)c1c(O)cc(O)cc1O",
                            "CHEBI:X": "Oc1ccccc1O", "CHEBI:CO2": "O=C=O"}}
    matches = [
        {"rhea_id": "RHEA:10", "rhea_url": "u/10", "equation": "S = A", "direction": "produces",
         "ec": None, "enzymes": [_enz("E1")],
         "left_chebis": ["CHEBI:S"], "right_chebis": ["CHEBI:A"]},
        {"rhea_id": "RHEA:11", "rhea_url": "u/11", "equation": "A = X + CO2", "direction": "consumes",
         "ec": None, "enzymes": [_enz("E2")], "left_chebis": ["CHEBI:A"],
         "right_chebis": ["CHEBI:X", "CHEBI:CO2"]},
    ]
    monkeypatch.setattr(D, "rhea_reactions_for_chebis", lambda ids, client=None: {"molecule_chebi": ids[0], "matches": matches})
    entry = {"analog": _analog("A", "c1ccccc1")["analogue"], "analog_smiles": "Oc1ccc(cc1)/C=C/C(=O)c1c(O)cc(O)cc1O",
             "analog_name": "naringenin chalcone", "core_fraction": 0.9, "delta": {"summary": "s"},
             "oligomer": {"drop": False}, "chebi_ids": ["CHEBI:A"]}
    out = D.survey_one_analog(entry, "Oc1ccc(cc1)C1CC(=O)c2c(O)cc(O)cc2O1", index=idx)
    assert len(out["product_reactions"]) == 1 and len(out["substrate_reactions"]) == 1
    pr = out["product_reactions"][0]
    assert pr["rhea_id"] == "RHEA:10"
    assert pr["substrate_smiles"] == "O=C(C=Cc1ccc(O)cc1)c1c(O)cc(O)cc1O"   # resolved native substrate
    assert pr["signal_verdict"] in ("compatible", "incompatible", "uncertain")
    sr = out["substrate_reactions"][0]
    assert sr["rhea_id"] == "RHEA:11"
    assert sr["product_smiles"] == "Oc1ccccc1O"   # largest grounded product (catechol), CO2 falls away


def test_survey_analogs_sorts_into_two_sections(monkeypatch):
    idx = {"provenance": {"source": "Rhea", "id": "r", "url": "u", "at": "t"}, "chebi_smiles": {}}
    monkeypatch.setattr(D, "load_index", lambda: idx)
    monkeypatch.setattr(D, "similar_molecules", lambda s, **k: {"analogues": [
        _analog("G", "c1ccccc1", "grounded-one"), _analog("N", "CCO", "natural-no-rxn")]})
    monkeypatch.setattr(D, "structural_delta", lambda t, s: {"core_fraction": 0.8, "summary": "d",
                                                             "mcs_smarts": "", "analogue_only": [], "target_only": []})
    monkeypatch.setattr(D, "oligomer_verdict", lambda t, s: {"drop": False})
    # G resolves locally (grounded), N does not
    monkeypatch.setattr(D, "resolve_local", lambda s, index: (
        {"chebi_ids": ["CHEBI:1"], "grounded": True, "provenance": None} if s == "c1ccccc1"
        else {"chebi_ids": [], "grounded": False, "provenance": None}))
    monkeypatch.setattr(D, "survey_one_analog", lambda e, t, index, client=None: {**e,
        "product_reactions": [{"rhea_id": "RHEA:1"}], "substrate_reactions": []})
    out = D.survey_analogs("Oc1ccc(cc1)C1CC(=O)c2c(O)cc(O)cc2O1")
    assert [c["analog_name"] for c in out["section1"]] == ["grounded-one"]
    assert [c["analog_name"] for c in out["section2"]] == ["natural-no-rxn"]
    assert out["refused"] is False


def test_survey_analogs_grounded_with_no_reaction_falls_to_section2(monkeypatch):
    idx = {"provenance": {"source": "Rhea", "id": "r", "url": "u", "at": "t"}, "chebi_smiles": {}}
    monkeypatch.setattr(D, "load_index", lambda: idx)
    monkeypatch.setattr(D, "similar_molecules", lambda s, **k: {"analogues": [_analog("G", "c1ccccc1", "g")]})
    monkeypatch.setattr(D, "structural_delta", lambda t, s: {"core_fraction": 0.8, "summary": "d",
                                                             "mcs_smarts": "", "analogue_only": [], "target_only": []})
    monkeypatch.setattr(D, "oligomer_verdict", lambda t, s: {"drop": False})
    monkeypatch.setattr(D, "resolve_local", lambda s, index: {"chebi_ids": ["CHEBI:1"], "grounded": True, "provenance": None})
    monkeypatch.setattr(D, "survey_one_analog", lambda e, t, index, client=None: {**e,
        "product_reactions": [], "substrate_reactions": []})   # grounded but Rhea returned nothing
    out = D.survey_analogs("Oc1ccc(cc1)C1CC(=O)c2c(O)cc(O)cc2O1")
    assert out["section1"] == [] and len(out["section2"]) == 1


def test_assess_pocket_fit_one_returns_scoped_verdict(monkeypatch):
    # a representative pocket with no geometry (geometry pass is best-effort and skipped when absent)
    class _Pocket:
        tier = "grounded"; residues = []; structure = None; accession = "P1"
    def _resolver(candidates, client=None, resolver=None):
        return [{"ec": "5.5.1.6", "representative": "E1", "protein_name": "CHI",
                 "reaction_equation": "S = A",
                 "members": [{"accession": "E1", "protein_name": "CHI", "reviewed": True}],
                 "pocket": _Pocket()}]
    monkeypatch.setattr(D, "resolve_representative_pockets", _resolver)
    monkeypatch.setattr(D, "_transfer_classes", lambda llm, ds, classes: {0: {
        "feasible": "plausible", "confidence": "high", "rationale": "room", "pocket_features": "cleft"}})
    monkeypatch.setattr(D, "_positive_control_one", lambda llm, s, p: {"fits": True, "rationale": "ok"})

    class _LLM: backend = "ollama"; model = "qwen"
    reaction = {"rhea_id": "RHEA:10", "rhea_url": "u/10", "equation": "S = A", "direction": "produces",
                "ec": None, "enzymes": [_enz("E1", ec="5.5.1.6")],
                "substrate_smiles": "O=C(C=Cc1ccc(O)cc1)c1c(O)cc(O)cc1O"}
    out = D.assess_pocket_fit_one("Oc1ccc(cc1)/C=C/C(=O)c1c(O)cc(O)cc1O",
                                  "Oc1ccc(cc1)C1CC(=O)c2c(O)cc(O)cc2O1", reaction, llm=_LLM(), index={})
    assert out["ok"] is True and out["feasible"] == "plausible"
    assert out["substrate_smiles"] == "O=C(C=Cc1ccc(O)cc1)c1c(O)cc(O)cc1O"
    assert out["positive_control"]["fits"] is True and out["protein_name"] == "CHI"


def test_assess_pocket_fit_one_no_candidate_is_honest(monkeypatch):
    # NB: named "no_candidate" but exercises the no-pocket honest-failure branch — the reaction
    # carries a real enzyme so build_candidates() yields a candidate and flow reaches the stubbed
    # resolver (an empty enzymes list would short-circuit at build_candidates() before the resolver
    # is ever called, producing an "enzyme" message instead of the "pocket" one asserted below).
    monkeypatch.setattr(D, "resolve_representative_pockets", lambda c, client=None, resolver=None: [])
    class _LLM: backend = "ollama"; model = "qwen"
    reaction = {"rhea_id": "RHEA:9", "rhea_url": "u", "equation": "S = A", "direction": "produces",
                "ec": None, "enzymes": [_enz("E9", ec="1.1.1.1")], "substrate_smiles": "CCO"}
    out = D.assess_pocket_fit_one("c1ccccc1", "CCN", reaction, llm=_LLM(), index={})
    assert out["ok"] is False and "pocket" in out["message"].lower()


def test_assess_pocket_fit_one_accepts_serialized_reaction(monkeypatch):
    # Reproduces the PRODUCTION path: discovery_survey_worker serializes the reaction dict via
    # discovery_to_dict (Claims -> plain {"value","label","provenance"} dicts) before
    # discovery_pocket_fit_worker hands it to assess_pocket_fit_one. Without rehydration,
    # build_candidates() does e["accession"].value on a plain dict -> AttributeError.
    from katalistseek.serialize import discovery_to_dict

    class _Pocket:
        tier = "grounded"; residues = []; structure = None; accession = "E1"

    class _LLM: backend = "ollama"; model = "q"

    monkeypatch.setattr(D, "resolve_representative_pockets", lambda c, client=None, resolver=None: [
        {"ec": "1.1.1.1", "representative": "E1", "protein_name": "X",
         "members": [{"accession": "E1", "protein_name": "X", "reviewed": True}],
         "pocket": _Pocket()}])
    monkeypatch.setattr(D, "_transfer_classes", lambda llm, ds, classes: {0: {
        "feasible": "plausible", "confidence": "high", "rationale": "r", "pocket_features": "f"}})
    monkeypatch.setattr(D, "_positive_control_one", lambda llm, s, p: None)

    reaction = {"rhea_id": "RHEA:10", "rhea_url": "u/10", "equation": "S = A", "direction": "produces",
                "ec": None, "enzymes": [_enz("E1", ec="1.1.1.1")], "substrate_smiles": "CCO"}
    serialized = discovery_to_dict(reaction)   # Claims -> {"value",...} dicts (the production shape)

    out = D.assess_pocket_fit_one("c1ccccc1", "CCN", serialized, llm=_LLM(), index={})
    assert out["ok"] is True


class _PrecLLM:
    backend = "ollama"; model = "q"
    def __init__(self, s_prime, rationale="places the extra OH away from the reaction site"):
        self._sp = s_prime; self._rat = rationale; self.calls = 0
    def respond(self, system, messages, tools, **k):
        self.calls += 1
        return {"content": [{"type": "tool_use",
                             "input": {"reasoning": "r", "s_prime": self._sp, "rationale": self._rat}}]}


def _natural(coconut_id="CNP0001", name="ethanol", organisms=("Saccharomyces cerevisiae",)):
    def _g(smi, client=None):
        return {"natural": True, "label": "natural", "coconut_id": coconut_id, "name": name,
                "organisms": list(organisms), "provenance": None}
    return _g


def test_derive_precursor_natural_and_consistent(monkeypatch):
    # S=CCO -> A=CC is "removes 1 O"; model's S'=CCCO -> T=CCC is also "removes 1 O" -> consistent.
    out = D.derive_and_ground_precursor("CCO", "CC", "CCC", llm=_PrecLLM("CCCO"), grounder=_natural())
    assert out["ok"] is True
    assert out["consistent"] is True
    assert out["existence"]["natural"] is True and out["existence"]["coconut_id"] == "CNP0001"
    assert out["s_prime"] == "CCCO"          # canonical


def test_derive_precursor_inconsistent_still_ok(monkeypatch):
    # model's S'=CCCC -> T=CCC is "removes 1 C" != "removes 1 O" -> consistent False, still ok.
    out = D.derive_and_ground_precursor("CCO", "CC", "CCC", llm=_PrecLLM("CCCC"), grounder=_natural())
    assert out["ok"] is True and out["consistent"] is False


def test_derive_precursor_not_natural(monkeypatch):
    ground = lambda smi, client=None: {"natural": False, "label": "not-natural", "provenance": None}
    out = D.derive_and_ground_precursor("CCO", "CC", "CCC", llm=_PrecLLM("CCCO"), grounder=ground)
    assert out["ok"] is True and out["existence"]["natural"] is False


def test_derive_precursor_coconut_error_is_honest(monkeypatch):
    ground = lambda smi, client=None: {"error": "COCONUT unavailable: boom"}
    out = D.derive_and_ground_precursor("CCO", "CC", "CCC", llm=_PrecLLM("CCCO"), grounder=ground)
    assert out["ok"] is False and "unavailable" in out["message"]


def test_derive_precursor_unparseable_smiles_fails_honestly(monkeypatch):
    llm = _PrecLLM("not-a-smiles!!!")
    out = D.derive_and_ground_precursor("CCO", "CC", "CCC", llm=llm, grounder=_natural())
    assert out["ok"] is False and "couldn't propose" in out["message"]
    assert llm.calls == 4                    # retried _PRECURSOR_MAX_ATTEMPTS times


def test_derive_precursor_unparseable_side_is_not_consistent(monkeypatch):
    # Final-review hardening: if the reference reaction's structures don't parse, net_atom_change
    # returns "structure unparseable" on both sides -> they'd compare EQUAL; the guard must NOT
    # report consistent=True (never overstate confidence). S' is RDKit-validated so use a bad analog.
    out = D.derive_and_ground_precursor("bad-smiles!!", "also-bad!!", "CCC",
                                        llm=_PrecLLM("CCCO"), grounder=_natural())
    assert out["ok"] is True and out["consistent"] is False


def test_derive_precursor_rejects_target_as_precursor(monkeypatch):
    # Live-smoke bug: the model returned the TARGET itself as S' (delta 0) — a meaningless "precursor".
    # A degenerate S' (identical by connectivity to S, A, or T) must be rejected + retried, ending in an
    # honest "couldn't propose" rather than showing S'==T.
    llm = _PrecLLM("CCC")   # s_prime == target T
    out = D.derive_and_ground_precursor("CCO", "CC", "CCC", llm=llm, grounder=_natural())
    assert out["ok"] is False and "couldn't propose" in out["message"]
    assert llm.calls == 4   # every attempt's degenerate S' rejected


def test_derive_precursor_rejects_analog_as_precursor(monkeypatch):
    # S' == the analog A is equally degenerate (not one step upstream of T) -> rejected -> honest fail.
    llm = _PrecLLM("CC")    # s_prime == analog A
    out = D.derive_and_ground_precursor("CCO", "CC", "CCC", llm=llm, grounder=_natural())
    assert out["ok"] is False and "couldn't propose" in out["message"]


def _idx_sub(sub_smiles):
    return {"provenance": {"source": "Rhea", "record_id": "r", "url": "u", "retrieved_at": "t"},
            "chebi_smiles": {"CHEBI:S": sub_smiles}}

def _match_produces():
    return [{"rhea_id": "RHEA:1", "rhea_url": "u/1", "equation": "S = A", "direction": "produces",
             "ec": None, "enzymes": [_enz("E1")], "left_chebis": ["CHEBI:S"], "right_chebis": ["CHEBI:A"]}]

def _entry_A():
    return {"analog": _analog("A", "CCC")["analogue"], "analog_smiles": "CCC", "analog_name": "a",
            "core_fraction": 0.9, "delta": {"summary": "s"}, "oligomer": {"drop": False}, "chebi_ids": ["CHEBI:A"]}


def test_survey_one_analog_flags_substrate_is_target(monkeypatch):
    # native substrate resolves to the TARGET itself -> the reaction consumes the target.
    monkeypatch.setattr(D, "rhea_reactions_for_chebis", lambda ids, client=None: {"molecule_chebi": ids[0], "matches": _match_produces()})
    out = D.survey_one_analog(_entry_A(), "CCO", index=_idx_sub("CCO"))   # substrate == target
    assert out["product_reactions"][0]["substrate_is_target"] is True


def test_survey_one_analog_substrate_not_target_is_false(monkeypatch):
    monkeypatch.setattr(D, "rhea_reactions_for_chebis", lambda ids, client=None: {"molecule_chebi": ids[0], "matches": _match_produces()})
    out = D.survey_one_analog(_entry_A(), "CCO", index=_idx_sub("OC(=O)c1ccccc1"))   # substrate != target
    assert out["product_reactions"][0]["substrate_is_target"] is False


def test_heteroatom_swap_detects_element_swap_only():
    from katalistseek.chem import heteroatom_swap
    assert heteroatom_swap("CN", "CO") is True      # N -> O swap (methylamine -> methanol)
    assert heteroatom_swap("CN", "C") is False       # pure loss (not a swap) -> not flagged
    assert heteroatom_swap("C", "CO") is False       # pure gain -> not flagged
    assert heteroatom_swap("CCO", "CCO") is False     # identical
    assert heteroatom_swap("bad!!", "CO") is False    # parse failure -> False, never raises


def test_signals_for_never_claims_compatible(monkeypatch):
    # No red flag from any signal -> 'uncertain' ('possible, needs confirmation'), NEVER 'compatible'.
    monkeypatch.setattr(D, "reaction_centre_overlap", lambda s, a, t: {"overlap": False})
    monkeypatch.setattr(D, "delta_direction_peak", lambda s, a, t: {"peak": False})
    monkeypatch.setattr(D, "heteroatom_swap", lambda a, t: False)
    sv, sig = D._signals_for("CCO", "CC", "CCC")
    assert sv == "uncertain"


def test_signals_for_flags_heteroatom_swap_incompatible(monkeypatch):
    monkeypatch.setattr(D, "reaction_centre_overlap", lambda s, a, t: {"overlap": False})
    monkeypatch.setattr(D, "delta_direction_peak", lambda s, a, t: {"peak": False})
    monkeypatch.setattr(D, "heteroatom_swap", lambda a, t: True)     # a heteroatom transmutation
    sv, sig = D._signals_for("CCO", "CC", "CCC")
    assert sv == "incompatible" and sig["heteroatom_swap"] is True
