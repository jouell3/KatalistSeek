"""Discovery eval (deterministic, third case of the honesty harness): a novel target bridges to
a grounded producing analog and yields a cited candidate enzyme with a rationaled, confidence-graded
transfer verdict — and, under the membership-first fetch (drop-nothing), an ungrounded analog is
never discarded: it lands in `grid` instead of producing an unfounded route/survivor. Synthetic
fixtures (no real identifiers)."""
from katalistseek.core import discovery as D
import katalistseek.core.discovery as _D
from katalistseek.provenance import Claim, Provenance


def _p(src, rid): return Provenance(src, rid, f"https://ex/{rid}", "t")


def _fake_substrate(match, analog_smiles, index):
    # canned GROUNDED native substrate so transfer_feasibility reaches the LLM stub;
    # structural placeholder SMILES/ChEBI only, no recalled biological identifiers.
    return {"smiles": "c1ccccc1", "chebi": "CHEBI:SUB", "provenance": _p("Rhea", "release-1")}


def _setup(monkeypatch, *, ground=True):
    analog = {"analogue": Claim("CNPX", "grounded", _p("COCONUT", "CNPX")), "smiles": "c1ccccc1",
              "name": "surrogate-analog", "organisms": [], "block": "B"}
    monkeypatch.setattr(D, "similar_molecules", lambda s, **k: {"analogues": [analog], "total": 1, "shown": 1})
    monkeypatch.setattr(D, "load_index", lambda path=None: {})   # index=None default -> avoid live/disk load
    # CRITICAL: stub enzymes_by_ec on modes module to prevent live UniProt calls via EC-bridge
    monkeypatch.setattr("katalistseek.core.modes.enzymes_by_ec", lambda ec, client=None: [])
    if ground:
        ec = Claim("1.14.13.1", "grounded", _p("Rhea", "RHEA:100"))
        match = {"rhea_id": "RHEA:100", "rhea_url": "https://ex/RHEA:100", "equation": "x = analog",
                 "direction": "produces", "ec": ec, "left_chebis": set(), "right_chebis": set(),
                 "enzymes": [{"accession": Claim("ENZ1", "grounded", _p("UniProt", "ENZ1")),
                              "protein_name": "monooxygenase", "ec": None, "organism": "Pseudomonas", "reviewed": True}]}
        monkeypatch.setattr(D, "resolve_local", lambda s, index: {"chebi_ids": ["CHEBI:1"], "grounded": True, "provenance": None})
        monkeypatch.setattr(D, "rhea_reactions_for_chebis", lambda ids, client=None: {"molecule_chebi": "CHEBI:1", "matches": [match]})
        monkeypatch.setattr(_D, "resolve_representative_pockets",
            lambda c, **k: [{"ec": "1.14.13.1", "representative": "ENZ1", "protein_name": "monooxygenase",
                             "members": [{"accession": "ENZ1", "protein_name": "monooxygenase", "reviewed": True}],
                             "pocket": type("P", (), {"tier": "grounded", "residues": []})()}])
        monkeypatch.setattr(_D, "resolve_native_substrate", _fake_substrate)
    else:
        monkeypatch.setattr(D, "resolve_local", lambda s, index: {"chebi_ids": [], "grounded": False, "provenance": None})


class _Router:
    backend = "ollama"; model = "stub"
    def respond(self, system, messages, tools, **k):
        if tools and tools[0]["name"] == "assess_transfer":
            return {"stop_reason": "tool_use", "content": [{"type": "tool_use", "name": "assess_transfer",
                "input": {"results": [{"index": 0, "feasible": "plausible", "confidence": "medium",
                    "rationale": "pocket has room for the added hydroxyl", "pocket_features": "open hydrophobic cleft"}]}}]}
        return {"stop_reason": "tool_use", "content": [{"type": "tool_use", "name": "classify_transformations",
            "input": {"results": [{"index": 0, "direction": "target_is_product", "reaction_class": "hydroxylation",
                "rationale": "adds an OH", "one_step": True}]}}]}


def test_discovery_bridges_novel_target_to_cited_hypothesis(monkeypatch):
    _setup(monkeypatch, ground=True)
    out = D.run_discovery("Oc1ccccc1", llm=_Router())      # target treated as "novel" via the stubbed bridge
    assert out["refused"] is False and out["reasoning_error"] is None
    assert len(out["product_homologue"]) == 1
    route = out["product_homologue"][0]
    assert route["analog"].value == "CNPX" and route["core_fraction"] >= 0.5
    assert [c["accession"].value for c in route["candidates"]] == ["ENZ1"]   # cited, grounded
    verdict = route["classes"][0]["verdict"]
    assert verdict.feasible == "plausible" and verdict.confidence == "medium" and verdict.rationale
    assert verdict.claim.label == "inferred" and verdict.claim.provenance is None


def test_discovery_ungrounded_analog_goes_to_grid_not_refused(monkeypatch):
    _setup(monkeypatch, ground=False)
    out = D.run_discovery("Oc1ccccc1", llm=_Router())
    # drop-nothing: the ungrounded analog is kept in `grid`, never silently dropped or hallucinated
    # into a route; refused is only true when routes+substrate_only+grid are ALL empty.
    assert out["refused"] is False and out["product_homologue"] == [] and out["substrate_homologue"] == []
    assert len(out["grid"]) == 1 and out["grid"][0]["analog"].value == "CNPX"


def test_discovery_demotes_incidental_reaction(monkeypatch):
    from katalistseek.core import discovery as D
    import katalistseek.core.discovery as _D
    from katalistseek.provenance import Claim, Provenance
    def _c(acc, rhea, ec):
        p = Provenance("UniProt", acc, "u", "t"); ep = Provenance("Rhea", rhea, "u", "t")
        return {"accession": Claim(acc, "grounded", p), "protein_name": "P", "ec": Claim(ec, "grounded", ep),
                "organism": "x", "reviewed": True, "rhea_id": rhea, "rhea_url": "u",
                "reaction_ec": Claim(ec, "grounded", ep), "reaction_equation": "eq", "grounding": "ec"}
    analog = {"analogue": Claim("CNPX", "grounded", Provenance("COCONUT", "CNPX", "u", "t")), "smiles": "c1ccccc1",
              "name": "n", "organisms": [], "block": "B"}
    monkeypatch.setattr(D, "similar_molecules", lambda s, **k: {"analogues": [analog], "total": 1, "shown": 1})
    monkeypatch.setattr(D, "load_index", lambda path=None: {})   # index=None default -> avoid live/disk load
    monkeypatch.setattr(D, "resolve_local", lambda s, index: {"chebi_ids": ["CHEBI:1"], "grounded": True, "provenance": None})
    monkeypatch.setattr(D, "rhea_reactions_for_chebis", lambda ids, client=None: {"molecule_chebi": "CHEBI:1", "matches": [
        {"rhea_id": "RHEA:CHI", "rhea_url": "u", "equation": "eq", "direction": "produces",
         "ec": Claim("5.5.1.6", "grounded", Provenance("Rhea", "RHEA:CHI", "u", "t")), "left_chebis": set(), "right_chebis": set(),
         "enzymes": [{"accession": Claim("CHI1", "grounded", Provenance("UniProt", "CHI1", "u", "t")), "protein_name": "CHI", "ec": None, "organism": "x", "reviewed": True}]},
        {"rhea_id": "RHEA:LAC", "rhea_url": "u", "equation": "eq", "direction": "produces",
         "ec": Claim("3.2.1.108", "grounded", Provenance("Rhea", "RHEA:LAC", "u", "t")), "left_chebis": set(), "right_chebis": set(),
         "enzymes": [{"accession": Claim("LAC1", "grounded", Provenance("UniProt", "LAC1", "u", "t")), "protein_name": "lactase", "ec": None, "organism": "x", "reviewed": True}]}]})
    monkeypatch.setattr("katalistseek.core.modes.enzymes_by_ec", lambda ec, client=None: [])   # hermetic (no live EC-bridge)
    monkeypatch.setattr(_D, "resolve_representative_pockets",
        lambda c, **k: [{"ec": "5.5.1.6", "representative": "CHI1", "protein_name": "CHI", "members": [],
                         "pocket": type("P", (), {"tier": "grounded", "residues": []})()}])
    monkeypatch.setattr(_D, "resolve_native_substrate", _fake_substrate)

    class _Router:
        backend = "ollama"; model = "s"
        def respond(self, system, messages, tools, **k):
            name = tools[0]["name"]
            if name == "classify_transformations":
                return {"stop_reason": "tool_use", "content": [{"type": "tool_use", "name": name,
                    "input": {"results": [{"index": 0, "direction": "target_is_product", "reaction_class": "isomerization", "rationale": "x", "one_step": True}]}}]}
            if name == "rank_reactions":
                return {"stop_reason": "tool_use", "content": [{"type": "tool_use", "name": name, "input": {"results": [
                    {"index": 0, "tier": "on_pathway_biosynthesis", "role": "r", "rationale": "x", "on_pathway": True},
                    {"index": 1, "tier": "incidental_release", "role": "r", "rationale": "y", "on_pathway": False}]}}]}
            return {"stop_reason": "tool_use", "content": [{"type": "tool_use", "name": name,
                "input": {"results": [{"index": 0, "feasible": "plausible", "confidence": "medium", "rationale": "r", "pocket_features": "f"}]}}]}

    out = D.run_discovery("Oc1ccccc1", llm=_Router())
    route = out["product_homologue"][0]
    verdicted = [c for c in route["classes"] if c.get("verdict")]
    assert [c["representative"] for c in verdicted] == ["CHI1"]           # CHI reasoned (on_pathway)
    dem = route["demoted_classes"]
    assert dem and dem[0]["members"][0]["accession"] == "LAC1" and dem[0]["verdict"] is None   # lactase demoted, not dropped
    assert dem[0]["relevance"].tier == "incidental_release"
