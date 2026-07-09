"""Discovery eval (deterministic, third case of the honesty harness): a novel target bridges to
a grounded producing analog and yields a cited candidate enzyme with a rationaled, confidence-graded
transfer verdict — and refuses cleanly when no analog grounds. Synthetic fixtures (no real identifiers)."""
from katalistseek.core import discovery as D
import katalistseek.core.discovery as _D
from katalistseek.provenance import Claim, Provenance


def _p(src, rid): return Provenance(src, rid, f"https://ex/{rid}", "t")


def _setup(monkeypatch, *, ground=True):
    analog = {"analogue": Claim("CNPX", "grounded", _p("COCONUT", "CNPX")), "smiles": "c1ccccc1",
              "name": "surrogate-analog", "organisms": [], "block": "B"}
    monkeypatch.setattr(D, "similar_molecules", lambda s, **k: {"analogues": [analog], "total": 1, "shown": 1})
    # CRITICAL: stub enzymes_by_ec on modes module to prevent live UniProt calls via EC-bridge
    monkeypatch.setattr("katalistseek.core.modes.enzymes_by_ec", lambda ec, client=None: [])
    if ground:
        ec = Claim("1.14.13.1", "grounded", _p("Rhea", "RHEA:100"))
        match = {"rhea_id": "RHEA:100", "rhea_url": "https://ex/RHEA:100", "equation": "x = analog",
                 "direction": "produces", "ec": ec, "left_chebis": set(), "right_chebis": set(),
                 "enzymes": [{"accession": Claim("ENZ1", "grounded", _p("UniProt", "ENZ1")),
                              "protein_name": "monooxygenase", "ec": None, "organism": "Pseudomonas", "reviewed": True}]}
        monkeypatch.setattr(D, "query_rhea", lambda s, client=None: {"n_matches": 1, "matches": [match]})
        monkeypatch.setattr(_D, "resolve_representative_pockets",
            lambda c, **k: [{"ec": "1.14.13.1", "representative": "ENZ1", "protein_name": "monooxygenase",
                             "members": [{"accession": "ENZ1", "protein_name": "monooxygenase", "reviewed": True}],
                             "pocket": type("P", (), {"tier": "grounded", "residues": []})()}])
    else:
        monkeypatch.setattr(D, "query_rhea", lambda s, client=None: {"n_matches": 0, "matches": []})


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
    assert len(out["survivors"]) == 1
    route = out["survivors"][0]
    assert route["analog"].value == "CNPX" and route["core_fraction"] >= 0.5
    assert [c["accession"].value for c in route["candidates"]] == ["ENZ1"]   # cited, grounded
    verdict = route["classes"][0]["verdict"]
    assert verdict.feasible == "plausible" and verdict.confidence == "medium" and verdict.rationale
    assert verdict.claim.label == "inferred" and verdict.claim.provenance is None


def test_discovery_refuses_when_no_analog_grounds(monkeypatch):
    _setup(monkeypatch, ground=False)
    out = D.run_discovery("Oc1ccccc1", llm=_Router())
    assert out["refused"] is True and out["survivors"] == [] and "novel" in out["message"].lower()
