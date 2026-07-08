# tests/test_analogues.py
from katalistseek.core import analogues as A
from katalistseek.core import analogues
from katalistseek.provenance import Provenance, Claim


class _FakeLLM:
    backend = "ollama"; model = "gemma4:31b"
    def __init__(self, results): self._results = results
    def respond(self, system, messages, tools, **kwargs):
        return {"stop_reason": "tool_use",
                "content": [{"type": "tool_use", "name": "classify_transformations",
                             "input": {"results": self._results}}]}


def _fake_similar(*_a, **_k):
    def cl(cid):
        return Claim(cid, "grounded", Provenance("COCONUT", f"COCONUT:{cid}", f"u/{cid}", "t"))
    return {"analogues": [
        {"analogue": cl("CNP1"), "smiles": "Oc1ccccc1", "name": "phenol",
         "organisms": ["Vitis vinifera", "Homo sapiens"], "block": "ISWSIDIOOBJBQZ"},
        {"analogue": cl("CNP2"), "smiles": "CC=O", "name": "acetaldehyde",
         "organisms": ["Zymomonas"], "block": "IKHGUXGNUITLKF"}],
        "total": 42, "shown": 2}


def test_orchestrator_labels_transformations_inferred_and_computes_overlap(monkeypatch):
    monkeypatch.setattr(analogues, "similar_molecules", _fake_similar)
    llm = _FakeLLM([
        {"index": 0, "direction": "target_is_product", "reaction_class": "hydroxylation",
         "rationale": "adds OH", "one_step": True},
        {"index": 1, "direction": "either", "reaction_class": "oxidation",
         "rationale": "loses H2", "one_step": True}])
    out = analogues.analogue_transformations("c1ccccc1", target_organisms=["Vitis vinifera"], llm=llm)
    items = out["analogues"]
    assert len(items) == 2
    t0 = items[0].transformation
    assert t0.reaction_class == "hydroxylation"
    assert t0.claim.label == "inferred" and t0.claim.provenance is None
    assert t0.reasoning["backend"] == "ollama" and t0.reasoning["model"] == "gemma4:31b"
    assert items[0].organism_overlap == ["Vitis vinifera"]     # intersection with target orgs
    assert items[0].label == "inferred"                        # no Rhea grounding in this task
    assert out["reasoning_error"] is None


def test_rhea_backed_analogue_is_grounded_and_first(monkeypatch):
    monkeypatch.setattr(A, "similar_molecules", _fake_similar)
    # target's Rhea reaction whose opposite side is analogue B2's structure
    monkeypatch.setattr(A, "chebi_smiles", lambda cid, client=None: "CC=O" if cid == "CHEBI:X" else None)
    matches = [{"rhea_id": "RHEA:1", "rhea_url": "u/1", "equation": "eq", "direction": "produces",
                "left_chebis": {"CHEBI:X"}, "right_chebis": set()}]
    llm = _FakeLLM([{"index": 0, "direction": "either", "reaction_class": "hydroxylation",
                     "rationale": "r", "one_step": True},
                    {"index": 1, "direction": "either", "reaction_class": "oxidation",
                     "rationale": "r", "one_step": True}])
    out = A.analogue_transformations("c1ccccc1", target_rhea_matches=matches, llm=llm)
    first = out["analogues"][0]
    assert first.smiles == "CC=O" and first.label == "grounded"
    assert first.rhea["rhea_id"] == "RHEA:1"


def test_orchestrator_degrades_when_reasoning_backend_fails(monkeypatch):
    monkeypatch.setattr(analogues, "similar_molecules", _fake_similar)
    class _Boom:
        backend = "ollama"; model = "gemma4:31b"
        def respond(self, *a, **k): raise RuntimeError("ollama down")  # noqa: already accepts **k
    out = analogues.analogue_transformations("c1ccccc1", llm=_Boom())
    assert out["reasoning_error"] and "ollama down" in out["reasoning_error"]
    assert all(it.transformation is None for it in out["analogues"])   # analogues still render
    assert out["shown"] == 2


import dataclasses


def test_fetch_analogues_populates_cards_without_transformations(monkeypatch):
    monkeypatch.setattr(A, "similar_molecules", _fake_similar)
    out = A.fetch_analogues("c1ccccc1", target_organisms=["Vitis vinifera"])
    assert out["shown"] == 2
    for a in out["analogues"]:
        assert a.transformation is None            # no reasoning in fetch
        assert isinstance(a.delta, dict)           # delta computed
        assert a.label in ("grounded", "inferred")
    assert out["analogues"][0].organism_overlap == ["Vitis vinifera"]


def test_classify_analogues_yields_indexed_transformations(monkeypatch):
    monkeypatch.setattr(A, "similar_molecules", _fake_similar)
    records = A.fetch_analogues("c1ccccc1")["analogues"]
    llm = _FakeLLM([
        {"index": 0, "direction": "either", "reaction_class": "hydroxylation", "rationale": "x", "one_step": True},
        {"index": 1, "direction": "either", "reaction_class": "oxidation", "rationale": "y", "one_step": True}])
    got = dict(A.classify_analogues(records, "c1ccccc1", llm=llm, batch_size=15))
    assert got[0].reaction_class == "hydroxylation" and got[0].claim.label == "inferred"
    assert got[1].reaction_class == "oxidation"
    assert got[0].reasoning["backend"] == "ollama"


def test_analogue_transformations_still_composes(monkeypatch):
    monkeypatch.setattr(A, "similar_molecules", _fake_similar)
    llm = _FakeLLM([{"index": 0, "direction": "either", "reaction_class": "hydroxylation", "rationale": "x", "one_step": True},
                    {"index": 1, "direction": "either", "reaction_class": "oxidation", "rationale": "y", "one_step": True}])
    out = A.analogue_transformations("c1ccccc1", llm=llm)
    assert [a.transformation.reaction_class for a in out["analogues"]] == ["hydroxylation", "oxidation"]
    assert out["reasoning_error"] is None
