# tests/test_analogues.py
from katalistseek.core import analogues
from katalistseek.provenance import Provenance, Claim


class _FakeLLM:
    backend = "ollama"; model = "gemma4:31b"
    def __init__(self, results): self._results = results
    def respond(self, system, messages, tools):
        return {"stop_reason": "tool_use",
                "content": [{"type": "tool_use", "name": "classify_transformations",
                             "input": {"results": self._results}}]}


def _fake_similar(*_a, **_k):
    def cl(cid):
        return Claim(cid, "grounded", Provenance("COCONUT", f"COCONUT:{cid}", f"u/{cid}", "t"))
    return {"analogues": [
        {"analogue": cl("CNP1"), "smiles": "Oc1ccccc1", "name": "phenol",
         "organisms": ["Vitis vinifera", "Homo sapiens"], "block": "B1"},
        {"analogue": cl("CNP2"), "smiles": "CC=O", "name": "acetaldehyde",
         "organisms": ["Zymomonas"], "block": "B2"}],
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


def test_orchestrator_degrades_when_reasoning_backend_fails(monkeypatch):
    monkeypatch.setattr(analogues, "similar_molecules", _fake_similar)
    class _Boom:
        backend = "ollama"; model = "gemma4:31b"
        def respond(self, *a, **k): raise RuntimeError("ollama down")
    out = analogues.analogue_transformations("c1ccccc1", llm=_Boom())
    assert out["reasoning_error"] and "ollama down" in out["reasoning_error"]
    assert all(it.transformation is None for it in out["analogues"])   # analogues still render
    assert out["shown"] == 2
