import dataclasses
from katalistseek import workers
from katalistseek.core import analogues as A


class _Handle:
    def __init__(self): self.result = None; self.progress = None; self.error = None
    def set_result(self, v): self.result = v
    def set_progress(self, d, t): self.progress = (d, t)
    def fail(self, m): self.error = m


def test_blast_worker_merges_hits(monkeypatch):
    monkeypatch.setattr(workers.blast, "seq_from_accession", lambda s, client=None: "SEQ")
    monkeypatch.setattr(workers.blast, "submit_blast", lambda seq, db, client=None: f"job-{db}")
    monkeypatch.setattr(workers.blast, "blast_status", lambda j, client=None: "FINISHED")
    monkeypatch.setattr(workers.blast, "fetch_homologues",
                        lambda j, max_hits=50, seed_accession=None, client=None: [{"accession": j}])
    monkeypatch.setattr(workers.blast, "merge_homologues", lambda a, b: a + b)
    h = _Handle(); workers.blast_worker(h, "P1")
    assert h.result["sp_err"] is None and len(h.result["hits"]) == 2


def test_analogue_reason_worker_fills_transformations(monkeypatch):
    monkeypatch.setattr(A, "similar_molecules", A._fake_similar) if hasattr(A, "_fake_similar") else None
    # build two minimal records directly
    from katalistseek.provenance import Provenance, Claim
    def rec(smi):
        prov = Provenance("COCONUT", "COCONUT:X", "u", "t")
        return A.AnalogueTransformation(Claim("X", "grounded", prov), smi, "n", None, [], [],
                                        {"summary": "d"}, None, None, "inferred")
    records = [rec("Oc1ccccc1"), rec("CC=O")]
    class _LLM:
        backend = "ollama"; model = "m"
        def respond(self, s, m, t, max_tokens=None):
            return {"stop_reason": "tool_use", "content": [{"type": "tool_use", "name": "classify_transformations",
                "input": {"results": [{"index": 0, "direction": "either", "reaction_class": "hydroxylation", "rationale": "r", "one_step": True},
                                      {"index": 1, "direction": "either", "reaction_class": "oxidation", "rationale": "r", "one_step": True}]}}]}
    monkeypatch.setattr(workers, "make_llm", lambda backend=None: _LLM())
    h = _Handle(); workers.analogue_reason_worker(h, "c1ccccc1", records, "ollama")
    classes = [r.transformation.reaction_class if r.transformation else None for r in h.result]
    assert classes == ["hydroxylation", "oxidation"] and h.progress == (2, 2)
