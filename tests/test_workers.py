import dataclasses
import json
import httpx
from katalistseek import workers
from katalistseek.core import analogues as A
from katalistseek.core import pocket as P
from katalistseek.provenance import Provenance, Claim, now_iso


class _Handle:
    def __init__(self): self.result = None; self.progress = None; self.error = None
    def set_result(self, v): self.result = v
    def set_progress(self, d, t): self.progress = (d, t)
    def fail(self, m): self.error = m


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
        def respond(self, s, m, t, max_tokens=None, tool_choice=None):
            return {"stop_reason": "tool_use", "content": [{"type": "tool_use", "name": "classify_transformations",
                "input": {"results": [{"index": 0, "direction": "either", "reaction_class": "hydroxylation", "rationale": "r", "one_step": True},
                                      {"index": 1, "direction": "either", "reaction_class": "oxidation", "rationale": "r", "one_step": True}]}}]}
    monkeypatch.setattr(workers, "make_llm", lambda backend=None: _LLM())
    h = _Handle(); workers.analogue_reason_worker(h, "c1ccccc1", records, "ollama")
    classes = [r.transformation.reaction_class if r.transformation else None for r in h.result]
    assert classes == ["hydroxylation", "oxidation"] and h.progress == (2, 2)


def test_pocket_worker_resolves_one_representative_per_ec(monkeypatch):
    def fake_resolve(acc, client=None):
        up = Provenance("UniProt", acc, f"http://u/{acc}", now_iso())
        af = Provenance("AlphaFold", acc, f"http://af/{acc}", now_iso())
        res = P.PocketResidue(59, "T", "binding", 97.0, Claim(59, "grounded", up))
        return P.Pocket(acc, "grounded", [res], Claim(f"AF-{acc}", "grounded", af), None, "ok")
    monkeypatch.setattr(P, "resolve_pocket", fake_resolve)

    prov = Provenance("UniProt", "A1", "http://u/A1", now_iso())
    cands = [
        {"accession": Claim("A1", "grounded", prov), "ec": Claim("5.5.1.6", "grounded", prov),
         "reaction_ec": None, "reviewed": True, "protein_name": "CHI"},
        {"accession": Claim("A2", "grounded", prov), "ec": Claim("5.5.1.6", "grounded", prov),
         "reaction_ec": None, "reviewed": False, "protein_name": "CHI-b"},
        {"accession": Claim("G1", "grounded", prov), "ec": Claim("3.2.1.108", "grounded", prov),
         "reaction_ec": None, "reviewed": True, "protein_name": "glyc"},
    ]
    h = _Handle()
    workers.pocket_worker(h, cands)

    assert isinstance(h.result, list) and len(h.result) == 2   # one group per EC class
    by_ec = {g["ec"]: g for g in h.result}
    assert by_ec["5.5.1.6"]["pocket"]["tier"] == "grounded"
    assert by_ec["5.5.1.6"]["pocket"]["residues"][0]["role"] == "binding"  # plain dict, serialized
    assert by_ec["5.5.1.6"]["representative"] == "A1"                       # reviewed member
    json.dumps(h.result)                                                    # fully serialized, no dataclass
    assert h.progress == (2, 2)


from tests.test_relevance_eval import NARINGENIN, _CorrectLLM


def test_rank_worker_sets_serialized_result(monkeypatch):
    monkeypatch.setattr(workers, "make_llm", lambda backend=None: _CorrectLLM())

    class _H:
        def __init__(self): self.result = None; self.progress = None
        def set_result(self, v): self.result = v
        def set_progress(self, d, t): self.progress = (d, t)
    h = _H()
    workers.rank_worker(h, NARINGENIN, "ollama")
    assert h.result["reactions"][0]["relevance"]["tier"] == "on_pathway_biosynthesis"
    # serialized: accession is a plain dict, not a Claim
    assert isinstance(h.result["reactions"][0]["members"][0]["accession"], dict)


# --- cloud second-opinion worker (Task 4): advisory, key-safe ---

def test_second_opinion_worker_success(monkeypatch):
    import katalistseek.workers as W
    monkeypatch.setattr(W, "AnthropicLLM",
                        lambda *a, **k: type("L", (), {"backend": "anthropic", "model": "claude-x"})())
    monkeypatch.setattr(W, "reaction_compatibility",
        lambda llm, s, a, t: {"compatible": "incompatible", "confidence": "high",
                              "rationale": "strips the feature", "reasoning": "site overlaps"})
    class _H:
        def __init__(self): self.result = None
        def set_result(self, v): self.result = v
        def set_progress(self, d, t): pass
    h = _H()
    W.discovery_second_opinion_worker(h, "S", "A", "T")
    assert h.result["ok"] is True and h.result["compatible"] == "incompatible"
    assert h.result["model"] == "claude-x" and h.result["reasoning"] == "site overlaps"


def test_second_opinion_worker_missing_key_is_friendly(monkeypatch):
    import katalistseek.workers as W
    def _boom(*a, **k): raise RuntimeError("could not resolve authentication (no api key)")
    monkeypatch.setattr(W, "AnthropicLLM", _boom)
    class _H:
        def __init__(self): self.result = None
        def set_result(self, v): self.result = v
        def set_progress(self, d, t): pass
    h = _H()
    W.discovery_second_opinion_worker(h, "S", "A", "T")
    assert h.result["ok"] is False and "ANTHROPIC_API_KEY" in h.result["message"]


def test_blast_branch_worker_swissprot_only_success(monkeypatch):
    seen = {}
    monkeypatch.setattr(workers.blast, "seq_from_accession", lambda s, client=None: "SEQ")
    monkeypatch.setattr(workers.blast, "submit_blast",
                        lambda seq, db, client=None: seen.setdefault("db", db) or "job1")
    monkeypatch.setattr(workers.blast, "blast_status", lambda j, client=None: "FINISHED")
    monkeypatch.setattr(workers.blast, "fetch_homologues",
                        lambda j, max_hits=50, seed_accession=None, client=None: [{"accession": "H1"}])
    h = _Handle(); workers.blast_branch_worker(h, "P1")
    assert seen["db"] == "uniprotkb_swissprot"          # SwissProt-only, no TrEMBL phase
    assert h.result == {"hits": [{"accession": "H1"}], "err": None}

def test_blast_branch_worker_records_error_not_raise(monkeypatch):
    monkeypatch.setattr(workers.blast, "seq_from_accession", lambda s, client=None: "SEQ")
    monkeypatch.setattr(workers.blast, "submit_blast", lambda seq, db, client=None: "job1")
    monkeypatch.setattr(workers.blast, "blast_status", lambda j, client=None: "FAILURE")
    h = _Handle(); workers.blast_branch_worker(h, "P1")
    assert h.result["hits"] == [] and "FAILURE" in h.result["err"]

def test_blast_branch_worker_times_out(monkeypatch):
    monkeypatch.setattr(workers.blast, "seq_from_accession", lambda s, client=None: "SEQ")
    monkeypatch.setattr(workers.blast, "submit_blast", lambda seq, db, client=None: "job1")
    monkeypatch.setattr(workers.blast, "blast_status", lambda j, client=None: "RUNNING")
    monkeypatch.setattr(workers.blast, "_MAX_WAIT", -1)   # force immediate timeout, no sleep
    h = _Handle(); workers.blast_branch_worker(h, "P1")
    assert h.result["hits"] == [] and "timed out" in h.result["err"]


def test_blast_branch_worker_catches_exception_into_err(monkeypatch):
    # A raised failure (e.g. seq fetch / submit network error) must be caught into result["err"]
    # with status left done — NOT allowed to escape (which would leave the job in 'error' and make
    # start_job re-submit it on every rerun).
    def boom(*a, **k): raise RuntimeError("network down")
    monkeypatch.setattr(workers.blast, "seq_from_accession", boom)
    h = _Handle(); workers.blast_branch_worker(h, "P1")
    assert h.result["hits"] == [] and "network down" in h.result["err"]


def test_blast_branch_worker_rides_through_a_transient_status_error(monkeypatch):
    """EBI 500s on /status now and then while the job runs fine (seen live 2026-11-27).
    One blip must not end the search — the loop keeps polling."""
    calls = {"n": 0}
    def flaky_status(j, client=None):
        calls["n"] += 1
        if calls["n"] == 1:
            raise httpx.HTTPStatusError("500", request=None, response=None)
        return "FINISHED"
    monkeypatch.setattr(workers.blast, "seq_from_accession", lambda s, client=None: "SEQ")
    monkeypatch.setattr(workers.blast, "submit_blast", lambda seq, db, client=None: "job1")
    monkeypatch.setattr(workers.blast, "blast_status", flaky_status)
    monkeypatch.setattr(workers.blast, "_POLL_INTERVAL", 0)
    monkeypatch.setattr(workers.blast, "fetch_homologues",
                        lambda j, max_hits=50, seed_accession=None, client=None: [{"accession": "H1"}])
    h = _Handle(); workers.blast_branch_worker(h, "P1")
    assert h.result["err"] is None and h.result["hits"] == [{"accession": "H1"}]
    assert calls["n"] == 2        # it polled again instead of giving up
