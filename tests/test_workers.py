import dataclasses
import json
from katalistseek import workers
from katalistseek.core import analogues as A
from katalistseek.core import pocket as P
from katalistseek.provenance import Provenance, Claim, now_iso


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


from katalistseek import workers as W


def test_discovery_reason_worker_serializes_and_degrades(monkeypatch):
    from katalistseek.provenance import Claim, Provenance
    acc = Claim("E1", "grounded", Provenance("UniProt", "E1", "u/E1", "t"))
    route = {"analog": Claim("A1", "grounded", Provenance("COCONUT", "A1", "u", "t")),
             "analog_smiles": "c1ccccc1", "analog_name": "x", "core_fraction": 0.9,
             "delta": {"summary": "adds OH", "core_fraction": 0.9, "target_only": ["O"], "analogue_only": []},
             "appears_as_product": True, "appears_as_substrate": False,
             "producing": [{"rhea_id": "RHEA:9", "direction": "produces"}],
             "candidates": [{"accession": acc, "protein_name": "P", "rhea_id": "RHEA:9", "reviewed": True}],
             "retrieval_errors": []}
    grid = [{"analog": Claim("A9", "grounded", Provenance("COCONUT", "A9", "u/A9", "t")),
             "analog_smiles": "c1ccccc1", "analog_name": "a", "core_fraction": 0.8,
             "delta": {"summary": "s"}, "oligomer": {"drop": False, "reason": None,
             "size_ratio": 1.1, "core_repeats": 1}, "grounded": False, "chebi_ids": []}]
    fetched = {"target": "Oc1ccccc1", "routes": [route], "substrate_only": [], "grid": grid,
               "refused": False, "message": "1"}
    monkeypatch.setattr(W, "discover_routes", lambda target, **k: fetched)   # worker re-derives raw routes itself
    monkeypatch.setattr("katalistseek.core.discovery.resolve_representative_pockets",
        lambda c, **k: [{"ec": "5.5.1.6", "representative": "E1", "protein_name": "P", "members": [],
                         "pocket": type("P", (), {"tier": "grounded", "residues": []})()}])
    monkeypatch.setattr("katalistseek.core.discovery.resolve_native_substrate",
        lambda match, analog_smiles, index: {"smiles": "c1ccccc1", "chebi": "CHEBI:SUB",
                                              "provenance": Provenance("Rhea", "release-1", "u", "t")})

    class _H:
        def __init__(self): self.result = None; self.progress = None
        def set_result(self, v): self.result = v
        def set_progress(self, d, t): self.progress = (d, t)

    class _Boom:
        backend = "ollama"; model = "s"
        def respond(self, *a, **k): raise RuntimeError("down")
    monkeypatch.setattr(W, "make_llm", lambda backend=None: _Boom())
    h = _H()
    W.discovery_reason_worker(h, "Oc1ccccc1", "ollama", 15)
    # Per-call isolation: the transfer pass catches its own failure, so the product homologue is
    # recovered (via deterministic signals, marked) instead of the molecule degrading into the grid.
    assert h.result is not None and h.result["reasoning_error"] is None
    assert len(h.result["product_homologue"]) == 1 and h.result["substrate_homologue"] == []
    assert len(h.result["grid"]) == 1                             # only the original grid entry
    assert isinstance(h.result["product_homologue"][0]["analog"], dict)  # serialized, no Claim leak
    assert isinstance(h.result["grid"][0]["analog"], dict)               # serialized, no Claim leak
    assert h.result["grid"][0]["analog"]["value"] == "A9"        # grid threaded through base
    # the recovered class carries the visible failure marker (signal-fallback), not a silent guess
    rc = h.result["product_homologue"][0]["classes"][0]["reaction_compat"]
    assert rc["reasoning_error"] == "down"


def test_discovery_reason_worker_catches_discover_routes_failure(monkeypatch):
    """Verify discover_routes failure (early exception) is caught and stored with reasoning_error."""
    class _LLM:
        backend = "ollama"; model = "m"
        def respond(self, *a, **k): raise RuntimeError("should not reach")
    monkeypatch.setattr(W, "make_llm", lambda backend=None: _LLM())
    monkeypatch.setattr(W, "discover_routes", lambda target, **k: (_ for _ in ()).throw(ValueError("network error")))

    class _H:
        def __init__(self): self.result = None; self.progress = None
        def set_result(self, v): self.result = v
        def set_progress(self, d, t): self.progress = (d, t)

    h = _H()
    W.discovery_reason_worker(h, "Oc1ccccc1", "ollama", 15)
    assert h.result is not None and h.result["reasoning_error"] and "network error" in h.result["reasoning_error"]
    assert h.result["product_homologue"] == [] and h.result["substrate_homologue"] == []  # fallback result
    assert h.result["target"] == "Oc1ccccc1"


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


def test_discovery_reason_worker_demotes_incidental(monkeypatch):
    from katalistseek.provenance import Claim, Provenance
    from katalistseek.core.relevance import ReactionRelevance
    # one route, two reactions; relevance tiers CHI on_pathway, LAC incidental
    def _c(acc, rhea, ec):
        p = Provenance("UniProt", acc, "u", "t"); ep = Provenance("Rhea", rhea, "u", "t")
        return {"accession": Claim(acc, "grounded", p), "protein_name": "P", "ec": Claim(ec, "grounded", ep),
                "organism": "x", "reviewed": True, "rhea_id": rhea, "rhea_url": "u",
                "reaction_ec": Claim(ec, "grounded", ep), "reaction_equation": "eq", "grounding": "ec"}
    route = {"analog": Claim("A1", "grounded", Provenance("COCONUT", "A1", "u", "t")), "analog_smiles": "c1ccccc1",
             "analog_name": "n", "core_fraction": 1.0,
             "delta": {"summary": "d", "core_fraction": 1.0, "target_only": [], "analogue_only": []},
             "appears_as_product": True, "appears_as_substrate": False,
             "producing": [{"rhea_id": "RHEA:CHI", "direction": "produces"}, {"rhea_id": "RHEA:LAC", "direction": "produces"}],
             "candidates": [_c("CHI1", "RHEA:CHI", "5.5.1.6"), _c("LAC1", "RHEA:LAC", "3.2.1.108")], "retrieval_errors": []}
    fetched = {"target": "Oc1ccccc1", "routes": [route], "substrate_only": [], "refused": False, "message": "1"}
    monkeypatch.setattr(W, "discover_routes", lambda target, **k: fetched)
    monkeypatch.setattr("katalistseek.core.discovery.resolve_representative_pockets",
        lambda c, **k: [{"ec": "5.5.1.6", "representative": "CHI1", "protein_name": "P", "members": [],
                         "pocket": type("P",(),{"tier":"grounded","residues":[]})()}])
    # canned GROUNDED native substrate so transfer_feasibility reaches the LLM stub instead of
    # skipping the class (structural placeholder SMILES/ChEBI only, no recalled biological identifiers).
    monkeypatch.setattr("katalistseek.core.discovery.resolve_native_substrate",
        lambda match, analog_smiles, index: {"smiles": "c1ccccc1", "chebi": "CHEBI:SUB",
                                              "provenance": Provenance("Rhea", "release-1", "u", "t")})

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
            if name == "assess_reaction_compatibility":
                return {"stop_reason": "tool_use", "content": [{"type": "tool_use", "name": name,
                    "input": {"compatible": "compatible", "confidence": "high", "rationale": "compatible"}}]}
            return {"stop_reason": "tool_use", "content": [{"type": "tool_use", "name": name,
                "input": {"results": [{"index": 0, "feasible": "plausible", "confidence": "medium", "rationale": "r", "pocket_features": "f"}]}}]}
    monkeypatch.setattr(W, "make_llm", lambda backend=None: _Router())

    class _H:
        def __init__(self): self.result=None
        def set_result(self, v): self.result=v
        def set_progress(self, d, t): pass
    h = _H()
    W.discovery_reason_worker(h, "Oc1ccccc1", "ollama", 12)
    surv = h.result["product_homologue"][0]
    # CHI is the relevant class with a verdict; LAC is demoted, no verdict
    assert any(c.get("verdict") for c in surv.get("classes", []))
    assert surv["demoted_classes"] and surv["demoted_classes"][0]["members"][0]["accession"] == "LAC1"
    assert surv["demoted_classes"][0]["verdict"] is None


def test_discovery_run_one_worker_promotes_into_bucket(monkeypatch):
    import katalistseek.workers as W
    from katalistseek import ui_jobs
    route = {"analog": {"value": "G1"}, "analog_smiles": "c1ccccc1", "analog_name": "G1",
             "core_fraction": 0.9, "delta": {"summary": "s"},
             "producing": [{"rhea_id": "RHEA:9"}], "candidates": [], "retrieval_errors": [],
             "chebi_ids": ["CHEBI:1"]}
    monkeypatch.setattr(W, "make_llm", lambda backend=None: object())
    monkeypatch.setattr(W, "run_one_route", lambda entry, target, **k: route)
    monkeypatch.setattr(W, "classify_and_reason", lambda routes, sub, grid, target, **k: {
        "product_homologue": routes, "substrate_homologue": [], "grid": [], "relevance_error": None})

    class _H:
        def __init__(self): self.result = None; self.progress = None
        def set_result(self, v): self.result = v
        def set_progress(self, d, t): self.progress = (d, t)
    h = _H()
    W.discovery_run_one_worker(h, "Oc1ccccc1", "ollama", {"analog_smiles": "c1ccccc1", "chebi_ids": ["CHEBI:1"]})
    assert [r["analog_smiles"] for r in h.result["product_homologue"]] == ["c1ccccc1"]   # promoted into bucket 1
    assert h.result["substrate_homologue"] == [] and h.result["grid"] == []


def test_discovery_run_one_worker_ungroundable_stays_in_grid(monkeypatch):
    import katalistseek.workers as W
    monkeypatch.setattr(W, "make_llm", lambda backend=None: object())
    monkeypatch.setattr(W, "run_one_route", lambda entry, target, **k: None)   # ungroundable

    class _H:
        def __init__(self): self.result = None; self.progress = None
        def set_result(self, v): self.result = v
        def set_progress(self, d, t): self.progress = (d, t)
    h = _H()
    W.discovery_run_one_worker(h, "Oc1ccccc1", "ollama", {"analog": {"value": "G2"}, "analog_smiles": "CCO", "chebi_ids": []})
    assert h.result["product_homologue"] == [] and len(h.result["grid"]) == 1
    assert h.result["grid"][0]["analog_smiles"] == "CCO"     # left in the grid, not dropped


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
