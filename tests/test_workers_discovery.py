import katalistseek.workers as W


class _Handle:
    def __init__(self): self.result = None; self.progress = None
    def set_result(self, r): self.result = r
    def set_progress(self, d, t): self.progress = (d, t)


def test_discovery_survey_worker_serializes_two_sections(monkeypatch):
    monkeypatch.setattr(W, "survey_analogs", lambda target, max_analogues=None: {
        "target": target, "section1": [{"analog_smiles": "c1ccccc1", "product_reactions": [], "substrate_reactions": []}],
        "section2": [], "refused": False, "message": "1 analog"})
    h = _Handle()
    W.discovery_survey_worker(h, "CCO", 25)
    assert h.result["section1"][0]["analog_smiles"] == "c1ccccc1"
    assert h.result["refused"] is False and h.progress == (1, 1)


def test_discovery_survey_worker_raise_becomes_honest_error(monkeypatch):
    # Unlike the Phase-2/3 workers, discovery_survey_worker had NO try/except: a raise from
    # survey_analogs propagated out of the worker entirely, so start_job's wrapper marked the
    # job status="error" with result=None (fail-quiet — nothing in `result` for the view to show).
    monkeypatch.setattr(W, "survey_analogs", lambda target, max_analogues=None: (_ for _ in ()).throw(
        RuntimeError("rhea down")))
    h = _Handle()
    W.discovery_survey_worker(h, "CCO", 25)
    assert h.result is not None and "error" in h.result
    assert "rhea down" in h.result["error"]
    assert h.progress == (1, 1)


def test_reaction_opinion_worker_runs_on_default_backend(monkeypatch):
    class _LLM:
        backend = "ollama"; model = "qwen"
    monkeypatch.setattr(W, "make_llm", lambda backend=None: _LLM())
    monkeypatch.setattr(W, "reaction_compatibility", lambda llm, s, a, t: {
        "compatible": "incompatible", "confidence": "high", "rationale": "feature on the reaction centre",
        "reasoning": "", "backend": "ollama", "model": "qwen"})
    h = _Handle()
    W.discovery_reaction_opinion_worker(h, "CCO", "c1ccccc1", "CCN", "ollama")
    assert h.result["ok"] is True and h.result["compatible"] == "incompatible"
    assert h.result["backend"] == "ollama" and h.result["model"] == "qwen"


def test_reaction_opinion_worker_failure_is_friendly(monkeypatch):
    monkeypatch.setattr(W, "make_llm", lambda backend=None: (_ for _ in ()).throw(RuntimeError("ollama down")))
    h = _Handle()
    W.discovery_reaction_opinion_worker(h, "CCO", "c1ccccc1", "CCN", "ollama")
    assert h.result["ok"] is False and "unavailable" in h.result["message"]


def test_pocket_fit_worker_wraps_engine(monkeypatch):
    monkeypatch.setattr(W, "make_llm", lambda backend=None: type("L", (), {"backend": "ollama", "model": "q"})())
    monkeypatch.setattr(W, "assess_pocket_fit_one", lambda a, t, r, llm, client=None: {"ok": True, "feasible": "plausible"})
    h = _Handle()
    W.discovery_pocket_fit_worker(h, "c1ccccc1", "CCN", {"rhea_id": "RHEA:1"}, "ollama")
    assert h.result["ok"] is True and h.result["feasible"] == "plausible"


def test_precursor_worker_serializes_result(monkeypatch):
    monkeypatch.setattr(W, "make_llm", lambda backend=None: type("L", (), {"backend": "ollama", "model": "q"})())
    monkeypatch.setattr(W, "derive_and_ground_precursor",
                        lambda s, a, t, llm=None: {"ok": True, "s_prime": "CCCO", "rationale": "r",
                                                   "consistent": True,
                                                   "existence": {"natural": True, "coconut_id": "CNP1"},
                                                   "model": "q"})
    h = _Handle()
    W.discovery_precursor_worker(h, "CCO", "CC", "CCC", "ollama")
    assert h.result["ok"] is True and h.result["existence"]["coconut_id"] == "CNP1"


def test_precursor_worker_failure_is_friendly(monkeypatch):
    monkeypatch.setattr(W, "make_llm", lambda backend=None: (_ for _ in ()).throw(RuntimeError("boom")))
    h = _Handle()
    W.discovery_precursor_worker(h, "CCO", "CC", "CCC", "ollama")
    assert h.result["ok"] is False and "unavailable" in h.result["message"]
