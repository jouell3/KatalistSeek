from katalistseek import workers


class _H:
    def __init__(self): self.result = None; self.prog = None
    def set_result(self, r): self.result = r
    def set_progress(self, a, b): self.prog = (a, b)


def test_family_pockets_worker_sets_rows(monkeypatch):
    monkeypatch.setattr(workers, "resolve_family_pocket_descriptors",
                        lambda members, **k: [{"index": 0, "accession": "A", "descriptors": {"volume": 1.0}}])
    h = _H(); workers.family_pockets_worker(h, [{"accession": "A"}])
    assert h.result[0]["accession"] == "A" and h.prog == (1, 1)


def test_family_pockets_worker_failure_safe(monkeypatch):
    def boom(members, **k): raise RuntimeError("x")
    monkeypatch.setattr(workers, "resolve_family_pocket_descriptors", boom)
    h = _H(); workers.family_pockets_worker(h, [{"accession": "A"}])
    assert "err" in h.result and "RuntimeError" in h.result["err"]


def test_pocket_rank_worker_sets_result(monkeypatch):
    monkeypatch.setattr(workers, "make_llm", lambda backend=None: object())
    monkeypatch.setattr(workers, "rank_family_pocket_fit",
                        lambda a, n, rows, llm=None: {"ok": True, "rows": [], "skipped": [], "model": "m"})
    h = _H(); workers.pocket_rank_worker(h, "CCO", "OCC", [], "ollama")
    assert h.result["ok"] is True and h.result["model"] == "m"


def test_pocket_rank_worker_failure_safe(monkeypatch):
    def boom(backend=None): raise RuntimeError("nollm")
    monkeypatch.setattr(workers, "make_llm", boom)
    h = _H(); workers.pocket_rank_worker(h, "CCO", "OCC", [], "ollama")
    assert h.result["ok"] is False and "message" in h.result
