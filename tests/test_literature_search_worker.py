from katalistseek import workers
from katalistseek.clients import europepmc


class _Handle:
    def __init__(self): self.result = None; self.progress = None
    def set_result(self, v): self.result = v
    def set_progress(self, d, t): self.progress = (d, t)
    def fail(self, m): self.result = {"err": m}


def test_worker_ok(monkeypatch):
    monkeypatch.setattr(europepmc, "search",
                        lambda term, **k: {"hit_count": 1, "results": [{"title": "t"}], "next_cursor": None})
    h = _Handle(); workers.literature_search_worker(h, "chalcone isomerase", narrow="x")
    assert h.result["payload"]["hit_count"] == 1 and h.result["err"] is None


def test_worker_failure_into_result(monkeypatch):
    def boom(term, **k): raise RuntimeError("epmc down")
    monkeypatch.setattr(europepmc, "search", boom)
    h = _Handle(); workers.literature_search_worker(h, "x")
    assert h.result["payload"] is None and "epmc down" in h.result["err"]
