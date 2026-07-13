from katalistseek import workers
from katalistseek.core import mode2_discovery as m2

class _H:
    def __init__(self): self.result=None; self.progress=None
    def set_result(self,v): self.result=v
    def set_progress(self,d,t): self.progress=(d,t)
    def fail(self,m): self.result={"err":m}

def test_worker_ok(monkeypatch):
    monkeypatch.setattr(m2, "candidate_substrates", lambda acc, hits, **k: {"analogues":[{"name":"A"}], "err":None})
    monkeypatch.setattr(workers, "_rhea_index", lambda: {"blocks": {}})
    h=_H(); workers.candidate_substrates_worker(h, "P1", [])
    assert h.result["payload"]["analogues"][0]["name"]=="A" and h.result["err"] is None

def test_worker_failure(monkeypatch):
    def boom(acc, hits, **k): raise RuntimeError("down")
    monkeypatch.setattr(m2, "candidate_substrates", boom)
    monkeypatch.setattr(workers, "_rhea_index", lambda: None)
    h=_H(); workers.candidate_substrates_worker(h, "P1", [])
    assert h.result["payload"] is None and "down" in h.result["err"]
