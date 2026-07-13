from katalistseek import workers
from katalistseek.core import mode2_discovery as m2
from katalistseek.clients import rhea_index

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

def test_rhea_index_builds_when_missing(monkeypatch):
    built = {"n": 0}
    monkeypatch.setattr(rhea_index, "load_index", lambda *a, **k: None)   # on-disk index absent
    def _build(*a, **k):
        built["n"] += 1; return {"blocks": {"X": ["CHEBI:1"]}}
    monkeypatch.setattr(rhea_index, "build_index", _build)
    assert workers._rhea_index() == {"blocks": {"X": ["CHEBI:1"]}} and built["n"] == 1  # built once, not silent None

def test_rhea_index_build_failure_degrades_to_none(monkeypatch):
    monkeypatch.setattr(rhea_index, "load_index", lambda *a, **k: None)
    def _boom(*a, **k): raise RuntimeError("download failed")
    monkeypatch.setattr(rhea_index, "build_index", _boom)
    assert workers._rhea_index() is None                                  # graceful, no crash
