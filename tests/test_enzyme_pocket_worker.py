from katalistseek import workers


class _H:
    def __init__(self): self.result = None; self.prog = None
    def set_result(self, r): self.result = r
    def set_progress(self, a, b): self.prog = (a, b)


def test_enzyme_pocket_worker_serializes_resolved_pocket(monkeypatch):
    sentinel = object()
    monkeypatch.setattr(workers, "resolve_pocket", lambda acc: sentinel)
    monkeypatch.setattr(workers, "pocket_to_dict",
                        lambda p: {"tier": "grounded", "residues": [], "_ok": p is sentinel})
    h = _H()
    workers.enzyme_pocket_worker(h, "P41088")
    assert h.result["tier"] == "grounded" and h.result["_ok"] is True
    assert h.prog == (1, 1)


def test_enzyme_pocket_worker_failure_safe(monkeypatch):
    def boom(acc): raise RuntimeError("down")
    monkeypatch.setattr(workers, "resolve_pocket", boom)
    h = _H()
    workers.enzyme_pocket_worker(h, "P41088")
    assert "err" in h.result and "RuntimeError" in h.result["err"]
