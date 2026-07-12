from katalistseek import workers
from katalistseek.clients import uniprot


class _Handle:
    def __init__(self): self.result = None; self.progress = None
    def set_result(self, v): self.result = v
    def set_progress(self, d, t): self.progress = (d, t)
    def fail(self, m): self.result = {"err": m}


def _rxns(mapping, acc):
    return mapping.get(acc, [])


def test_substrate_worker_flags_drift(monkeypatch):
    data = {
        "SEED": [{"rhea_id": "RHEA:1", "equation": "a = b", "ec": "5.5.1.6"}],
        "SAME": [{"rhea_id": "RHEA:1", "equation": "a = b", "ec": "5.5.1.6"}],
        "DIFF": [{"rhea_id": "RHEA:9", "equation": "x = y", "ec": "3.2.1.1"}],
        "NONE": [],
    }
    monkeypatch.setattr(uniprot, "catalytic_reactions", lambda acc, **k: _rxns(data, acc))
    members = [{"accession": "SEED", "organism": "Org S"},
               {"accession": "SAME", "organism": "Org A"},
               {"accession": "DIFF", "organism": "Org D"},
               {"accession": "NONE", "organism": "Org N"}]
    h = _Handle()
    workers.substrate_scope_worker(h, members, "SEED")
    rows = {r["accession"]: r["drift"] for r in h.result["rows"]}
    assert rows == {"SEED": "seed", "SAME": "same reaction",
                    "DIFF": "differs", "NONE": "no annotated reaction"}
    assert h.result["rows"][0]["is_seed"] is True          # seed row first
    assert h.result["err"] is None


def test_substrate_worker_skips_failing_member(monkeypatch):
    def flaky(acc, **k):
        if acc == "BAD":
            raise RuntimeError("boom")
        return [{"rhea_id": "RHEA:1", "equation": "a = b", "ec": "1"}]
    monkeypatch.setattr(uniprot, "catalytic_reactions", flaky)
    h = _Handle()
    workers.substrate_scope_worker(
        h, [{"accession": "SEED"}, {"accession": "BAD"}], "SEED")
    accs = {r["accession"] for r in h.result["rows"]}
    assert "BAD" not in accs                                # skipped, not sunk
    assert any("BAD" in s for s in h.result["skipped"])
    assert h.result["err"] is None                         # batch survived


def test_substrate_worker_top_level_failure_into_result(monkeypatch):
    def boom(acc, **k): raise RuntimeError("seed fetch down")
    monkeypatch.setattr(uniprot, "catalytic_reactions", boom)
    h = _Handle()
    workers.substrate_scope_worker(h, [{"accession": "SEED"}], "SEED")
    assert h.result["rows"] == [] and "seed fetch down" in h.result["err"]


def test_literature_worker_ok_and_failure(monkeypatch):
    monkeypatch.setattr(uniprot, "literature_refs",
                        lambda acc, **k: [{"pmid": "1", "title": "t", "journal": "j", "year": "2020"}])
    h = _Handle(); workers.literature_worker(h, "P0")
    assert h.result["refs"][0]["pmid"] == "1" and h.result["err"] is None

    def boom(acc, **k): raise RuntimeError("lit down")
    monkeypatch.setattr(uniprot, "literature_refs", boom)
    h2 = _Handle(); workers.literature_worker(h2, "P0")
    assert h2.result["refs"] == [] and "lit down" in h2.result["err"]
