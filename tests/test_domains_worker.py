import katalistseek.workers as workers


class FakeHandle:
    def __init__(self):
        self.result = None
        self.progress = None
    def set_result(self, r):
        self.result = r
    def set_progress(self, done, total):
        self.progress = (done, total)


class _FakeProv:
    """Mirrors the Provenance object domains_for_accession returns — the worker serializes it
    via .to_dict(), so the fake must expose that."""
    def __init__(self, acc):
        self.acc = acc
    def to_dict(self):
        return {"source": "InterPro", "url": f"u/{self.acc}"}


def _fake_interpro(mapping):
    """mapping: accession -> domains list, or the string 'FAIL' to simulate a fetch error."""
    def _fn(acc, client=None):
        val = mapping.get(acc)
        if val == "FAIL":
            return {"accession": acc, "domains": [], "error": "boom", "provenance": None}
        return {"accession": acc, "domains": val or [], "error": None,
                "provenance": _FakeProv(acc)}
    return _fn


def _dom(*accs):
    return [{"pfam_acc": a, "name": a, "start": i, "end": i + 1} for i, a in enumerate(accs)]


def test_worker_builds_seed_row_and_member_verdicts(monkeypatch):
    mapping = {"SEED": _dom("PFA", "PFB"),
               "M_SAME": _dom("PFA", "PFB"),
               "M_DIFF": _dom("PFA")}
    monkeypatch.setattr(workers.interpro, "domains_for_accession", _fake_interpro(mapping))
    h = FakeHandle()
    members = [{"accession": "M_SAME", "organism": "orgA"},
               {"accession": "M_DIFF", "organism": "orgB"}]
    workers.domains_worker(h, "SEED", members)
    res = h.result
    assert res["err"] is None
    assert res["seed_row"]["verdict"] == "seed"
    assert res["seed_row"]["is_seed"] is True
    verdicts = {r["accession"]: r["verdict"] for r in res["rows"]}
    assert verdicts == {"M_SAME": "identical", "M_DIFF": "differs"}
    diff_row = next(r for r in res["rows"] if r["accession"] == "M_DIFF")
    assert diff_row["missing"] == ["PFB"]
    assert diff_row["provenance"] == {"source": "InterPro", "url": "u/M_DIFF"}


def test_worker_marks_member_fetch_failure(monkeypatch):
    mapping = {"SEED": _dom("PFA"), "M_BAD": "FAIL"}
    monkeypatch.setattr(workers.interpro, "domains_for_accession", _fake_interpro(mapping))
    h = FakeHandle()
    workers.domains_worker(h, "SEED", [{"accession": "M_BAD", "organism": "o"}])
    row = h.result["rows"][0]
    assert row["verdict"] == "retrieval_failed"
    assert row["error"] == "boom"


def test_worker_top_level_failure_is_contained(monkeypatch):
    def boom(acc, client=None):
        raise RuntimeError("kaboom")
    monkeypatch.setattr(workers.interpro, "domains_for_accession", boom)
    h = FakeHandle()
    workers.domains_worker(h, "SEED", [{"accession": "M", "organism": "o"}])
    assert h.result["seed_row"] is None
    assert "kaboom" in h.result["err"]


def test_worker_empty_seed_domains_yields_no_seed_baseline(monkeypatch):
    """When the seed has no Pfam domains, comparison isn't possible — a member WITH domains
    must not be scored 'differs' against a seed that has nothing to compare against."""
    mapping = {"SEED": [], "M_HAS_DOMAINS": _dom("PFA", "PFB")}
    monkeypatch.setattr(workers.interpro, "domains_for_accession", _fake_interpro(mapping))
    h = FakeHandle()
    workers.domains_worker(h, "SEED", [{"accession": "M_HAS_DOMAINS", "organism": "orgA"}])
    row = h.result["rows"][0]
    assert row["verdict"] == "no_seed_baseline"
    assert row["missing"] == []
    assert row["extra"] == []


def test_worker_empty_seed_still_flags_own_member_fetch_failure(monkeypatch):
    """A member whose OWN fetch failed stays 'retrieval_failed' even when the seed has no
    baseline — the member's own error takes precedence over the seed's missing annotation."""
    mapping = {"SEED": [], "M_BAD": "FAIL"}
    monkeypatch.setattr(workers.interpro, "domains_for_accession", _fake_interpro(mapping))
    h = FakeHandle()
    workers.domains_worker(h, "SEED", [{"accession": "M_BAD", "organism": "o"}])
    row = h.result["rows"][0]
    assert row["verdict"] == "retrieval_failed"
    assert row["error"] == "boom"
