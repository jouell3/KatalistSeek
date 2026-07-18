"""Backend adapter for the Pfam domain-architecture panel: the /jobs/domains route + the
_domain_rows reshape. THE ONE RULE holds in the core; this layer only forwards/flattens what
workers.domains_worker returns. (Runs in CI where fastapi is installed; skipped locally.)

Synthetic identifiers only — no real Pfam/UniProt ids are hardcoded here."""
import pytest

pytest.importorskip("fastapi")   # webapp deps only in CI/deploy image — skip locally, don't fail


def test_domain_rows_reshape_pins_seed_and_joins_architecture():
    from webapp.backend.app.api import _domain_rows
    worker_result = {
        "err": None,
        "seed_row": {"accession": "SEED1", "organism": "(seed)", "is_seed": True,
                     "domains": [{"pfam_acc": "PFAAA", "start": 10, "end": 50},
                                 {"pfam_acc": "PFBBB", "start": 90, "end": 140}], "length": 200,
                     "provenance": {"url": "http://interpro/SEED1"}, "error": None,
                     "verdict": "seed", "missing": [], "extra": []},
        "rows": [
            {"accession": "M_SAME", "organism": "OrgA", "is_seed": False,
             "domains": [{"pfam_acc": "PFAAA"}, {"pfam_acc": "PFBBB"}],
             "provenance": {"url": "http://interpro/M_SAME"}, "error": None,
             "verdict": "identical", "missing": [], "extra": []},
            {"accession": "M_DIFF", "organism": "OrgB", "is_seed": False, "domains": [],
             "provenance": {"url": "http://interpro/M_DIFF"}, "error": None,
             "verdict": "differs", "missing": ["PFBBB"], "extra": []},
        ],
    }
    rows = _domain_rows(worker_result)
    # seed pinned first, then flagged (differs) above identical members
    assert [r["accession"] for r in rows] == ["SEED1", "M_DIFF", "M_SAME"]
    assert rows[0]["is_seed"] is True and rows[0]["verdict"] == "seed"
    assert rows[0]["architecture"] == "PFAAA (10–50) → PFBBB (90–140)"       # positions shown
    assert rows[0]["domains"][0]["start"] == 10                             # raw domains passed through
    assert rows[0]["length"] == 200                                         # protein length for the track
    # rows[1] = M_DIFF (flagged, promoted above the identical member); rows[2] = M_SAME
    assert rows[1]["architecture"] == "—"                                    # M_DIFF: empty domains
    assert rows[1]["missing"] == ["PFBBB"] and rows[1]["verdict"] == "differs"
    assert rows[2]["architecture"] == "PFAAA → PFBBB"                        # M_SAME: positionless -> bare accs
    assert rows[2]["source"] == "http://interpro/M_SAME"                     # provenance url surfaced


def test_domain_rows_handles_absent_seed_row():
    from webapp.backend.app.api import _domain_rows
    rows = _domain_rows({"err": None, "seed_row": None, "rows": []})
    assert rows == []


def test_domains_route_requires_seed_accession():
    from fastapi.testclient import TestClient
    from webapp.backend.app.main import app
    c = TestClient(app)
    r = c.post("/api/v1/jobs/domains", json={"members": [{"accession": "X"}]})   # no seed_accession
    assert r.status_code == 400
    assert "seed_accession" in r.json()["error"]["message"]   # app wraps errors as {error:{code,message}}


def test_domains_route_starts_job_and_returns_reshaped_rows(monkeypatch):
    from fastapi.testclient import TestClient
    from webapp.backend.app.main import app
    from katalistseek import workers

    def _fake_worker(handle, seed, members):
        handle.set_result({
            "err": None,
            "seed_row": {"accession": seed, "organism": "(seed)", "is_seed": True,
                         "domains": [{"pfam_acc": "PFAAA"}],
                         "provenance": {"url": f"http://interpro/{seed}"}, "error": None,
                         "verdict": "seed", "missing": [], "extra": []},
            "rows": [{"accession": (members[0]["accession"] if members else "M"), "organism": "OrgA",
                      "is_seed": False, "domains": [{"pfam_acc": "PFAAA"}],
                      "provenance": {"url": "http://interpro/M"}, "error": None,
                      "verdict": "identical", "missing": [], "extra": []}],
        })
    monkeypatch.setattr(workers, "domains_worker", _fake_worker)

    c = TestClient(app)
    created = c.post("/api/v1/jobs/domains",
                     json={"seed_accession": "SEED1", "members": [{"accession": "M", "organism": "OrgA"}]})
    assert created.status_code == 200
    job_id = created.json()["job_id"]

    import time
    for _ in range(50):
        st = c.get(f"/api/v1/jobs/{job_id}").json()
        if st["status"] in ("done", "error"):
            break
        time.sleep(0.05)
    assert st["status"] == "done"
    rows = st["result"]["rows"]
    assert [r["accession"] for r in rows] == ["SEED1", "M"]
    assert rows[0]["architecture"] == "PFAAA" and rows[0]["verdict"] == "seed"
