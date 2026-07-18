"""Backend adapter for Mode 3 (Pathways): the /jobs/pathway route + the _pathway_reshape
reshape. THE ONE RULE holds in the core (katalistseek.core.pathway_engine); this layer only
forwards/flattens what workers.pathway_worker returns -- no identifier is invented here.
(Runs in CI where fastapi is installed; skipped locally.)

Synthetic identifiers only -- no real UniProt/Rhea/ChEBI ids are hardcoded here."""
import pytest

pytest.importorskip("fastapi")   # webapp deps only in CI/deploy image -- skip locally, don't fail


def _fake_engine_result():
    return {
        "source": "rhea",
        "pathway": "Fake biosynthesis",
        "organism": "Fakus testus",
        "seed_accession": "SEED1",
        "notes": "some note",
        "error": None,
        "steps": [
            {"substrate": {"chebi": "CHEBI:1", "name": "Alpha", "smiles": "CCO"},
             "product": {"chebi": "CHEBI:2", "name": "Beta", "smiles": "CCC"},
             "enzymes": [{"accession": "E1", "name": "Enzyme One", "ec": "1.1.1.1",
                         "url": "https://www.uniprot.org/uniprotkb/E1/entry"}],
             "rhea_id": "RHEA:111", "link": "exact"},
        ],
        "branches": [
            {"substrate": {"chebi": "CHEBI:2", "name": "Beta", "smiles": "CCC"},
             "product": {"chebi": "CHEBI:3", "name": "Gamma", "smiles": "CCN"},
             "enzymes": [{"accession": "E2", "name": "Enzyme Two", "ec": None, "url": None}],
             "rhea_id": "RHEA:222", "link": "structural"},
        ],
    }


def test_pathway_reshape_keeps_steps_branches_and_link_flag():
    from webapp.backend.app.api import _pathway_reshape
    out = _pathway_reshape(_fake_engine_result())

    assert out["source"] == "rhea"
    assert out["pathway"] == "Fake biosynthesis"
    assert out["organism"] == "Fakus testus"
    assert out["seed_accession"] == "SEED1"
    assert out["notes"] == "some note"
    assert out["error"] is None

    assert len(out["steps"]) == 1
    step = out["steps"][0]
    assert step["substrate"] == {"chebi": "CHEBI:1", "name": "Alpha", "smiles": "CCO"}
    assert step["product"] == {"chebi": "CHEBI:2", "name": "Beta", "smiles": "CCC"}
    assert step["rhea_id"] == "RHEA:111"
    assert step["link"] == "exact"                              # honesty flag preserved
    assert step["enzymes"] == [{"accession": "E1", "name": "Enzyme One", "ec": "1.1.1.1",
                                "url": "https://www.uniprot.org/uniprotkb/E1/entry"}]

    assert len(out["branches"]) == 1
    branch = out["branches"][0]
    assert branch["link"] == "structural"                       # inferred link distinct from exact
    assert branch["rhea_id"] == "RHEA:222"


def test_pathway_reshape_handles_error_contract():
    from webapp.backend.app.api import _pathway_reshape
    out = _pathway_reshape({"source": "rhea", "pathway": None, "organism": None,
                            "seed_accession": None, "steps": [], "branches": [], "notes": "",
                            "error": "resolve_pathway requires seed_accession, name, or smiles."})
    assert out["error"] == "resolve_pathway requires seed_accession, name, or smiles."
    assert out["steps"] == [] and out["branches"] == []


def test_pathway_route_requires_accession_name_or_smiles():
    from fastapi.testclient import TestClient
    from webapp.backend.app.main import app
    c = TestClient(app)
    r = c.post("/api/v1/jobs/pathway", json={})
    assert r.status_code == 400
    assert "accession, name, or smiles required" in r.json()["error"]["message"]


def test_pathway_route_starts_job_and_returns_reshaped_steps(monkeypatch):
    from fastapi.testclient import TestClient
    from webapp.backend.app.main import app
    from katalistseek import workers

    def _fake_worker(handle, *, accession=None, name=None, smiles=None):
        assert accession == "SEED1"
        handle.set_result(_fake_engine_result())
    monkeypatch.setattr(workers, "pathway_worker", _fake_worker)

    c = TestClient(app)
    # No Authorization header at all -- the route must be reachable without auth (FREE, no
    # require_quota): grounded retrieval, no model call.
    created = c.post("/api/v1/jobs/pathway", json={"accession": "SEED1"})
    assert created.status_code == 200
    job_id = created.json()["job_id"]

    import time
    st = None
    for _ in range(50):
        st = c.get(f"/api/v1/jobs/{job_id}").json()
        if st["status"] in ("done", "error"):
            break
        time.sleep(0.05)
    assert st["status"] == "done"
    result = st["result"]
    assert result["source"] == "rhea"
    assert result["seed_accession"] == "SEED1"
    assert len(result["steps"]) == 1
    assert result["steps"][0]["rhea_id"] == "RHEA:111"
    assert result["steps"][0]["link"] == "exact"
    assert len(result["branches"]) == 1


def test_pathway_route_accepts_name_or_smiles_only(monkeypatch):
    from fastapi.testclient import TestClient
    from webapp.backend.app.main import app
    from katalistseek import workers

    seen = {}

    def _fake_worker(handle, *, accession=None, name=None, smiles=None):
        seen["accession"], seen["name"], seen["smiles"] = accession, name, smiles
        handle.set_result({"source": "rhea", "pathway": None, "organism": None,
                           "seed_accession": None, "steps": [], "branches": [], "notes": "",
                           "error": None})
    monkeypatch.setattr(workers, "pathway_worker", _fake_worker)

    c = TestClient(app)
    created = c.post("/api/v1/jobs/pathway", json={"name": "fake-molecule"})
    assert created.status_code == 200
    job_id = created.json()["job_id"]

    import time
    for _ in range(50):
        st = c.get(f"/api/v1/jobs/{job_id}").json()
        if st["status"] in ("done", "error"):
            break
        time.sleep(0.05)
    assert st["status"] == "done"
    assert seen == {"accession": None, "name": "fake-molecule", "smiles": None}
