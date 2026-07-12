# tests/test_substrate_scope_ui.py
from streamlit.testing.v1 import AppTest
from katalistseek import ui_jobs


def _seed_substrate_job(rhea, rows, skipped=None):
    key = (ui_jobs.session_id(), f"substrate::{rhea}")
    ui_jobs._JOBS[key] = {"status": "done", "target": "SEED", "progress": {"done": 1, "total": 1},
                          "error": None,
                          "result": {"rows": rows, "seed_rhea": ["RHEA:1"],
                                     "skipped": skipped or [], "err": None}}


def test_substrate_table_renders_with_drift(monkeypatch):
    def script():
        import streamlit as st
        from katalistseek import ui_jobs
        rhea = "enzyme:P0"
        key = (ui_jobs.session_id(), f"substrate::{rhea}")
        ui_jobs._JOBS[key] = {"status": "done", "target": "P0",
                              "progress": {"done": 1, "total": 1}, "error": None,
                              "result": {"rows": [
                                  {"accession": "P0", "organism": "Org S", "reactions": [
                                      {"rhea_id": "RHEA:1", "equation": "a = b", "ec": "5.5.1.6"}],
                                   "drift": "seed", "is_seed": True},
                                  {"accession": "P9", "organism": "Org D", "reactions": [
                                      {"rhea_id": "RHEA:9", "equation": "x = y", "ec": "3.2.1.1"}],
                                   "drift": "differs", "is_seed": False}],
                                  "seed_rhea": ["RHEA:1"], "skipped": [], "err": None}}
        from katalistseek.views import homologues
        b = {"rhea_id": rhea, "seed_accession": "P0", "ec": "5.5.1.6", "protein_name": "CHI"}
        hits = [{"accession": {"value": "P0"}, "organism": "Org S"},
                {"accession": {"value": "P9"}, "organism": "Org D"}]
        homologues._render_substrate_scope(b, hits)
    at = AppTest.from_function(script).run()
    assert not at.exception
    blob = " ".join(str(getattr(df, "value", "")) for df in at.dataframe) + \
           " ".join(m.value for m in at.markdown)
    assert "Substrate scope across the family" in " ".join(m.value for m in at.markdown)
    assert "differs" in blob and "RHEA:9" not in blob   # equation shown, not raw rhea, in the cell


def test_substrate_scope_empty_hits_renders_nothing():
    def script():
        from katalistseek.views import homologues
        homologues._render_substrate_scope({"rhea_id": "enzyme:P0", "seed_accession": "P0"}, [])
    at = AppTest.from_function(script).run()
    assert not at.exception
    assert not at.markdown        # no section header when there are no hits


def test_substrate_scope_mode1_button_gated_no_auto_fetch():
    """Mode 1 (auto=False, no job yet): header renders, a 'Show substrate scope' button is
    offered, and the fetch itself is deferred — no dataframe rendered."""
    def script():
        from katalistseek.views import homologues
        b = {"rhea_id": "RHEA:1", "seed_accession": "P0", "ec": "5.5.1.6", "protein_name": "CHI"}
        hits = [{"accession": {"value": "P0"}, "organism": "Org S"}]
        homologues._render_substrate_scope(b, hits, auto=False)
    at = AppTest.from_function(script).run()
    assert not at.exception
    assert "Substrate scope across the family" in " ".join(m.value for m in at.markdown)
    labels = [b.label.lower() for b in at.button]
    assert any("show substrate scope" in lbl for lbl in labels)
    assert not at.dataframe        # fetch deferred, nothing to show yet


def test_substrate_scope_mode2_auto_starts_job(monkeypatch):
    """Mode 2 (auto=True, no job yet): the fan-out starts immediately without a button click."""
    import katalistseek.workers as workers_mod
    monkeypatch.setattr(workers_mod, "substrate_scope_worker", lambda handle, members, seed: None)

    def script():
        import streamlit as st
        from katalistseek import ui_jobs
        from katalistseek.views import homologues
        b = {"rhea_id": "enzyme:P0", "seed_accession": "P0", "ec": "5.5.1.6",
             "protein_name": "CHI"}
        hits = [{"accession": {"value": "P0"}, "organism": "Org S"}]
        homologues._render_substrate_scope(b, hits, auto=True)
        st.session_state["_job_started"] = ui_jobs.get_job("substrate::enzyme:P0") is not None
    at = AppTest.from_function(script).run()
    assert not at.exception
    assert at.session_state["_job_started"]
