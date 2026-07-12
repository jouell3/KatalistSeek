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
