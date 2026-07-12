from streamlit.testing.v1 import AppTest
from katalistseek import ui_jobs


def _seed_lit(acc, term, narrow, payload):
    q = f"{term}||{narrow}"
    key = (ui_jobs.session_id(), f"litsearch::{acc}::{q}")
    ui_jobs._JOBS[key] = {"status": "done", "target": q, "progress": {"done": 1, "total": 1},
                          "error": None, "result": {"payload": payload, "err": None}}


def test_literature_results_render_and_prefill():
    def script():
        import streamlit as st
        from katalistseek import ui_jobs
        acc, term, narrow = "P41088", "Chalcone--flavanone isomerase 1", ""
        q = f"{term}||{narrow}"
        ui_jobs._JOBS[(ui_jobs.session_id(), f"litsearch::{acc}::{q}")] = {
            "status": "done", "target": q, "progress": {"done": 1, "total": 1}, "error": None,
            "result": {"payload": {"hit_count": 632, "next_cursor": None, "results": [
                {"source": "MED", "id": "1", "title": "Type I chalcone isomerase",
                 "authors": "Doe J.", "journal": "J Bot", "year": "2026",
                 "abstract": "abs", "is_open_access": True,
                 "url": "https://europepmc.org/articles/PMC1"}]}, "err": None}}
        from katalistseek.views import enzyme
        enzyme._render_literature_search(term, acc)
    at = AppTest.from_function(script).run()
    assert not at.exception
    blob = " ".join(m.value for m in at.markdown) + " ".join(c.value for c in at.caption)
    assert "Type I chalcone isomerase" in blob
    assert "632" in blob                         # hit count shown
    # term box pre-filled with the protein name
    assert any(ti.value == "Chalcone--flavanone isomerase 1" for ti in at.text_input)


def test_zero_hits_shows_empty_caption():
    def script():
        from katalistseek import ui_jobs
        acc, term = "P0", "nonsense enzyme xyz"
        q = f"{term}||"
        ui_jobs._JOBS[(ui_jobs.session_id(), f"litsearch::{acc}::{q}")] = {
            "status": "done", "target": q, "progress": {"done": 1, "total": 1}, "error": None,
            "result": {"payload": {"hit_count": 0, "results": [], "next_cursor": None}, "err": None}}
        from katalistseek.views import enzyme
        enzyme._render_literature_search(term, acc)
    at = AppTest.from_function(script).run()
    assert not at.exception
    assert any("no results" in c.value.lower() or "broader" in c.value.lower() for c in at.caption)
