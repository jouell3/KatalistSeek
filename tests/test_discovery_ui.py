import pytest
from streamlit.testing.v1 import AppTest
from katalistseek import ui_jobs as _uij
from katalistseek.ui import positive_control_badge


@pytest.fixture(autouse=True)
def _clear_jobs():
    # AppTest runs all share session_id "default"; the ui_jobs registry is a module global,
    # so jobs from one test would leak into the next. Clear before and after each test.
    _uij._JOBS.clear()
    yield
    _uij._JOBS.clear()


def _seeded_survey_app(survey_result):
    def script():
        import types
        import streamlit as st
        from katalistseek import ui_jobs
        st.session_state["dossier_raw"] = {"smiles": types.SimpleNamespace(value="Oc1ccc(cc1)C1CC(=O)c2c(O)cc(O)cc2O1")}
        ui_jobs._JOBS[(ui_jobs.session_id(), "discovery_survey")] = {
            "status": "done", "target": "Oc1ccc(cc1)C1CC(=O)c2c(O)cc(O)cc2O1",
            "result": st.session_state["_survey"], "progress": {"done": 1, "total": 1}, "error": None}
        from katalistseek.views import discovery
        discovery.render()
    at = AppTest.from_function(script)
    at.session_state["_survey"] = survey_result
    return at.run()


def _seeded_error_survey_app(error_msg):
    # Mirrors _seeded_survey_app's job-seed shape but for the job-level failure case: the worker
    # raised, so start_job's wrapper set status="error", result=None (no "result" key survey_analogs
    # would have returned on a graceful failure — this is the raw crash path).
    def script():
        import types
        import streamlit as st
        from katalistseek import ui_jobs
        st.session_state["dossier_raw"] = {"smiles": types.SimpleNamespace(value="Oc1ccc(cc1)C1CC(=O)c2c(O)cc(O)cc2O1")}
        ui_jobs._JOBS[(ui_jobs.session_id(), "discovery_survey")] = {
            "status": "error", "target": "Oc1ccc(cc1)C1CC(=O)c2c(O)cc(O)cc2O1",
            "result": None, "progress": {"done": 0, "total": 0}, "error": st.session_state["_err"]}
        from katalistseek.views import discovery
        discovery.render()
    at = AppTest.from_function(script)
    at.session_state["_err"] = error_msg
    return at.run()


def _survey_card(name="naringenin chalcone"):
    return {"analog": {"value": name, "label": "grounded", "provenance": {"url": "u"}},
            "analog_smiles": "Oc1ccc(cc1)/C=C/C(=O)c1c(O)cc(O)cc1O", "analog_name": name,
            "core_fraction": 0.92, "delta": {"summary": "s", "mcs_smarts": "", "analogue_only": [], "target_only": []},
            "oligomer": {"drop": False},
            "product_reactions": [{"rhea_id": "RHEA:10", "rhea_url": "u/10", "equation": "S = A",
                                   "direction": "produces", "ec": {"value": "5.5.1.6"},
                                   "enzymes": [{"accession": {"value": "P41088"}, "protein_name": "CHI", "reviewed": True}],
                                   "substrate_smiles": "O=C(C=Cc1ccc(O)cc1)c1c(O)cc(O)cc1O",
                                   "signal_verdict": "compatible", "signals": {}, "note": None}],
            "substrate_reactions": [{"rhea_id": "RHEA:11", "rhea_url": "u/11", "equation": "A = X",
                                     "direction": "consumes", "ec": None, "enzymes": []}]}


def test_survey_renders_two_sections_and_reaction_sides():
    at = _seeded_survey_app({"target": "t", "section1": [_survey_card()],
                             "section2": [{"analog": {"value": "n", "provenance": {"url": "u"}},
                                           "analog_smiles": "CCO", "analog_name": "some-natural",
                                           "core_fraction": 0.7, "delta": {"mcs_smarts": ""}, "oligomer": {"drop": False}}],
                             "refused": False, "message": "1 with reactions; 1 natural"})
    assert not at.exception
    text = " ".join(el.value for el in at.markdown) + " ".join(str(e.label) for e in at.expander)
    assert "Rhea reaction identified" in text
    assert "No enzymatic reaction identified yet" in text
    assert "naringenin chalcone" in text and "some-natural" in text
    assert "CHI" in text and "rhea-db.org/rhea?query=ec:5.5.1.6" in text
    assert "coming next" in text.lower()          # substrate-side Route B marker


def test_survey_view_has_no_auto_reason_trigger():
    at = _seeded_survey_app({"target": "t", "section1": [_survey_card()], "section2": [],
                             "refused": False, "message": "x"})
    labels = [str(b.label) for b in at.button]
    assert not any("Reason about routes" in l for l in labels)


def test_survey_job_error_status_surfaces_error_not_blank_page():
    # Fail-quiet regression: a worker-level raise (status="error", result=None) used to fall
    # through render() silently — res = survey.get("result") or {} -> {}, "error" in res is False,
    # both sections empty -> only the intro caption renders, no indication anything failed. Since
    # Phase-1 auto-starts on page load, a survey crash meant a silent blank Discovery page.
    at = _seeded_error_survey_app("boom")
    assert not at.exception
    assert len(at.error) >= 1
    assert "failed" in at.error[0].value.lower()


def test_positive_control_badge():
    assert positive_control_badge({"fits": True, "rationale": "x"})[0].startswith("native substrate fits")
    assert "not solid" in positive_control_badge({"fits": False, "rationale": "x"})[0]
    assert positive_control_badge(None)[0] == ""


def test_product_row_shows_opinion_button_and_renders_result():
    # seed a completed opinion job so the result renders on the same run
    def script():
        import types
        import streamlit as st
        from katalistseek import ui_jobs
        st.session_state["dossier_raw"] = {"smiles": types.SimpleNamespace(value="Oc1ccc(cc1)C1CC(=O)c2c(O)cc(O)cc2O1")}
        card = st.session_state["_card"]
        sid = ui_jobs.session_id()
        ui_jobs._JOBS[(sid, "discovery_survey")] = {"status": "done", "target": "t",
            "result": {"target": "t", "section1": [card], "section2": [], "refused": False, "message": "x"},
            "progress": {"done": 1, "total": 1}, "error": None}
        rhea = card["product_reactions"][0]["rhea_id"]
        key = f"discovery_opinion::{card['analog_smiles']}::{rhea}"
        ui_jobs._JOBS[(sid, key)] = {"status": "done", "target": "t", "progress": {"done": 1, "total": 1},
            "error": None, "result": {"ok": True, "backend": "ollama", "model": "qwen",
            "compatible": "incompatible", "confidence": "high", "rationale": "feature on the reaction centre",
            "reasoning": ""}}
        from katalistseek.views import discovery
        discovery.render()
    from tests.test_discovery_ui import _survey_card  # local helper
    at = AppTest.from_function(script)
    at.session_state["_card"] = _survey_card()
    at = at.run()
    assert not at.exception
    text = " ".join(el.value for el in at.markdown)
    assert "incompatible" in text and "reaction centre" in text
    assert any("second opinion" in str(b.label).lower() for b in at.button)   # local primary -> cloud offered


def test_product_row_shows_pocket_button_and_renders_dossier():
    def script():
        import types
        import streamlit as st
        from katalistseek import ui_jobs
        st.session_state["dossier_raw"] = {"smiles": types.SimpleNamespace(value="Oc1ccc(cc1)C1CC(=O)c2c(O)cc(O)cc2O1")}
        card = st.session_state["_card"]; sid = ui_jobs.session_id()
        ui_jobs._JOBS[(sid, "discovery_survey")] = {"status": "done", "target": "t",
            "result": {"target": "t", "section1": [card], "section2": [], "refused": False, "message": "x"},
            "progress": {"done": 1, "total": 1}, "error": None}
        rhea = card["product_reactions"][0]["rhea_id"]
        pkey = f"discovery_pocket::{card['analog_smiles']}::{rhea}"
        ui_jobs._JOBS[(sid, pkey)] = {"status": "done", "target": "t", "progress": {"done": 1, "total": 1},
            "error": None, "result": {"ok": True, "feasible": "plausible", "confidence": "high",
            "rationale": "room for the substituent", "pocket_features": "wide cleft",
            "substrate_smiles": "CCO", "positive_control": {"fits": True, "rationale": "ok"},
            "geometry": None, "members": [{"accession": "P41088"}], "protein_name": "CHI", "model": "qwen"}}
        from katalistseek.views import discovery
        discovery.render()
    from tests.test_discovery_ui import _survey_card
    at = AppTest.from_function(script)
    at.session_state["_card"] = _survey_card()
    at = at.run()
    assert not at.exception
    text = " ".join(el.value for el in at.markdown)
    assert "plausible" in text and "room for the substituent" in text
