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
                                     "direction": "consumes", "ec": None, "enzymes": [],
                                     "product_smiles": "Oc1ccccc1O"}]}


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
    expander_labels = " ".join(str(e.label) for e in at.expander)
    assert "where it is the substrate" in expander_labels   # per-analogue substrate expander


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


def test_product_row_shows_precursor_verdict():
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
        pkey = f"discovery_precursor::{card['analog_smiles']}::{rhea}"
        ui_jobs._JOBS[(sid, pkey)] = {"status": "done", "target": "t", "progress": {"done": 1, "total": 1},
            "error": None, "result": {"ok": True, "s_prime": "CCCO", "rationale": "extra OH off-site",
            "consistent": True, "model": "q",
            "existence": {"natural": True, "coconut_id": "CNP0001", "name": "some-precursor",
                          "organisms": ["Vitis vinifera"], "provenance": {"url": "u/CNP0001"}}}}
        from katalistseek.views import discovery
        discovery.render()
    from tests.test_discovery_ui import _survey_card
    at = AppTest.from_function(script)
    at.session_state["_card"] = _survey_card()
    at = at.run()
    assert not at.exception
    text = " ".join(el.value for el in at.markdown)
    assert "Biosynthesizable" in text and "CNP0001" in text and "Vitis vinifera" in text


def test_product_row_shows_precursor_button_when_absent():
    at = _seeded_survey_app({"target": "t", "section1": [_survey_card()], "section2": [],
                             "refused": False, "message": "x"})
    assert any("find required precursor" in str(b.label).lower() for b in at.button)


# --- Fix A: EC falls back to the grounded enzyme EC when Rhea has no reaction-level EC ---
def test_ec_falls_back_to_enzyme_ec_labeled():
    card = _survey_card()
    pr = card["product_reactions"][0]
    pr["ec"] = None                                             # Rhea reaction-level EC absent
    pr["enzymes"] = [{"accession": {"value": "P1"}, "protein_name": "F3'5'H",
                      "ec": {"value": "1.14.14.81"}, "reviewed": True}]
    at = _seeded_survey_app({"target": "t", "section1": [card], "section2": [],
                             "refused": False, "message": "x"})
    assert not at.exception
    text = " ".join(el.value for el in at.markdown)
    assert "rhea-db.org/rhea?query=ec:1.14.14.81" in text       # enzyme EC surfaced, not a bare "EC —"
    assert "enzyme-annotated" in text                           # labeled as the enzyme-level fallback


def test_ec_no_annotation_anywhere_stays_em_dash():
    card = _survey_card()
    pr = card["product_reactions"][0]
    pr["ec"] = None
    pr["enzymes"] = [{"accession": {"value": "P1"}, "protein_name": "X", "ec": None, "reviewed": True}]
    at = _seeded_survey_app({"target": "t", "section1": [card], "section2": [],
                             "refused": False, "message": "x"})
    text = " ".join(el.value for el in at.markdown)
    assert "EC —" in text and "enzyme-annotated" not in text    # honest gap, no fabricated EC


def test_ec_fallback_prefers_reviewed_enzyme():
    card = _survey_card()
    pr = card["product_reactions"][0]
    pr["ec"] = None
    pr["enzymes"] = [
        {"accession": {"value": "U1"}, "protein_name": "unrev", "ec": {"value": "9.9.9.9"}, "reviewed": False},
        {"accession": {"value": "R1"}, "protein_name": "rev", "ec": {"value": "1.14.14.81"}, "reviewed": True},
    ]
    at = _seeded_survey_app({"target": "t", "section1": [card], "section2": [],
                             "refused": False, "message": "x"})
    text = " ".join(el.value for el in at.markdown)
    assert "rhea-db.org/rhea?query=ec:1.14.14.81" in text       # reviewed (Swiss-Prot) EC wins the consensus
    assert "ec:9.9.9.9" not in text                             # unreviewed outlier does not


def test_substrate_side_ec_falls_back_to_enzyme_ec():
    # Fix A is shared via _ec_line for both sides; guard the substrate-side path against regression.
    card = _survey_card()
    sr = card["substrate_reactions"][0]
    sr["ec"] = None
    sr["enzymes"] = [{"accession": {"value": "P2"}, "protein_name": "X",
                      "ec": {"value": "3.2.1.108"}, "reviewed": True}]
    at = _seeded_survey_app({"target": "t", "section1": [card], "section2": [],
                             "refused": False, "message": "x"})
    text = " ".join(el.value for el in at.markdown)
    assert "rhea-db.org/rhea?query=ec:3.2.1.108" in text and "enzyme-annotated" in text


# --- Fix D: pocket-fit button gated on the effective reaction-compatibility verdict ---
def test_pocket_button_hidden_when_deterministic_incompatible():
    card = _survey_card()
    card["product_reactions"][0]["signal_verdict"] = "incompatible"
    at = _seeded_survey_app({"target": "t", "section1": [card], "section2": [],
                             "refused": False, "message": "x"})
    assert not at.exception
    labels = [str(b.label) for b in at.button]
    assert not any("Assess pocket fit" in l for l in labels)    # not offered on an incompatible reaction
    assert any("Get the model's opinion" in l for l in labels)  # but the escalation stays available
    caps = " ".join(el.value for el in at.caption)              # the explanatory note is a st.caption
    assert "isn't assessed for a reaction judged incompatible" in caps


def test_pocket_button_shown_when_compatible():
    card = _survey_card()                                       # signal_verdict "compatible", no opinion yet
    at = _seeded_survey_app({"target": "t", "section1": [card], "section2": [],
                             "refused": False, "message": "x"})
    assert any("Assess pocket fit" in str(b.label) for b in at.button)


def test_model_incompatible_opinion_hides_pocket_on_compatible_reaction():
    # The original-motivation bug: deterministic says compatible, but the model opinion says
    # incompatible -> the pocket button must DISAPPEAR (don't elaborate on a reaction the model rejects).
    def script():
        import types
        import streamlit as st
        from katalistseek import ui_jobs
        st.session_state["dossier_raw"] = {"smiles": types.SimpleNamespace(value="Oc1ccc(cc1)C1CC(=O)c2c(O)cc(O)cc2O1")}
        card = st.session_state["_card"]; sid = ui_jobs.session_id()
        ui_jobs._JOBS[(sid, "discovery_survey")] = {"status": "done", "target": "t",
            "result": {"target": "t", "section1": [card], "section2": [], "refused": False, "message": "x"},
            "progress": {"done": 1, "total": 1}, "error": None}
        rhea = card["product_reactions"][0]["rhea_id"]          # deterministic "compatible"
        okey = f"discovery_opinion::{card['analog_smiles']}::{rhea}"
        ui_jobs._JOBS[(sid, okey)] = {"status": "done", "target": "t", "progress": {"done": 1, "total": 1},
            "error": None, "result": {"ok": True, "backend": "ollama", "model": "qwen",
            "compatible": "incompatible", "confidence": "high", "rationale": "on the reaction centre", "reasoning": ""}}
        from katalistseek.views import discovery
        discovery.render()
    from tests.test_discovery_ui import _survey_card
    at = AppTest.from_function(script)
    at.session_state["_card"] = _survey_card()
    at = at.run()
    assert not at.exception
    assert not any("Assess pocket fit" in str(b.label) for b in at.button)   # model overrides the deterministic gate


def test_cloud_opinion_outweighs_deterministic_and_local():
    # Weighted resolution: deterministic compatible (×1) + local compatible (×2) + cloud
    # INcompatible (×4) -> incompatible wins (4 > 3) -> reaction reads incompatible, pocket hidden.
    def script():
        import types
        import streamlit as st
        from katalistseek import ui_jobs
        st.session_state["dossier_raw"] = {"smiles": types.SimpleNamespace(value="Oc1ccc(cc1)C1CC(=O)c2c(O)cc(O)cc2O1")}
        card = st.session_state["_card"]; sid = ui_jobs.session_id()
        ui_jobs._JOBS[(sid, "discovery_survey")] = {"status": "done", "target": "t",
            "result": {"target": "t", "section1": [card], "section2": [], "refused": False, "message": "x"},
            "progress": {"done": 1, "total": 1}, "error": None}
        rhea = card["product_reactions"][0]["rhea_id"]; analog = card["analog_smiles"]
        ui_jobs._JOBS[(sid, f"discovery_opinion::{analog}::{rhea}")] = {"status": "done", "target": "t",
            "progress": {"done": 1, "total": 1}, "error": None,
            "result": {"ok": True, "backend": "ollama", "model": "qwen", "compatible": "compatible",
                       "confidence": "high", "rationale": "local says ok", "reasoning": ""}}
        ui_jobs._JOBS[(sid, f"discovery_opinion_cloud::{analog}::{rhea}")] = {"status": "done", "target": "t",
            "progress": {"done": 1, "total": 1}, "error": None,
            "result": {"ok": True, "backend": "anthropic", "model": "opus", "compatible": "incompatible",
                       "confidence": "high", "rationale": "cloud says no", "reasoning": ""}}
        from katalistseek.views import discovery
        discovery.render()
    from tests.test_discovery_ui import _survey_card
    at = AppTest.from_function(script)
    at.session_state["_card"] = _survey_card()
    at = at.run()
    assert not at.exception
    assert not any("Assess pocket fit" in str(b.label) for b in at.button)   # cloud(4) > det(1)+local(2)
    labels = [str(e.label) for e in at.expander]
    assert any("RHEA:10" in l and ":orange[" in l for l in labels)           # reaction now resolves incompatible
    text = " ".join(el.value for el in at.markdown)
    assert "Weighted verdict:" in text                                       # tally shown so the colour is explained


def test_cloud_compatible_overturns_incompatible_votes():
    # The reverse direction: det incompatible (×1) + local incompatible (×2) + cloud COMPATIBLE (×4)
    # -> compatible wins (4 > 3) -> reaction reads compatible, pocket button re-appears.
    def script():
        import types
        import streamlit as st
        from katalistseek import ui_jobs
        st.session_state["dossier_raw"] = {"smiles": types.SimpleNamespace(value="Oc1ccc(cc1)C1CC(=O)c2c(O)cc(O)cc2O1")}
        card = st.session_state["_card"]; sid = ui_jobs.session_id()
        card["product_reactions"][0]["signal_verdict"] = "incompatible"
        ui_jobs._JOBS[(sid, "discovery_survey")] = {"status": "done", "target": "t",
            "result": {"target": "t", "section1": [card], "section2": [], "refused": False, "message": "x"},
            "progress": {"done": 1, "total": 1}, "error": None}
        rhea = card["product_reactions"][0]["rhea_id"]; analog = card["analog_smiles"]
        ui_jobs._JOBS[(sid, f"discovery_opinion::{analog}::{rhea}")] = {"status": "done", "target": "t",
            "progress": {"done": 1, "total": 1}, "error": None,
            "result": {"ok": True, "backend": "ollama", "model": "qwen", "compatible": "incompatible",
                       "confidence": "high", "rationale": "local no", "reasoning": ""}}
        ui_jobs._JOBS[(sid, f"discovery_opinion_cloud::{analog}::{rhea}")] = {"status": "done", "target": "t",
            "progress": {"done": 1, "total": 1}, "error": None,
            "result": {"ok": True, "backend": "anthropic", "model": "opus", "compatible": "compatible",
                       "confidence": "high", "rationale": "cloud yes", "reasoning": ""}}
        from katalistseek.views import discovery
        discovery.render()
    from tests.test_discovery_ui import _survey_card
    at = AppTest.from_function(script)
    at.session_state["_card"] = _survey_card()
    at = at.run()
    assert not at.exception
    assert any("Assess pocket fit" in str(b.label) for b in at.button)       # cloud(4) > det(1)+local(2)
    labels = [str(e.label) for e in at.expander]
    assert any("RHEA:10" in l and ":green[" in l for l in labels)            # resolves compatible


def test_all_uncertain_votes_resolve_uncertain():
    card = _survey_card()
    card["product_reactions"][0]["signal_verdict"] = "uncertain"             # deterministic abstains, no opinions
    at = _seeded_survey_app({"target": "t", "section1": [card], "section2": [],
                             "refused": False, "message": "x"})
    assert not at.exception
    labels = [str(e.label) for e in at.expander]
    assert any("RHEA:10" in l and ":gray[" in l for l in labels)             # uncertain -> gray
    assert any("Assess pocket fit" in str(b.label) for b in at.button)       # uncertain is pocket-eligible


# --- Fix E: product reactions ordered compatible-first with colour-coded labels (dynamic) ---
def test_reactions_ordered_compatible_first_with_colored_labels():
    card = _survey_card()
    base = card["product_reactions"][0]                         # RHEA:10, compatible
    incompat = {**base, "rhea_id": "RHEA:99", "signal_verdict": "incompatible"}
    card["product_reactions"] = [incompat, base]               # incompatible listed FIRST in the data
    at = _seeded_survey_app({"target": "t", "section1": [card], "section2": [],
                             "refused": False, "message": "x"})
    assert not at.exception
    labels = [str(e.label) for e in at.expander]
    i_compat = next(i for i, l in enumerate(labels) if "RHEA:10" in l)
    i_incompat = next(i for i, l in enumerate(labels) if "RHEA:99" in l)
    assert i_compat < i_incompat                                # compatible surfaces above incompatible
    assert any("RHEA:10" in l and ":green[" in l for l in labels)     # colour-coded label text
    assert any("RHEA:99" in l and ":orange[" in l for l in labels)


# --- Fix C: Section 2 renders as a tile grid (multiple entries, no dead full-width rows) ---
def test_section2_grid_renders_all_entries():
    def s2(name, smi):
        return {"analog": {"value": name, "provenance": {"url": "u"}}, "analog_smiles": smi,
                "analog_name": name, "core_fraction": 0.7, "delta": {"mcs_smarts": ""}, "oligomer": {"drop": False}}
    cards = [s2(f"nat-{i}", "CCO") for i in range(6)]           # spans more than one grid row
    at = _seeded_survey_app({"target": "t", "section1": [], "section2": cards,
                             "refused": False, "message": "x"})
    assert not at.exception
    text = " ".join(el.value for el in at.markdown)
    for i in range(6):
        assert f"nat-{i}" in text
    assert len(at.columns) >= 4                                 # laid out in columns, not full-width stack


def test_substrate_is_target_labeled_consumes_not_incompatible():
    card = _survey_card()
    pr = card["product_reactions"][0]
    pr["substrate_is_target"] = True
    pr["signal_verdict"] = "incompatible"                       # would normally show orange "incompatible"
    pr["note"] = "reaction-incompatible (deterministic): size-direction conflict"
    at = _seeded_survey_app({"target": "t", "section1": [card], "section2": [],
                             "refused": False, "message": "x"})
    assert not at.exception
    blob = " ".join(el.value for el in at.markdown) + " ".join(str(e.label) for e in at.expander)
    caps = " ".join(el.value for el in at.caption)
    assert "consumes the target" in blob                        # relabeled (blue), on the row + expander
    assert "deterministic: reaction-incompatible" not in blob   # not the failure framing
    assert "acts ON the target" in caps                         # explanatory note shown
    assert "size-direction conflict" not in caps                # misleading incompatible note suppressed
    labels = [str(b.label).lower() for b in at.button]          # informational only — no action buttons
    assert not any("find required precursor" in l for l in labels)
    assert not any("get the model's opinion" in l for l in labels)
    assert "isn't assessed" not in caps.lower()                 # pocket 'not assessed' line also suppressed
