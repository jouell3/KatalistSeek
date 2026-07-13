from streamlit.testing.v1 import AppTest
from katalistseek import ui_jobs as _uij


def setup_function(_): _uij._JOBS.clear()
def teardown_function(_): _uij._JOBS.clear()


def test_pocket_fit_button_present_per_analogue():
    def script():
        import streamlit as st
        from katalistseek import ui_jobs
        from katalistseek.provenance import Provenance, Claim, now_iso
        prov = Provenance("UniProt", "P41088", "u", now_iso())
        st.session_state["enzyme_selected"] = {
            "accession": Claim("P41088", "grounded", prov), "protein_name": "Chalcone isomerase",
            "ec": Claim("5.5.1.6", "grounded", prov), "organism": "Arabidopsis thaliana", "reviewed": True}
        st.session_state["backend"] = "local"
        sid = ui_jobs.session_id()
        ui_jobs._JOBS[(sid, "blast::enzyme:P41088")] = {"status": "done", "target": "P41088",
            "result": {"hits": [{"accession": {"value": "H1"}, "identity": 80.0, "protein_name": "hom1",
                                 "organism": "os"}], "err": None},
            "progress": {"done": 1, "total": 1}, "error": None}
        # candidate-substrates job done: one ungrounded analogue + a native substrate
        ui_jobs._JOBS[(sid, "mode2disc::P41088")] = {"status": "done", "target": "P41088",
            "progress": {"done": 1, "total": 1}, "error": None,
            "result": {"payload": {"source": "seed", "rhea_id": "RHEA:1", "enzyme_reaction": None,
                                   "native": [{"smiles": "OCC"}],
                                   "analogues": [{"name": "cand1", "smiles": "CCO", "rhea_grounded": False,
                                                  "delta": {"core_fraction": 0.8, "mcs_smarts": ""}}]}, "err": None}}
        from katalistseek.views import discovery_mode2
        discovery_mode2.render()
    at = AppTest.from_function(script).run()
    assert not at.exception
    assert any((b.key or "").startswith("pfit_P41088_") for b in at.button)


def test_pocket_fit_table_renders_from_seeded_jobs():
    def script():
        import streamlit as st
        from katalistseek import ui_jobs
        from katalistseek.provenance import Provenance, Claim, now_iso
        prov = Provenance("UniProt", "P41088", "u", now_iso())
        st.session_state["enzyme_selected"] = {
            "accession": Claim("P41088", "grounded", prov), "protein_name": "Chalcone isomerase",
            "ec": Claim("5.5.1.6", "grounded", prov), "organism": "Arabidopsis thaliana", "reviewed": True}
        st.session_state["backend"] = "local"
        sid = ui_jobs.session_id()
        ui_jobs._JOBS[(sid, "blast::enzyme:P41088")] = {"status": "done", "target": "P41088",
            "result": {"hits": [{"accession": {"value": "H1"}, "identity": 80.0, "protein_name": "hom1",
                                 "organism": "os"}], "err": None},
            "progress": {"done": 1, "total": 1}, "error": None}
        # candidate-substrates job done: one ungrounded analogue + a native substrate
        ui_jobs._JOBS[(sid, "mode2disc::P41088")] = {"status": "done", "target": "P41088",
            "progress": {"done": 1, "total": 1}, "error": None,
            "result": {"payload": {"source": "seed", "rhea_id": "RHEA:1", "enzyme_reaction": None,
                                   "native": [{"smiles": "OCC"}],
                                   "analogues": [{"name": "cand1", "smiles": "CCO", "rhea_grounded": False,
                                                  "delta": {"core_fraction": 0.8, "mcs_smarts": ""}}]}, "err": None}}
        # both staged jobs seeded done so the table renders without a click
        ui_jobs._JOBS[(sid, "family_pockets::P41088")] = {"status": "done", "target": "P41088",
            "progress": {"done": 1, "total": 1}, "error": None,
            "result": [{"index": 0, "accession": "P41088", "protein_name": "Chalcone isomerase",
                        "organism": "A. th", "is_seed": True,
                        "descriptors": {"volume": 1500.0, "hydrophobicity": 12.0, "polarity": 20.0,
                                        "polar_sasa": 100.0, "apolar_sasa": 200.0, "druggability": 0.6},
                        "note": None}]}
        ui_jobs._JOBS[(sid, "pocket_rank::u0::P41088")] = {"status": "done", "target": "CCO",
            "progress": {"done": 1, "total": 1}, "error": None,
            "result": {"ok": True, "model": "stub", "skipped": [], "reasoning": "compared volumes",
                       "rows": [{"index": 0, "accession": "P41088", "protein_name": "Chalcone isomerase",
                                 "organism": "A. th", "is_seed": True,
                                 "descriptors": {"volume": 1500.0, "hydrophobicity": 12.0},
                                 "score": 4, "rationale": "roomy enough"}]}}
        from katalistseek.views import discovery_mode2
        discovery_mode2.render()
    at = AppTest.from_function(script).run()
    assert not at.exception
    # str(df) elides middle columns under pandas' width-based auto-truncation when there's no
    # real tty (as under pytest); to_string() renders every column so the assertion checks the
    # actual rendered data, not a display artifact of the raw repr.
    flat = " ".join(d.value.to_string() for d in at.get("dataframe"))
    assert "1500" in flat and "4" in flat                       # volume + score in the table
    assert "★ Chalcone--flavanone isomerase 1" not in flat      # (seed protein_name here is "Chalcone isomerase")
    assert "★ Chalcone isomerase" in flat                        # seed row is starred on its name
    assert "native" not in flat.lower() and "why" not in flat.lower()   # dropped columns
    # disclaimer caption + reasoning popover
    caps = " ".join(c.value for c in at.caption)
    assert "not experimentally validated" in caps
    assert any("Why these scores" in p.proto.popover.label for p in at.get("popover"))


def test_cloud_second_opinion_button_shown_local_hidden_cloud():
    def _run(ui_backend):
        def script():
            import streamlit as st
            from katalistseek import ui_jobs
            from katalistseek.provenance import Provenance, Claim, now_iso
            prov = Provenance("UniProt", "P41088", "u", now_iso())
            st.session_state["enzyme_selected"] = {
                "accession": Claim("P41088", "grounded", prov), "protein_name": "Chalcone isomerase",
                "ec": Claim("5.5.1.6", "grounded", prov), "organism": "Arabidopsis thaliana", "reviewed": True}
            st.session_state["backend"] = st.session_state["_be"]
            sid = ui_jobs.session_id()
            ui_jobs._JOBS[(sid, "blast::enzyme:P41088")] = {"status": "done", "target": "P41088",
                "result": {"hits": [{"accession": {"value": "H1"}, "identity": 80.0,
                                     "protein_name": "hom1", "organism": "os"}], "err": None},
                "progress": {"done": 1, "total": 1}, "error": None}
            ui_jobs._JOBS[(sid, "mode2disc::P41088")] = {"status": "done", "target": "P41088",
                "progress": {"done": 1, "total": 1}, "error": None,
                "result": {"payload": {"source": "seed", "rhea_id": "RHEA:1", "enzyme_reaction": None,
                                       "native": [{"smiles": "OCC"}],
                                       "analogues": [{"name": "c1", "smiles": "CCO", "rhea_grounded": False,
                                                      "delta": {"core_fraction": 0.8, "mcs_smarts": ""}}]},
                           "err": None}}
            ui_jobs._JOBS[(sid, "family_pockets::P41088")] = {"status": "done", "target": "P41088",
                "progress": {"done": 1, "total": 1}, "error": None,
                "result": [{"index": 0, "accession": "P41088", "protein_name": "Chalcone isomerase",
                            "organism": "A. th", "is_seed": True,
                            "descriptors": {"volume": 1500.0, "hydrophobicity": 12.0}, "note": None}]}
            ui_jobs._JOBS[(sid, "pocket_rank::u0::P41088")] = {"status": "done", "target": "CCO",
                "progress": {"done": 1, "total": 1}, "error": None,
                "result": {"ok": True, "model": "qwen", "skipped": [], "reasoning": "r",
                           "rows": [{"index": 0, "accession": "P41088", "protein_name": "Chalcone isomerase",
                                     "is_seed": True, "descriptors": {"volume": 1500.0, "hydrophobicity": 12.0},
                                     "score": 4, "rationale": "ok"}]}}
            from katalistseek.views import discovery_mode2
            discovery_mode2.render()
        at = AppTest.from_function(script)
        at.session_state["_be"] = ui_backend
        return at.run()
    at_local = _run("local")
    assert not at_local.exception
    assert any((b.key or "") == "so_pfit_P41088_u0" for b in at_local.button)     # offered on local
    at_cloud = _run("cloud")
    assert not at_cloud.exception
    assert not any((b.key or "") == "so_pfit_P41088_u0" for b in at_cloud.button)  # hidden on cloud


def test_cloud_second_opinion_renders_second_table():
    def script():
        import streamlit as st
        from katalistseek import ui_jobs
        from katalistseek.provenance import Provenance, Claim, now_iso
        prov = Provenance("UniProt", "P41088", "u", now_iso())
        st.session_state["enzyme_selected"] = {
            "accession": Claim("P41088", "grounded", prov), "protein_name": "Chalcone isomerase",
            "ec": Claim("5.5.1.6", "grounded", prov), "organism": "Arabidopsis thaliana", "reviewed": True}
        st.session_state["backend"] = "local"
        sid = ui_jobs.session_id()
        ui_jobs._JOBS[(sid, "blast::enzyme:P41088")] = {"status": "done", "target": "P41088",
            "result": {"hits": [], "err": None}, "progress": {"done": 1, "total": 1}, "error": None}
        ui_jobs._JOBS[(sid, "mode2disc::P41088")] = {"status": "done", "target": "P41088",
            "progress": {"done": 1, "total": 1}, "error": None,
            "result": {"payload": {"source": "seed", "rhea_id": "RHEA:1", "enzyme_reaction": None,
                                   "native": [{"smiles": "OCC"}],
                                   "analogues": [{"name": "c1", "smiles": "CCO", "rhea_grounded": False,
                                                  "delta": {"core_fraction": 0.8, "mcs_smarts": ""}}]},
                       "err": None}}
        ui_jobs._JOBS[(sid, "family_pockets::P41088")] = {"status": "done", "target": "P41088",
            "progress": {"done": 1, "total": 1}, "error": None,
            "result": [{"index": 0, "accession": "P41088", "protein_name": "Chalcone isomerase",
                        "is_seed": True, "descriptors": {"volume": 1500.0, "hydrophobicity": 12.0}, "note": None}]}
        ui_jobs._JOBS[(sid, "pocket_rank::u0::P41088")] = {"status": "done", "target": "CCO",
            "progress": {"done": 1, "total": 1}, "error": None,
            "result": {"ok": True, "model": "qwen", "skipped": [], "reasoning": "r",
                       "rows": [{"index": 0, "accession": "P41088", "protein_name": "Chalcone isomerase",
                                 "is_seed": True, "descriptors": {"volume": 1500.0, "hydrophobicity": 12.0},
                                 "score": 4, "rationale": "ok"}]}}
        ui_jobs._JOBS[(sid, "pocket_rank_cloud::u0::P41088")] = {"status": "done", "target": "cloud",
            "progress": {"done": 1, "total": 1}, "error": None,
            "result": {"ok": True, "model": "claude-haiku-4-5", "skipped": [], "reasoning": "r2",
                       "rows": [{"index": 0, "accession": "P41088", "protein_name": "Chalcone isomerase",
                                 "is_seed": True, "descriptors": {"volume": 1500.0, "hydrophobicity": 12.0},
                                 "score": 5, "rationale": "ok2"}]}}
        from katalistseek.views import discovery_mode2
        discovery_mode2.render()
    at = AppTest.from_function(script).run()
    assert not at.exception
    text = " ".join(m.value for m in at.markdown)
    assert "qwen" in text and "claude-haiku-4-5" in text          # both model badges = two tables


def test_duplicate_smiles_analogues_do_not_crash_on_widget_keys():
    # REGRESSION (C2): core.mode2_discovery.candidate_substrates has no cross-native dedup, so the
    # SAME analogue SMILES can appear twice in the ungrounded list. Widget/job keys must be built
    # from a per-render slot, not the raw SMILES, or Streamlit raises StreamlitDuplicateElementKey.
    def script():
        import streamlit as st
        from katalistseek import ui_jobs
        from katalistseek.provenance import Provenance, Claim, now_iso
        prov = Provenance("UniProt", "P41088", "u", now_iso())
        st.session_state["enzyme_selected"] = {
            "accession": Claim("P41088", "grounded", prov), "protein_name": "Chalcone isomerase",
            "ec": Claim("5.5.1.6", "grounded", prov), "organism": "Arabidopsis thaliana", "reviewed": True}
        st.session_state["backend"] = "local"
        sid = ui_jobs.session_id()
        ui_jobs._JOBS[(sid, "blast::enzyme:P41088")] = {"status": "done", "target": "P41088",
            "result": {"hits": [{"accession": {"value": "H1"}, "identity": 80.0, "protein_name": "hom1",
                                 "organism": "os"}], "err": None},
            "progress": {"done": 1, "total": 1}, "error": None}
        # two ungrounded analogues sharing the SAME smiles ("CCO") — must not collide on keys
        ui_jobs._JOBS[(sid, "mode2disc::P41088")] = {"status": "done", "target": "P41088",
            "progress": {"done": 1, "total": 1}, "error": None,
            "result": {"payload": {"source": "seed", "rhea_id": "RHEA:1", "enzyme_reaction": None,
                                   "native": [{"smiles": "OCC"}],
                                   "analogues": [{"name": "cand1", "smiles": "CCO", "rhea_grounded": False,
                                                  "delta": {"core_fraction": 0.8, "mcs_smarts": ""}},
                                                 {"name": "cand2", "smiles": "CCO", "rhea_grounded": False,
                                                  "delta": {"core_fraction": 0.7, "mcs_smarts": ""}}]},
                       "err": None}}
        from katalistseek.views import discovery_mode2
        discovery_mode2.render()
    at = AppTest.from_function(script).run()
    assert not at.exception
    pfit_keys = {b.key for b in at.button if (b.key or "").startswith("pfit_P41088_")}
    assert len(pfit_keys) == 2   # two distinct widget keys despite identical SMILES


def test_generate_translates_ui_backend_to_engine_for_pocket_rank_worker(monkeypatch):
    # REGRESSION (C1): session_state stores backend as "local"/"cloud", but make_llm (called
    # inside pocket_rank_worker) only accepts "ollama"/"anthropic" — else ValueError, swallowed by
    # the worker into an "unavailable" message so the ranking never renders. The view must
    # translate before the worker is invoked. Mirrors
    # test_homologues_ui.py::test_generate_translates_ui_backend_to_engine_for_make_llm.
    from katalistseek import workers as _w, ui_jobs as _uij
    cap = {}
    _real_start_job = _uij.start_job

    def _rec(handle, analog_smiles, native_substrate_smiles, member_rows, backend):
        cap["backend"] = backend

    def _sync_start(name, target, worker, **k):
        # Only the pocket-rank job needs synchronous interception to capture its backend arg;
        # every other job (mode2disc, family_pockets, blast) is pre-seeded "done" in _JOBS, so
        # delegating to the real start_job lets its anti-restart guard skip re-running them
        # (they'd otherwise make real network/subprocess calls and hang the test).
        if name.startswith("pocket_rank::"):
            class _H:
                def set_result(self, *a, **k): pass
                def set_progress(self, *a, **k): pass
            worker(_H())
            return
        _real_start_job(name, target, worker, **k)

    monkeypatch.setattr(_w, "pocket_rank_worker", _rec)
    monkeypatch.setattr(_uij, "start_job", _sync_start)

    def script():
        import streamlit as st
        from katalistseek import ui_jobs
        from katalistseek.provenance import Provenance, Claim, now_iso
        prov = Provenance("UniProt", "P41088", "u", now_iso())
        st.session_state["enzyme_selected"] = {
            "accession": Claim("P41088", "grounded", prov), "protein_name": "Chalcone isomerase",
            "ec": Claim("5.5.1.6", "grounded", prov), "organism": "Arabidopsis thaliana", "reviewed": True}
        st.session_state["backend"] = "cloud"
        sid = ui_jobs.session_id()
        ui_jobs._JOBS[(sid, "blast::enzyme:P41088")] = {"status": "done", "target": "P41088",
            "result": {"hits": [{"accession": {"value": "H1"}, "identity": 80.0, "protein_name": "hom1",
                                 "organism": "os"}], "err": None},
            "progress": {"done": 1, "total": 1}, "error": None}
        ui_jobs._JOBS[(sid, "mode2disc::P41088")] = {"status": "done", "target": "P41088",
            "progress": {"done": 1, "total": 1}, "error": None,
            "result": {"payload": {"source": "seed", "rhea_id": "RHEA:1", "enzyme_reaction": None,
                                   "native": [{"smiles": "OCC"}],
                                   "analogues": [{"name": "cand1", "smiles": "CCO", "rhea_grounded": False,
                                                  "delta": {"core_fraction": 0.8, "mcs_smarts": ""}}]},
                       "err": None}}
        # family pockets already resolved so _render_pocket_fit falls through to Stage 2 on click
        ui_jobs._JOBS[(sid, "family_pockets::P41088")] = {"status": "done", "target": "P41088",
            "progress": {"done": 1, "total": 1}, "error": None,
            "result": [{"index": 0, "accession": "P41088", "protein_name": "Chalcone isomerase",
                        "organism": "A. th", "is_seed": True,
                        "descriptors": {"volume": 1500.0, "hydrophobicity": 12.0, "polarity": 20.0,
                                        "polar_sasa": 100.0, "apolar_sasa": 200.0, "druggability": 0.6},
                        "note": None}]}
        from katalistseek.views import discovery_mode2
        discovery_mode2.render()
    at = AppTest.from_function(script).run()
    assert not at.exception
    pfit = [b for b in at.button if (b.key or "").startswith("pfit_P41088_")]
    assert pfit, "pocket-fit button not found"
    pfit[0].click().run()
    assert cap.get("backend") == "anthropic"   # engine name make_llm accepts, NOT the UI label "cloud"
