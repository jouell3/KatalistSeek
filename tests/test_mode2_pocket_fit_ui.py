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
                                   "analogues": [{"name": "cand1", "smiles": "CCO", "grounded": False,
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
                                   "analogues": [{"name": "cand1", "smiles": "CCO", "grounded": False,
                                                  "delta": {"core_fraction": 0.8, "mcs_smarts": ""}}]}, "err": None}}
        # both staged jobs seeded done so the table renders without a click
        ui_jobs._JOBS[(sid, "family_pockets::P41088")] = {"status": "done", "target": "P41088",
            "progress": {"done": 1, "total": 1}, "error": None,
            "result": [{"index": 0, "accession": "P41088", "protein_name": "Chalcone isomerase",
                        "organism": "A. th", "is_seed": True,
                        "descriptors": {"volume": 1500.0, "hydrophobicity": 12.0, "polarity": 20.0,
                                        "polar_sasa": 100.0, "apolar_sasa": 200.0, "druggability": 0.6},
                        "note": None}]}
        ui_jobs._JOBS[(sid, "pocket_rank::CCO::P41088")] = {"status": "done", "target": "CCO",
            "progress": {"done": 1, "total": 1}, "error": None,
            "result": {"ok": True, "model": "stub", "skipped": [],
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
    assert "1500" in flat and "Chalcone isomerase" in flat and "4" in flat   # volume + protein + score
