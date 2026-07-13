from streamlit.testing.v1 import AppTest
from katalistseek import ui_jobs as _uij

def setup_function(_): _uij._JOBS.clear()
def teardown_function(_): _uij._JOBS.clear()


def test_no_enzyme_selected_shows_prompt():
    def script():
        from katalistseek.views import enzyme_pocket
        enzyme_pocket.render()
    at = AppTest.from_function(script).run()
    assert not at.exception
    assert any("pick an enzyme" in i.value.lower() for i in at.info)


def test_seed_pocket_renders_from_done_job():
    def script():
        import streamlit as st
        from katalistseek import ui_jobs
        from katalistseek.provenance import Provenance, Claim, now_iso
        prov = Provenance("UniProt", "P41088", "u", now_iso())
        st.session_state["enzyme_selected"] = {
            "accession": Claim("P41088", "grounded", prov), "protein_name": "Chalcone isomerase",
            "ec": Claim("5.5.1.6", "grounded", prov), "organism": "Arabidopsis thaliana", "reviewed": True}
        sid = ui_jobs.session_id()
        # done-empty family BLAST so the homologue section (Task 4) never starts a real search here
        ui_jobs._JOBS[(sid, "blast::enzyme:P41088")] = {"status": "done", "target": "P41088",
            "result": {"hits": [], "err": None}, "progress": {"done": 1, "total": 1}, "error": None}
        ui_jobs._JOBS[(sid, "mode2_pocket::P41088")] = {"status": "done", "target": "P41088",
            "progress": {"done": 1, "total": 1}, "error": None,
            "result": {"tier": "grounded",
                       "structure": {"provenance": {"record_id": "AF-P41088-F1", "url": "u"}},
                       "template_accession": None,
                       "residues": [{"position": 59, "amino_acid": "T", "role": "binding", "plddt": 98.0,
                                     "residue": {"label": "Thr59", "provenance": {"url": "u"}}}],
                       "note": None}}
        from katalistseek.views import enzyme_pocket
        enzyme_pocket.render()
    at = AppTest.from_function(script).run()
    assert not at.exception
    text = " ".join(m.value for m in at.markdown)
    assert "Chalcone isomerase" in text and "P41088" in text          # enzyme header
    assert "59" in " ".join(str(d.value) for d in at.get("dataframe"))  # seed residue table
