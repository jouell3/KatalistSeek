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


def test_homologue_rows_render_with_resolve_buttons_top5_seed_excluded():
    def script():
        import streamlit as st
        from katalistseek import ui_jobs
        from katalistseek.provenance import Provenance, Claim, now_iso
        prov = Provenance("UniProt", "P41088", "u", now_iso())
        st.session_state["enzyme_selected"] = {
            "accession": Claim("P41088", "grounded", prov), "protein_name": "Chalcone isomerase",
            "ec": Claim("5.5.1.6", "grounded", prov), "organism": "Arabidopsis thaliana", "reviewed": True}
        sid = ui_jobs.session_id()
        ui_jobs._JOBS[(sid, "mode2_pocket::P41088")] = {"status": "done", "target": "P41088",
            "progress": {"done": 1, "total": 1}, "error": None,
            "result": {"tier": "none", "structure": None, "residues": [], "note": "no annotations"}}
        hits = [{"accession": {"value": "P41088", "provenance": {"url": "u"}}, "reviewed": True,
                 "identity": 100.0, "protein_name": "CHI seed", "organism": "Arabidopsis"}]
        hits += [{"accession": {"value": f"P0000{i}", "provenance": {"url": "u"}}, "reviewed": True,
                  "identity": 90.0 - i, "protein_name": f"homolog {i}", "organism": f"org {i}"}
                 for i in range(1, 8)]   # 7 homologues
        ui_jobs._JOBS[(sid, "blast::enzyme:P41088")] = {"status": "done", "target": "P41088",
            "result": {"hits": hits, "err": None}, "progress": {"done": 1, "total": 1}, "error": None}
        from katalistseek.views import enzyme_pocket
        enzyme_pocket.render()
    at = AppTest.from_function(script).run()
    assert not at.exception
    btns = [b for b in at.button if (b.key or "").startswith("resolvepk_")]
    assert len(btns) == 5                                              # top 5 only
    assert not any((b.key or "") == "resolvepk_P41088" for b in btns)  # seed excluded


def test_resolved_homologue_pocket_renders_when_job_exists():
    def script():
        import streamlit as st
        from katalistseek import ui_jobs
        from katalistseek.provenance import Provenance, Claim, now_iso
        prov = Provenance("UniProt", "P41088", "u", now_iso())
        st.session_state["enzyme_selected"] = {
            "accession": Claim("P41088", "grounded", prov), "protein_name": "Chalcone isomerase",
            "ec": Claim("5.5.1.6", "grounded", prov), "organism": "Arabidopsis thaliana", "reviewed": True}
        sid = ui_jobs.session_id()
        ui_jobs._JOBS[(sid, "mode2_pocket::P41088")] = {"status": "done", "target": "P41088",
            "progress": {"done": 1, "total": 1}, "error": None,
            "result": {"tier": "none", "structure": None, "residues": [], "note": "no annotations"}}
        ui_jobs._JOBS[(sid, "blast::enzyme:P41088")] = {"status": "done", "target": "P41088",
            "result": {"hits": [{"accession": {"value": "P00001", "provenance": {"url": "u"}},
                                 "reviewed": True, "identity": 88.0, "protein_name": "homolog 1",
                                 "organism": "org 1"}], "err": None},
            "progress": {"done": 1, "total": 1}, "error": None}
        ui_jobs._JOBS[(sid, "mode2_pocket::P00001")] = {"status": "done", "target": "P00001",
            "progress": {"done": 1, "total": 1}, "error": None,
            "result": {"tier": "grounded",
                       "structure": {"provenance": {"record_id": "AF-P00001-F1", "url": "u"}},
                       "template_accession": None,
                       "residues": [{"position": 42, "amino_acid": "K", "role": "binding", "plddt": 95.0,
                                     "residue": {"label": "Lys42", "provenance": {"url": "u"}}}],
                       "note": None}}
        from katalistseek.views import enzyme_pocket
        enzyme_pocket.render()
    at = AppTest.from_function(script).run()
    assert not at.exception
    # the homologue's pocket renders without a click because its mode2_pocket job already exists
    assert "42" in " ".join(str(d.value) for d in at.get("dataframe"))
