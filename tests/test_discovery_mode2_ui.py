from streamlit.testing.v1 import AppTest
from katalistseek import ui_jobs

def test_no_enzyme_selected_shows_info():
    def script():
        from katalistseek.views import discovery_mode2
        discovery_mode2.render()
    at = AppTest.from_function(script).run()
    assert not at.exception
    assert any("enzyme scope" in i.value.lower() for i in at.info)

def test_candidates_render_grounded_expander_with_reactions():
    def script():
        import streamlit as st
        from katalistseek import ui_jobs
        acc = "P41088"
        st.session_state["enzyme_selected"] = {"accession": type("C",(),{"value":acc})(),
                                               "protein_name":"CHI","organism":"Arabidopsis"}
        ui_jobs._JOBS[(ui_jobs.session_id(), f"mode2disc::{acc}")] = {
            "status":"done","target":acc,"progress":{"done":1,"total":1},"error":None,
            "result":{"payload":{
                "native":[{"chebi":"CHEBI:1","smiles":"CCO"}], "source":"seed", "rhea_id":"RHEA:1",
                "enzyme_reaction":{"rhea_id":"RHEA:1","reactant_smiles":["CCO"],"product_smiles":["CCC"]},
                "analogues":[
                  {"name":"Naringenin","smiles":"CCOC","coconut_url":"http://x",
                   "delta":{"mcs_smarts":"C","core_fraction":1.0},"organisms":["Citrus"],"rhea_grounded":True,
                   "rhea_reactions":[{"rhea_id":"RHEA:9","equation":"p = q",
                                      "reactant_smiles":["CCO"],"product_smiles":["CCC"],
                                      "enzymes":[{"name":"Chalcone isomerase","accession":"P9","organism":"E. coli"}]}],
                   "native_smiles":"CCO"}],
                "err":None}, "err":None}}
        from katalistseek.views import discovery_mode2
        discovery_mode2.render()
    at = AppTest.from_function(script).run()
    assert not at.exception
    assert "Analogue substrates with a Rhea reference" in " ".join(m.value for m in at.markdown)  # section header
    caps = " ".join(c.value for c in at.caption)
    assert "RHEA:9" in caps                                       # reaction caption inside the grounded expander
    assert "Chalcone isomerase" in caps                           # enzyme performing the reaction is surfaced
