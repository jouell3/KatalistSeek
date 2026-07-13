import pytest
from streamlit.testing.v1 import AppTest
from katalistseek import ui_jobs as _uij
from katalistseek.clients import uniprot as _up

def setup_function(_): _uij._JOBS.clear()
def teardown_function(_): _uij._JOBS.clear()


@pytest.fixture(autouse=True)
def _restore_uniprot_module():
    # The scripts below assign directly onto katalistseek.clients.uniprot (via the enzyme view's
    # module-level `uniprot` reference) to stub network calls, per THE ONE RULE test pattern. That
    # mutates the shared module object for the rest of the pytest session, so snapshot + restore
    # here to keep tests/test_uniprot_mode2.py isolated from this file's stubs.
    saved = {name: getattr(_up, name) for name in
             ("entry_summary", "catalytic_reactions", "enzymes_by_ec", "search_enzymes", "resolve_accession")}
    # The dossier draw path binds enzyme_reaction_drawable on the view module; scripts below stub it
    # to avoid the network, so snapshot + restore it too (same leak concern as the uniprot stubs).
    from katalistseek.views import enzyme as _enz
    saved_draw = _enz.enzyme_reaction_drawable
    yield
    for name, fn in saved.items():
        setattr(_up, name, fn)
    _enz.enzyme_reaction_drawable = saved_draw


def test_selected_enzyme_shows_dossier_and_reactions():
    def script():
        import streamlit as st
        from katalistseek import ui_jobs
        from katalistseek.provenance import Provenance, Claim, now_iso
        prov = Provenance("UniProt", "P41088", "u", now_iso())
        st.session_state["enzyme_selected"] = {
            "accession": Claim("P41088", "grounded", prov), "protein_name": "Chalcone isomerase",
            "ec": Claim("5.5.1.6", "grounded", prov), "organism": "Arabidopsis thaliana", "reviewed": True}
        # Seed a done (empty) BLAST job so render_seed_family neither hits the network nor triggers
        # the page's running-BLAST poll — this test only asserts the dossier/reactions.
        sid = ui_jobs.session_id()
        ui_jobs._JOBS[(sid, "blast::enzyme:P41088")] = {"status": "done", "target": "P41088",
            "result": {"hits": [], "err": None}, "progress": {"done": 1, "total": 1}, "error": None}
        # Hermeticity: _render_literature_search would otherwise start a real Europe PMC job keyed
        # on the pre-filled protein-name term — seed it done-empty (mirrors the blast:: pattern).
        ui_jobs._JOBS[(sid, "litsearch::P41088::Chalcone isomerase||")] = {
            "status": "done", "target": "Chalcone isomerase||", "progress": {"done": 1, "total": 1},
            "error": None, "result": {"payload": {"hit_count": 0, "results": [], "next_cursor": None}, "err": None}}
        # stub the entry/reaction lookups so no network is hit
        from katalistseek.views import enzyme
        enzyme.uniprot.entry_summary = lambda a, **k: {"accession": "P41088",
            "protein_name": "Chalcone isomerase", "ec": "5.5.1.6", "organism": "Arabidopsis thaliana",
            "reviewed": True, "sequence_length": 222}
        enzyme.uniprot.catalytic_reactions = lambda a, **k: [
            {"rhea_id": None, "equation": "a chalcone = a flavanone", "ec": "5.5.1.6"}]
        # The generic-class annotation has no drawable structure; the resolver returns a concrete
        # EC representative, which the dossier draws + labels. Stub it (real resolver hits the network).
        enzyme.enzyme_reaction_drawable = lambda a, **k: {
            "rhea_id": "RHEA:79891", "ec": "5.5.1.6", "equation": "a chalcone = a flavanone",
            "reactant_smiles": ["O=C(/C=C/c1ccc(O)cc1)c1c(O)cc(O)cc1O"],
            "product_smiles": ["O=C1C[C@@H](c2ccc(O)cc2)Oc2cc(O)cc(O)c21"], "representative": True}
        enzyme.render()
    at = AppTest.from_function(script).run()
    assert not at.exception
    text = " ".join(m.value for m in at.markdown) + " ".join(c.value for c in at.caption)
    assert "P41088" in text and "Arabidopsis thaliana" in text and "222" in text
    assert "a chalcone = a flavanone" in text
    caps = " ".join(c.value for c in at.caption)
    assert "Representative concrete reaction" in caps and "RHEA:79891" in caps   # drawn + labelled as an EC instance


def test_dossier_no_drawing_when_no_concrete_reaction():
    # Generic annotation with no concrete instance anywhere -> resolver returns None -> text stands
    # alone, no image. Confirms the drawing is additive and never blocks the grounded equation.
    def script():
        import streamlit as st
        from katalistseek import ui_jobs
        from katalistseek.provenance import Provenance, Claim, now_iso
        prov = Provenance("UniProt", "P41088", "u", now_iso())
        st.session_state["enzyme_selected"] = {
            "accession": Claim("P41088", "grounded", prov), "protein_name": "Chalcone isomerase",
            "ec": Claim("5.5.1.6", "grounded", prov), "organism": "Arabidopsis thaliana", "reviewed": True}
        sid = ui_jobs.session_id()
        ui_jobs._JOBS[(sid, "blast::enzyme:P41088")] = {"status": "done", "target": "P41088",
            "result": {"hits": [], "err": None}, "progress": {"done": 1, "total": 1}, "error": None}
        ui_jobs._JOBS[(sid, "litsearch::P41088::Chalcone isomerase||")] = {
            "status": "done", "target": "Chalcone isomerase||", "progress": {"done": 1, "total": 1},
            "error": None, "result": {"payload": {"hit_count": 0, "results": [], "next_cursor": None}, "err": None}}
        from katalistseek.views import enzyme
        enzyme.uniprot.entry_summary = lambda a, **k: {"accession": "P41088",
            "protein_name": "Chalcone isomerase", "ec": "5.5.1.6", "organism": "Arabidopsis thaliana",
            "reviewed": True, "sequence_length": 222}
        enzyme.uniprot.catalytic_reactions = lambda a, **k: [
            {"rhea_id": None, "equation": "a chalcone = a flavanone", "ec": "5.5.1.6"}]
        enzyme.enzyme_reaction_drawable = lambda a, **k: None
        enzyme.render()
    at = AppTest.from_function(script).run()
    assert not at.exception
    text = " ".join(m.value for m in at.markdown)
    assert "a chalcone = a flavanone" in text                    # equation still shown
    caps = " ".join(c.value for c in at.caption)
    assert "Representative concrete reaction" not in caps and "cofactors omitted" not in caps  # nothing drawn — honest


def test_selected_enzyme_renders_family_when_blast_done():
    def script():
        import streamlit as st
        from katalistseek import ui_jobs
        from katalistseek.provenance import Provenance, Claim, now_iso
        prov = Provenance("UniProt", "P41088", "u", now_iso())
        st.session_state["enzyme_selected"] = {
            "accession": Claim("P41088", "grounded", prov), "protein_name": "Chalcone isomerase",
            "ec": Claim("5.5.1.6", "grounded", prov), "organism": "Arabidopsis thaliana", "reviewed": True}
        from katalistseek.views import enzyme
        enzyme.uniprot.entry_summary = lambda a, **k: {"accession": "P41088", "protein_name": "CHI",
            "ec": "5.5.1.6", "organism": "A. thaliana", "reviewed": True, "sequence_length": 222}
        enzyme.uniprot.catalytic_reactions = lambda a, **k: []
        enzyme.uniprot.enzymes_by_ec = lambda ec, **k: []   # EC-class fallback returns nothing
        sid = ui_jobs.session_id()
        ui_jobs._JOBS[(sid, "blast::enzyme:P41088")] = {"status": "done", "target": "P41088",
            "result": {"hits": [{"accession": {"value": "Q1", "provenance": {"url": "u"}},
                                 "reviewed": True, "identity": 88.0, "evalue": 1e-40,
                                 "protein_name": "CHI", "organism": "X"}], "err": None},
            "progress": {"done": 1, "total": 1}, "error": None}
        # Hermeticity: hits non-empty + err None means render_seed_family also starts the new
        # substrate-scope job — seed it done-empty so no real network call fires in this test.
        ui_jobs._JOBS[(sid, "substrate::enzyme:P41088")] = {"status": "done", "target": "P41088",
            "progress": {"done": 1, "total": 1}, "error": None,
            "result": {"rows": [], "seed_rhea": [], "skipped": [], "err": None}}
        # Hermeticity: _render_literature_search would otherwise start a real Europe PMC job keyed
        # on the pre-filled protein-name term — seed it done-empty (mirrors the blast::/substrate:: pattern).
        ui_jobs._JOBS[(sid, "litsearch::P41088::Chalcone isomerase||")] = {
            "status": "done", "target": "Chalcone isomerase||", "progress": {"done": 1, "total": 1},
            "error": None, "result": {"payload": {"hit_count": 0, "results": [], "next_cursor": None}, "err": None}}
        enzyme.render()
    at = AppTest.from_function(script).run()
    assert not at.exception
    # the family analysis rendered the hits table (BLAST hit accession visible)
    dfs = " ".join(str(d.value) for d in at.get("dataframe"))
    assert "Q1" in dfs


def test_no_selection_shows_search_prompt():
    def script():
        from katalistseek.views import enzyme
        enzyme.render()
    at = AppTest.from_function(script).run()
    assert not at.exception
    text = " ".join(m.value for m in at.markdown) + " ".join(c.value for c in at.caption)
    assert "enzyme" in text.lower()   # the page invites an enzyme search


def test_running_blast_polls_so_results_refresh():
    # REGRESSION: the enzyme page must poll (st.rerun) while its BLAST job is running, so the
    # family results appear without the user manually refreshing / navigating away and back.
    # Record the rerun via session_state (AppTest.from_function can't see enclosing-scope vars).
    def script():
        import streamlit as st
        from katalistseek import ui_jobs
        from katalistseek.provenance import Provenance, Claim, now_iso
        st.session_state["_reran"] = False
        def _mark_rerun(): st.session_state["_reran"] = True   # capture the poll's rerun; don't loop
        st.rerun = _mark_rerun
        prov = Provenance("UniProt", "P41088", "u", now_iso())
        st.session_state["enzyme_selected"] = {
            "accession": Claim("P41088", "grounded", prov), "protein_name": "CHI",
            "ec": Claim("5.5.1.6", "grounded", prov), "organism": "A. thaliana", "reviewed": True}
        from katalistseek.views import enzyme
        enzyme.uniprot.entry_summary = lambda a, **k: {"accession": "P41088", "protein_name": "CHI",
            "ec": "5.5.1.6", "organism": "A. thaliana", "reviewed": True, "sequence_length": 222}
        enzyme.uniprot.catalytic_reactions = lambda a, **k: []
        enzyme.uniprot.enzymes_by_ec = lambda ec, **k: []
        sid = ui_jobs.session_id()
        ui_jobs._JOBS[(sid, "blast::enzyme:P41088")] = {"status": "running", "target": "P41088",
            "result": None, "progress": {"done": 0, "total": 1}, "error": None}
        # Hermeticity: _render_literature_search would otherwise start a real Europe PMC job keyed
        # on the pre-filled protein-name term — seed it done-empty (mirrors the blast:: pattern).
        ui_jobs._JOBS[(sid, "litsearch::P41088::CHI||")] = {
            "status": "done", "target": "CHI||", "progress": {"done": 1, "total": 1},
            "error": None, "result": {"payload": {"hit_count": 0, "results": [], "next_cursor": None}, "err": None}}
        enzyme.render()
    at = AppTest.from_function(script).run()
    assert not at.exception
    assert at.session_state["_reran"] is True   # polled while BLAST runs
