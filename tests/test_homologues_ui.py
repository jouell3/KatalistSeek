from streamlit.testing.v1 import AppTest
from katalistseek import ui_jobs as _uij

def setup_function(_): _uij._JOBS.clear()
def teardown_function(_): _uij._JOBS.clear()

def _rank_result():
    return {"reactions": [{"rhea_id": "RHEA:1", "ec": "5.5.1.6",
                           "members": [{"accession": {"value": "P41088"}, "reviewed": True,
                                        "protein_name": "Chalcone isomerase"}],
                           "relevance": {"tier": "on_pathway_biosynthesis"}}],
            "ranking_error": None}

def test_branch_expander_renders_with_done_blast():
    def script():
        import streamlit as st
        from katalistseek import ui_jobs
        st.session_state["dossier_raw"] = {"smiles": "x"}
        sid = ui_jobs.session_id()
        ui_jobs._JOBS[(sid, "rank")] = {"status": "done", "target": "T",
            "result": st.session_state["_rank"], "progress": {"done": 1, "total": 1}, "error": None}
        ui_jobs._JOBS[(sid, "blast::RHEA:1")] = {"status": "done", "target": "P41088",
            "result": {"hits": [{"accession": {"value": "Q1", "provenance": {"url": "u"}},
                                 "reviewed": True, "identity": 88.0, "evalue": 1e-40,
                                 "protein_name": "CHI", "organism": "X"}], "err": None},
            "progress": {"done": 1, "total": 1}, "error": None}
        from katalistseek.views import homologues
        homologues.render()
    at = AppTest.from_function(script)
    at.session_state["_rank"] = _rank_result()
    at = at.run()
    assert not at.exception
    text = " ".join(e.value for e in at.markdown) + " ".join(e.label for e in at.get("expander"))
    assert "Chalcone isomerase" in text          # branch banner shows the seed enzyme name

def test_failed_branch_shows_error_not_zero_homologues():
    # A branch whose BLAST failed (worker records the failure in result["err"] with status "done")
    # must read "⚠ failed" + the message in its own expander — never "0 homologue(s)".
    def script():
        import streamlit as st
        from katalistseek import ui_jobs
        st.session_state["dossier_raw"] = {"smiles": "x"}
        sid = ui_jobs.session_id()
        ui_jobs._JOBS[(sid, "rank")] = {"status": "done", "target": "T",
            "result": st.session_state["_rank"], "progress": {"done": 1, "total": 1}, "error": None}
        ui_jobs._JOBS[(sid, "blast::RHEA:1")] = {"status": "done", "target": "P41088",
            "result": {"hits": [], "err": "Swiss-Prot search error: network unreachable"},
            "progress": {"done": 1, "total": 1}, "error": None}
        from katalistseek.views import homologues
        homologues.render()
    at = AppTest.from_function(script)
    at.session_state["_rank"] = _rank_result()
    at = at.run()
    assert not at.exception
    labels = " ".join(e.label for e in at.get("expander"))
    warns = " ".join(w.value for w in at.warning)
    assert "failed" in labels and "0 homologue" not in labels   # banner shows failure, not "0"
    assert "network unreachable" in warns                       # the error message is surfaced


def test_rank_absent_shows_warning():
    def script():
        import streamlit as st
        st.session_state["dossier_raw"] = {"smiles": "x"}
        from katalistseek.views import homologues
        homologues.render()
    at = AppTest.from_function(script).run()
    assert not at.exception
    assert any("Rank the reactions" in w.value for w in at.warning)

def test_rank_running_shows_progress_message():
    def script():
        import streamlit as st
        from katalistseek import ui_jobs
        st.session_state["dossier_raw"] = {"smiles": "x"}
        ui_jobs._JOBS[(ui_jobs.session_id(), "rank")] = {"status": "running", "target": "T",
            "result": None, "progress": {"done": 0, "total": 1}, "error": None}
        from katalistseek.views import homologues
        # The rank-running branch spins then st.rerun()s until the job resolves; since this
        # seeded job never resolves, stub st.rerun to a no-op so the script completes after
        # rendering the spinner once instead of looping to the AppTest timeout.
        st.rerun = lambda: None
        homologues.render()
    at = AppTest.from_function(script).run()
    assert not at.exception   # renders the "being ranked" spinner path without error
