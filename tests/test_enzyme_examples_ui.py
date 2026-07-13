from streamlit.testing.v1 import AppTest


def test_mode2_example_chips_render():
    def script():
        from katalistseek.views import enzyme
        enzyme.render()
    at = AppTest.from_function(script).run()
    assert not at.exception
    keys = {b.key for b in at.button}
    assert "ex2_chalcone isomerase" in keys and "ex2_P30074" in keys   # a name + an accession chip


def test_mode2_example_flag_triggers_search(monkeypatch):
    from katalistseek.views import enzyme as E
    cap = {}
    monkeypatch.setattr(E, "_run_search", lambda q: (cap.__setitem__("q", q), [])[1])
    def script():
        import streamlit as st
        st.session_state["_ex2_run"] = "tyrosinase"     # simulate a chip click
        from katalistseek.views import enzyme
        enzyme.render()
    at = AppTest.from_function(script).run()
    assert not at.exception
    assert cap.get("q") == "tyrosinase"                 # the flag drove _run_search with the example
