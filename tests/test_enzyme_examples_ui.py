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


def test_mode2_example_chip_click_does_not_raise_widget_key_error(monkeypatch):
    # REGRESSION: actually CLICK the chip (the seeded-flag tests missed this). The chip must set the
    # widget-keyed `enzyme_query` via on_click (before the rerun's widget) — setting it in the click
    # body, after the text_input is instantiated, raised StreamlitAPIException.
    from katalistseek.views import enzyme as E
    cap = {}
    monkeypatch.setattr(E, "_run_search", lambda q: (cap.__setitem__("q", q), [])[1])
    def script():
        from katalistseek.views import enzyme
        enzyme.render()
    at = AppTest.from_function(script).run()
    assert not at.exception
    next(b for b in at.button if b.key == "ex2_tyrosinase").click().run()
    assert not at.exception                              # no StreamlitAPIException on the click rerun
    assert cap.get("q") == "tyrosinase"                  # click drove _run_search with the example
    assert at.session_state["enzyme_query"] == "tyrosinase"   # field updated via the on_click callback
