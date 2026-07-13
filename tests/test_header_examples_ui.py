from streamlit.testing.v1 import AppTest


def test_mode1_example_chips_render():
    def script():
        from katalistseek.views import header
        header.render()
    at = AppTest.from_function(script).run()
    assert not at.exception
    keys = {b.key for b in at.button}
    assert "ex1_vanillin" in keys and "ex1_curcumin" in keys      # example chips present


def test_mode1_example_flag_triggers_run(monkeypatch):
    # A clicked chip sets _ex1_run; the Run guard must fire run_mode1 with the example value.
    from katalistseek.views import header as H
    cap = {}
    monkeypatch.setattr(H, "run_mode1", lambda q: (cap.__setitem__("q", q), {"seeded": 1})[1])
    monkeypatch.setattr(H, "dossier_to_dict", lambda raw: {})
    def script():
        import streamlit as st
        st.session_state["_ex1_run"] = "vanillin"     # simulate a chip having been clicked
        from katalistseek.views import header
        header.render()
    at = AppTest.from_function(script).run()
    assert not at.exception
    assert cap.get("q") == "vanillin"                 # the flag drove run_mode1 with the example


def test_mode1_example_chip_click_runs(monkeypatch):
    # REGRESSION: actually CLICK the chip (the seeded-flag test missed the click path). Mode 1's
    # target field is keyless, so setting target_name in the click body is legal — confirm it holds.
    from katalistseek.views import header as H
    cap = {}
    monkeypatch.setattr(H, "run_mode1", lambda q: (cap.__setitem__("q", q), {"seeded": 1})[1])
    monkeypatch.setattr(H, "dossier_to_dict", lambda raw: {})
    def script():
        from katalistseek.views import header
        header.render()
    at = AppTest.from_function(script).run()
    assert not at.exception
    next(b for b in at.button if b.key == "ex1_vanillin").click().run()
    assert not at.exception                            # no StreamlitAPIException on the click rerun
    assert cap.get("q") == "vanillin"                  # click drove run_mode1 with the example
