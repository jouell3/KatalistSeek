import pytest
from streamlit.testing.v1 import AppTest


@pytest.fixture(autouse=True)
def _restore_http_module():
    # AppTest.from_function execs `script()`'s source in-process against the real
    # `katalistseek.http` module object, so the raw `http.cache_status = ...` /
    # `http.clear_http_cache = ...` assignments inside each script below are permanent
    # mutations, not monkeypatch-scoped ones. Restore the originals after each test so
    # they don't leak into tests/test_http_cache.py (or later tests) in the full suite.
    import katalistseek.http as http
    orig_cache_status = http.cache_status
    orig_clear_http_cache = http.clear_http_cache
    yield
    http.cache_status = orig_cache_status
    http.clear_http_cache = orig_clear_http_cache


def test_cache_control_shows_stats_and_clear_button(monkeypatch):
    def script():
        import katalistseek.http as http
        # stub the cache backend so the test doesn't touch the real cache dir
        http.cache_status = lambda: {"entries": 7, "bytes": 2 * 1024 * 1024}
        http.clear_http_cache = lambda: 7
        from katalistseek.views import header
        header.render_cache_control()
    at = AppTest.from_function(script).run()
    assert not at.exception
    blob = " ".join(m.value for m in at.markdown) + " ".join(c.value for c in at.caption)
    assert "7" in blob                                        # entry count surfaced
    assert any("clear cache" in str(b.label).lower() for b in at.button)


def test_cache_control_clear_button_calls_clear(monkeypatch):
    def script():
        import katalistseek.http as http
        import streamlit as st
        st.session_state["_cleared"] = st.session_state.get("_cleared", 0)
        http.cache_status = lambda: {"entries": 3, "bytes": 100}
        def _clear():
            st.session_state["_cleared"] += 1
            return 3
        http.clear_http_cache = _clear
        from katalistseek.views import header
        header.render_cache_control()
    at = AppTest.from_function(script).run()
    btn = next(b for b in at.button if "clear cache" in str(b.label).lower())
    at = btn.click().run()
    assert at.session_state["_cleared"] == 1                 # button invoked clear_http_cache
