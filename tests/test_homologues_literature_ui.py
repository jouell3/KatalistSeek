from streamlit.testing.v1 import AppTest
from katalistseek import ui_jobs as _uij

def setup_function(_): _uij._JOBS.clear()
def teardown_function(_): _uij._JOBS.clear()


def test_auto_false_renders_search_button_and_fires_no_job():
    # Mode-1 gating: with auto=False, the section + a Search button render, but no Europe PMC
    # job starts until the button is clicked (nothing seeded, nothing clicked -> no job).
    def script():
        from katalistseek.views import homologues
        homologues._render_literature_search("Chalcone--flavanone isomerase 1", "P41088", auto=False)
    at = AppTest.from_function(script).run()
    assert not at.exception
    text = " ".join(m.value for m in at.markdown)
    assert "Search the literature (Europe PMC)" in text
    assert any((b.key or "") == "litbtn_P41088" for b in at.button)      # button rendered
    assert any(ti.value == "Chalcone--flavanone isomerase 1" for ti in at.text_input)  # term prefilled
    # no litsearch job was started (gate held)
    assert not any("litsearch::P41088" in k[1] for k in _uij._JOBS)


def test_auto_true_renders_results_from_seeded_job():
    # Mode-2 behavior preserved: auto=True renders a seeded done job's results, no button.
    def script():
        from katalistseek import ui_jobs
        acc, term = "P41088", "Chalcone--flavanone isomerase 1"
        q = f"{term}||"
        ui_jobs._JOBS[(ui_jobs.session_id(), f"litsearch::{acc}::{q}")] = {
            "status": "done", "target": q, "progress": {"done": 1, "total": 1}, "error": None,
            "result": {"payload": {"hit_count": 632, "next_cursor": None, "results": [
                {"source": "MED", "id": "1", "title": "Type I chalcone isomerase",
                 "authors": "Doe J.", "journal": "J Bot", "year": "2026", "abstract": "abs",
                 "is_open_access": True, "url": "https://europepmc.org/articles/PMC1"}]}, "err": None}}
        from katalistseek.views import homologues
        homologues._render_literature_search(term, acc)   # auto defaults True
    at = AppTest.from_function(script).run()
    assert not at.exception
    text = " ".join(m.value for m in at.markdown)
    assert "Type I chalcone isomerase" in text and "632" in text
    assert not any((b.key or "") == "litbtn_P41088" for b in at.button)   # no Search button in auto mode


def test_auto_false_distinct_wkey_avoids_duplicate_key_crash():
    # Two Mode-1 branches can share the SAME seed accession (one enzyme topping several reactions).
    # Namespacing the literature widgets by wkey (the branch rhea_id) must prevent a
    # StreamlitDuplicateElementKey crash when the same acc renders twice on one page.
    def script():
        from katalistseek.views import homologues
        homologues._render_literature_search("Chalcone--flavanone isomerase 1", "P41088", auto=False, wkey="RHEA:1")
        homologues._render_literature_search("Chalcone--flavanone isomerase 1", "P41088", auto=False, wkey="RHEA:9")
    at = AppTest.from_function(script).run()
    assert not at.exception                                        # no StreamlitDuplicateElementKey
    assert any((b.key or "") == "litbtn_RHEA:1" for b in at.button)
    assert any((b.key or "") == "litbtn_RHEA:9" for b in at.button)


def test_lit_results_shows_europepmc_link_when_more_than_shown():
    def script():
        from katalistseek.views import homologues
        homologues._render_lit_results("Papers & preprints", {
            "hit_count": 632, "results": [{"title": "t", "url": "u"}],
            "web_url": "https://europepmc.org/search?query=chalcone"})
    at = AppTest.from_function(script).run()
    md = " ".join(m.value for m in at.markdown)
    assert "See all 632 results on Europe PMC" in md and "europepmc.org/search" in md


def test_lit_results_no_link_when_all_shown():
    def script():
        from katalistseek.views import homologues
        homologues._render_lit_results("Papers & preprints", {
            "hit_count": 1, "results": [{"title": "t", "url": "u"}],
            "web_url": "https://europepmc.org/search?query=chalcone"})
    at = AppTest.from_function(script).run()
    assert "See all" not in " ".join(m.value for m in at.markdown)
