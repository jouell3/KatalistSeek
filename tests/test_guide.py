import re
import pytest
from katalistseek import guide, ui

_EC_RE = re.compile(r"\b\d+\.\d+\.\d+\.\d+\b")            # e.g. 5.5.1.6
_ACC_RE = re.compile(r"\b[OPQ][0-9][A-Z0-9]{3}[0-9]\b")  # UniProt-style accession

_PAGE_REQUIRED = {"key", "title", "purpose", "info", "sources", "reasoning"}


def _all_copy_strings():
    """Every human-facing string in guide.py, flattened, for the ONE-RULE guard."""
    out = [guide.ONE_RULE, guide.TAGLINE]
    for p in guide.PAGES:
        out += [p["title"], p["purpose"], p["info"], p["reasoning"], *p["sources"]]
        for label, _color, meaning in p.get("tiers", []):
            out += [label, meaning]
    for s in guide.SOURCES:
        out += [s["name"], s["provides"]]
    for b in guide.BADGES:
        out += [b["label"], b["meaning"]]
    return out


def test_pages_have_required_keys_and_nonempty_values():
    for p in guide.PAGES:
        assert _PAGE_REQUIRED <= set(p), f"missing keys in {p.get('key')}"
        for k in ("key", "title", "purpose", "info", "reasoning"):
            assert isinstance(p[k], str) and p[k].strip(), f"empty {k} in {p.get('key')}"
        assert isinstance(p["sources"], list) and p["sources"], f"no sources in {p['key']}"


def test_page_keys_match_registered_url_paths():
    assert {p["key"] for p in guide.PAGES} == set(guide.PAGE_KEYS)
    assert set(guide.PAGE_KEYS) == {"mode1", "homologues", "discovery", "pocket"}


def test_page_by_key_returns_entry_and_raises_on_miss():
    assert guide.page_by_key("mode1")["key"] == "mode1"
    with pytest.raises(KeyError):
        guide.page_by_key("does-not-exist")


def test_sources_have_name_provides_and_http_url():
    assert guide.SOURCES
    for s in guide.SOURCES:
        assert s["name"].strip() and s["provides"].strip()
        assert s["url"].startswith("http")


def test_badge_colors_exist_in_ui_module():
    import inspect
    ui_src = inspect.getsource(ui)
    for b in guide.BADGES:
        assert {"label", "meaning", "color"} <= set(b)
        assert b["color"] in ui_src, f"{b['color']} not used in ui.py"


def test_feasibility_legend_colors_match_ui_source_of_truth():
    # The legend must decode the real badges: each feasibility label's color has to equal
    # what ui.transfer_feasibility_badge actually renders, not merely appear somewhere in ui.py.
    by_label = {b["label"]: b["color"] for b in guide.BADGES}
    for label in ("plausible", "uncertain", "unlikely"):
        assert label in by_label, f"{label} missing from BADGES legend"
        _, real_color = ui.transfer_feasibility_badge(label)
        assert by_label[label] == real_color, f"{label}: legend {by_label[label]} != ui {real_color}"


def test_mode1_and_homologues_carry_relevance_tiers():
    # Both pages that show tier badges must explain them, using the SAME four tiers.
    for key in ("mode1", "homologues"):
        tiers = guide.page_by_key(key).get("tiers")
        assert tiers, f"{key} is missing the tier explanation"
        assert len(tiers) == 4
        for label, color, meaning in tiers:
            assert label.strip() and color.startswith("#") and meaning.strip()


def test_tier_legend_labels_and_colors_match_ui_source_of_truth():
    # Each explained tier must decode to what ui.relevance_tier_badge actually renders — the
    # label and colour, not merely a plausible-looking string.
    ui_by_label = {lbl: col for lbl, col in ui._TIER_BADGES.values()}
    for label, color, _meaning in guide.RELEVANCE_TIERS:
        assert label in ui_by_label, f"{label} not a real tier badge"
        assert ui_by_label[label] == color, f"{label}: guide {color} != ui {ui_by_label[label]}"


def test_no_biological_identifier_in_copy():
    for text in _all_copy_strings():
        assert not _EC_RE.search(text), f"EC-like number in copy: {text!r}"
        assert not _ACC_RE.search(text), f"accession-like token in copy: {text!r}"
