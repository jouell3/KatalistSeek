"""Streamlit-aware renderers for onboarding copy. Pulls pure data from katalistseek.guide and
turns it into the 'Start here' landing body and the per-page 'how to read this page' expanders.
Keeping these here (not in guide.py) keeps guide.py free of any Streamlit import."""
import streamlit as st
from .. import guide


def page_help_expander(key: str) -> None:
    """A collapsed 'How to read this page' expander for one working page. No-op-safe: an
    unknown key would be a wiring bug, so let guide.page_by_key raise rather than hide it."""
    p = guide.page_by_key(key)
    with st.expander("ℹ️ How to read this page", expanded=False):
        st.markdown(f"**{p['purpose']}**")
        st.markdown(f"**What you get:** {p['info']}")
        st.markdown(f"**Sources:** {', '.join(p['sources'])}")
        st.markdown(f"**Where it reasons:** {p['reasoning']}")


def _one_rule_callout() -> None:
    st.markdown(
        "<div style='border-left:6px solid #1a7f37;background:#0f5323;color:#ffffff;"
        "padding:14px 18px;border-radius:6px;margin:8px 0 4px'>"
        "<div style='font-weight:700;letter-spacing:.02em;margin-bottom:4px'>"
        "THE ONE RULE — grounded, never invented</div>"
        f"<div style='opacity:.95'>{guide.ONE_RULE}</div></div>",
        unsafe_allow_html=True,
    )


def _sources_panel() -> None:
    st.subheader("Grounded data sources")
    st.caption("Every fact in KatalistSeek comes from one of these live databases — nothing "
               "is generated from the model's memory.")
    cols = st.columns(3)
    for i, s in enumerate(guide.SOURCES):
        with cols[i % 3]:
            st.markdown(f"**[{s['name']}]({s['url']})**")
            st.caption(s["provides"])


def _pages_guide() -> None:
    st.subheader("The pages")
    for p in guide.PAGES:
        with st.container(border=True):
            st.markdown(f"**{p['title']}**")
            st.markdown(p["purpose"])
            st.caption(f"**What you get:** {p['info']}")
            st.caption(f"**Sources:** {', '.join(p['sources'])} · **Where it reasons:** "
                       f"{p['reasoning']}")


def _badge_legend() -> None:
    with st.expander("Badge legend — how to read the tags on every page", expanded=False):
        for b in guide.BADGES:
            st.markdown(
                f"<span style='color:{b['color']};font-weight:700'>{b['label']}</span> — "
                f"{b['meaning']}",
                unsafe_allow_html=True,
            )


def render_landing() -> None:
    """The full 'Start here' body, top to bottom. This page hides the shared target/Run
    header (see app.py), so it carries its own title and points users to the working pages."""
    st.title("KatalistSeek")
    st.markdown(f"#### {guide.TAGLINE}")
    _one_rule_callout()
    _sources_panel()
    st.divider()
    st.subheader("Quick start")
    st.markdown(
        "1. Open a working page from the top navigation — **Mode 1** is the usual start.\n"
        "2. Use the target box at the top of that page: type a molecule (e.g. **naringenin**) "
        "and click **Run**. KatalistSeek grounds it across PubChem, COCONUT, Rhea, and "
        "UniProt.\n"
        "3. Explore the results. Every claim links back to the record it came from."
    )
    st.divider()
    _pages_guide()
    _badge_legend()
