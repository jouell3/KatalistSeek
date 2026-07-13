"""Streamlit-aware renderers for onboarding copy. Pulls pure data from katalistseek.guide and
turns it into the 'Start here' landing body and the per-page 'how to read this page' expanders.
Keeping these here (not in guide.py) keeps guide.py free of any Streamlit import.

Presentation: THE ONE RULE renders as the KatalistSeek green callout via st.html (reliable
for raw styled HTML), and the badge legend reuses theme.pill so it matches the tags on every
page. Copy is unchanged."""
import streamlit as st
from .. import guide
from .theme import pill


def page_help_expander(key: str) -> None:
    """A collapsed 'How to read this page' expander for one working page. No-op-safe: an
    unknown key would be a wiring bug, so let guide.page_by_key raise rather than hide it."""
    p = guide.page_by_key(key)
    with st.expander("ℹ️ How to read this page", expanded=False):
        st.markdown(f"**{p['purpose']}**")
        st.markdown(f"**What you get:** {p['info']}")
        st.markdown(f"**Sources:** {', '.join(p['sources'])}")
        st.markdown(f"**Where it reasons:** {p['reasoning']}")
        if p.get("tiers"):
            st.markdown("**Reaction tiers** — how each producing reaction is classified, most "
                        "to least relevant to making the target (homologue expansion fans out "
                        "over the top tiers by default):")
            for label, color, meaning in p["tiers"]:
                st.markdown(f"{pill(label, color)} &nbsp; {meaning}", unsafe_allow_html=True)


def _one_rule_callout() -> None:
    st.html(
        "<div style='border:1px solid #cfe8d9;"
        "background:linear-gradient(180deg,#f2faf5,#eef7f1);"
        "border-left:5px solid #1a7f37;border-radius:12px;padding:16px 18px;margin:8px 0 6px'>"
        "<div style='font-weight:700;letter-spacing:.02em;color:#14532d;margin-bottom:5px;"
        "font-size:0.95rem'>THE ONE RULE — grounded, never invented</div>"
        f"<div style='color:#215c3a;line-height:1.55'>{guide.ONE_RULE}</div></div>"
    )


def _sources_panel() -> None:
    st.subheader("Grounded data sources")
    st.caption("Every fact in KatalistSeek comes from one of these live databases — nothing "
               "is generated from the model's memory.")
    cols = st.columns(3)
    for i, s in enumerate(guide.SOURCES):
        with cols[i % 3]:
            with st.container(border=True):
                st.markdown(f"**[{s['name']}]({s['url']})** ↗")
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
            st.markdown(f"{pill(b['label'], b['color'])} — {b['meaning']}",
                        unsafe_allow_html=True)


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
