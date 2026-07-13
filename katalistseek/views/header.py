"""Shared main-body header: target · Run · backend · per-LLM auto/manual toggle.
On Run: run_mode1 (sync) -> reset jobs -> start the pocket job. Discovery's Phase-1 survey
job is self-started by the Discovery view on page load, not here.

Layout: the target / model / Run row, the auto-rank toggle, and the cache line all sit
inside one bordered container so the command area reads as a single card (see the
KatalistSeek visual target). The Run side-effects run after the card, unchanged."""
import streamlit as st
from ..core.modes import run_mode1
from ..serialize import dossier_to_dict
from .. import ui_jobs, workers, http


def render():
    st.title("KatalistSeek")

    with st.container(border=True):
        c1, c2, c3 = st.columns([3, 1, 1], vertical_alignment="bottom")
        with c1:
            name = st.text_input(
                "Target molecule", value=st.session_state.get("target_name", "naringenin"),
                help="A molecule name or SMILES. KatalistSeek resolves it to a canonical "
                     "structure via PubChem, then grounds everything downstream.")
        with c2:
            backend = st.selectbox(
                "Reasoning model", ["local", "cloud"],
                index=0 if st.session_state.get("backend", "local") == "local" else 1,
                help="Which model runs the advisory reasoning layers. 'local' is free and "
                     "on by default; 'cloud' is an optional paid second opinion. Neither can "
                     "invent identifiers — reasoning is always advisory over grounded data.")
        with c3:
            run = st.button("Run", type="primary", width="stretch")
        st.session_state["backend"] = backend
        # local -> auto by default; cloud -> manual by default (cost-aware), user-overridable.
        # Only reset the toggle when the backend selection actually changes; let manual overrides stick.
        if st.session_state.get("_last_backend") != backend:
            st.session_state["rank_auto"] = (backend == "local")
            st.session_state["_last_backend"] = backend
        st.toggle("Auto-rank candidates by relevance on Run", key="rank_auto",
                  help="Rank Mode 1 producing reactions by relevance to making the target. "
                       "This ranking is advisory and never changes the grounded identifiers.")
        # Discovery's Phase-1 survey (Section 1 + Section 2) covers every COCONUT analog up to this
        # count in one pass, so there's no separate breadth slider; bump this to widen the survey.
        st.session_state["max_analogues"] = 25
        st.divider()
        render_cache_control()

    if run and name.strip():
        st.session_state["target_name"] = name.strip()
        with st.spinner(f"Grounding '{name}' across PubChem / COCONUT / Rhea / UniProt…"):
            raw = run_mode1(name.strip())
        st.session_state["dossier_raw"] = raw
        st.session_state["dossier"] = dossier_to_dict(raw)
        ui_jobs.reset_jobs()
        st.session_state["blast_all_tiers"] = False   # fresh target -> tier 1+2 only until re-requested
        target = (raw.get("smiles").value if raw.get("smiles") else None)
        if target and raw.get("candidates"):
            cands = raw["candidates"]                     # capture on script thread
            ui_jobs.start_job("pocket", target, lambda h: workers.pocket_worker(h, cands))
        # discovery_survey is self-started by the Discovery view on page load (Phase 1, free/no-LLM).


def render_cache_control():
    """Compact 'Clear cache' control: current entry count + size, and a button that wipes the
    persistent HTTP cache (API responses only; model calls are never cached). Reads the live
    stats each render so the count updates after a clear."""
    stats = http.cache_status()
    mb = stats["bytes"] / (1024 * 1024)
    st.caption(f"Cached API responses: {stats['entries']} ({mb:.1f} MB)")
    if st.button("Clear cache", key="clear_http_cache_btn"):
        removed = http.clear_http_cache()
        st.caption(f"Cleared {removed} cached response(s).")
        st.rerun()
