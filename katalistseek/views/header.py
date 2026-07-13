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
from ._examples import MODE1_EXAMPLES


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
            # Segmented pill (local / cloud) instead of a dropdown. segmented_control returns the
            # selected label, or None if the user deselects — fall back to the last backend then.
            sel = st.segmented_control(
                "Reasoning model", ["local", "cloud"],
                default=st.session_state.get("backend", "local"),
                help="Which model runs the advisory reasoning layers. 'local' is free and "
                     "on by default; 'cloud' is an optional paid second opinion. Neither can "
                     "invent identifiers — reasoning is always advisory over grounded data.")
            backend = sel or st.session_state.get("backend", "local")
        with c3:
            run = st.button("Run", type="primary", width="stretch")
        st.session_state["backend"] = backend
        # local -> auto by default; cloud -> manual by default (cost-aware), user-overridable.
        # Only reset the toggle when the backend selection actually changes; let manual overrides stick.
        if st.session_state.get("_last_backend") != backend:
            st.session_state["rank_auto"] = (backend == "local")
            st.session_state["_last_backend"] = backend
        # Discovery's Phase-1 survey (Section 1 + Section 2) covers every COCONUT analog up to this
        # count in one pass, so there's no separate breadth slider; bump this to widen the survey.
        st.session_state["max_analogues"] = 25

        # Bottom row: auto-rank toggle (left) sits on the same line as the cache status (right).
        st.divider()
        tcol, ccol = st.columns([3, 2], vertical_alignment="center")
        with tcol:
            st.toggle("Auto-rank candidates by relevance on Run", key="rank_auto",
                      help="Rank Mode 1 producing reactions by relevance to making the target. "
                           "This ranking is advisory and never changes the grounded identifiers.")
        with ccol:
            render_cache_control()

    st.caption("Examples — click to try:")
    ecols = st.columns(len(MODE1_EXAMPLES))
    for col, (label, value) in zip(ecols, MODE1_EXAMPLES):
        with col:
            if st.button(label, key=f"ex1_{value}", width="stretch"):
                st.session_state["target_name"] = value
                st.session_state["_ex1_run"] = value
                st.rerun()

    ex = st.session_state.pop("_ex1_run", None)
    if (run and name.strip()) or ex:
        query = ex or name.strip()
        st.session_state["target_name"] = query
        with st.spinner(f"Grounding '{query}' across PubChem / COCONUT / Rhea / UniProt…"):
            raw = run_mode1(query)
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
    """Compact, right-aligned cache status + Clear button — sits beside the auto-rank toggle.
    Wipes the persistent HTTP cache (API responses only; model calls are never cached). Reads
    the live stats each render so the count updates after a clear."""
    stats = http.cache_status()
    mb = stats["bytes"] / (1024 * 1024)
    st.markdown(
        f"<div style='text-align:right;color:#69707f;font-size:0.82rem;margin-bottom:6px'>"
        f"Cached API responses: {stats['entries']} · {mb:.1f} MB</div>",
        unsafe_allow_html=True)
    _spacer, btn = st.columns([2, 1])
    with btn:
        if st.button("Clear cache", key="clear_http_cache_btn", width="stretch"):
            http.clear_http_cache()
            st.rerun()
