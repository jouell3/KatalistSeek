"""Shared main-body header: target · Run · backend · per-LLM auto/manual toggle.
On Run: run_mode1 (sync) -> reset jobs -> start fetch jobs (BLAST + discovery fetch)."""
import streamlit as st
from ..core.modes import run_mode1, seed_from_mode1
from ..serialize import dossier_to_dict
from .. import ui_jobs, workers


def render():
    st.title("KatalistSeek")
    c1, c2, c3 = st.columns([3, 1, 1])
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
        st.session_state["discovery_auto"] = (backend == "local")
        st.session_state["rank_auto"] = (backend == "local")
        st.session_state["_last_backend"] = backend
    st.toggle("Auto-run discovery reasoning on Run", key="discovery_auto",
              help="Reason over discovery analogs automatically on Run. Off = fetch only, "
                   "then reason on demand per candidate (saves paid calls on cloud).")
    st.toggle("Auto-rank candidates by relevance on Run", key="rank_auto",
              help="Rank Mode 1 producing reactions by relevance to making the target. "
                   "This ranking is advisory and never changes the grounded identifiers.")
    # Discovery auto-processes the top-10 grounded analogs and grids the rest, so the old
    # "max analogues" slider is gone. This fixed listing breadth is the total pulled from
    # COCONUT (≈10 auto-processed + the remainder in the "Other candidates" grid); bump it
    # for a richer grid.
    st.session_state["max_analogues"] = 25

    if run and name.strip():
        st.session_state["target_name"] = name.strip()
        with st.spinner(f"Grounding '{name}' across PubChem / COCONUT / Rhea / UniProt…"):
            raw = run_mode1(name.strip())
        st.session_state["dossier_raw"] = raw
        st.session_state["dossier"] = dossier_to_dict(raw)
        ui_jobs.reset_jobs()
        target = (raw.get("smiles").value if raw.get("smiles") else None)
        if target and raw.get("candidates"):
            seed = seed_from_mode1(raw)
            if seed:
                ui_jobs.start_job("blast", target, lambda h: workers.blast_worker(h, seed))
            cands = raw["candidates"]                     # capture on script thread
            ui_jobs.start_job("pocket", target, lambda h: workers.pocket_worker(h, cands))
        if target:
            # Capture all values on the script thread — worker lambdas run in daemon
            # threads with no Streamlit context, so session_state reads inside them
            # always return defaults rather than the current widget values.
            n = st.session_state.get("max_analogues", 15)
            ui_jobs.start_job("discovery_fetch", f"{target}|{n}",
                              lambda h: workers.discovery_fetch_worker(h, target, n))
    st.divider()
