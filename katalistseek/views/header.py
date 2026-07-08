"""Shared main-body header: target · Run · backend · per-LLM auto/manual toggle.
On Run: run_mode1 (sync) -> reset jobs -> start fetch jobs (BLAST + analogue fetch)."""
import streamlit as st
from ..core.modes import run_mode1, seed_from_mode1
from ..serialize import dossier_to_dict
from .. import ui_jobs, workers


def render():
    st.title("KatalistSeek")
    c1, c2, c3 = st.columns([3, 1, 1])
    with c1:
        name = st.text_input("Target molecule", value=st.session_state.get("target_name", "naringenin"))
    with c2:
        backend = st.selectbox("Reasoning model", ["local", "cloud"],
                               index=0 if st.session_state.get("backend", "local") == "local" else 1)
    with c3:
        run = st.button("Run", type="primary", width="stretch")
    st.session_state["backend"] = backend
    # local -> auto by default; cloud -> manual by default (cost-aware), user-overridable.
    # Only reset the toggle when the backend selection actually changes; let manual overrides stick.
    if st.session_state.get("_last_backend") != backend:
        st.session_state["analogue_auto"] = (backend == "local")
        st.session_state["rank_auto"] = (backend == "local")
        st.session_state["_last_backend"] = backend
    st.toggle("Auto-run analogue reasoning on Run", key="analogue_auto")
    st.toggle("Auto-rank candidates by relevance on Run", key="rank_auto")
    st.session_state["max_analogues"] = st.slider("Max analogues to classify", 5, 100,
                                                  st.session_state.get("max_analogues", 15))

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
            orgs = (raw.get("natural_signal") or {}).get("organisms") or []
            n = st.session_state.get("max_analogues", 15)
            rhea_matches = raw.get("rhea_matches")
            ui_jobs.start_job("analogue_fetch", f"{target}|{n}",
                              lambda h: workers.analogue_fetch_worker(
                                  h, target, orgs, rhea_matches, n))
    st.divider()
