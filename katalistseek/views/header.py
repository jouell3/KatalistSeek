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
    # local -> auto by default; cloud -> manual by default (cost-aware), user-overridable
    auto_default = backend == "local"
    st.session_state["analogue_auto"] = st.toggle("Auto-run analogue reasoning on Run", value=auto_default)
    st.session_state["backend"] = backend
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
        if target:
            orgs = (raw.get("natural_signal") or {}).get("organisms") or []
            ui_jobs.start_job("analogue_fetch", target,
                              lambda h: workers.analogue_fetch_worker(
                                  h, target, orgs, raw.get("rhea_matches"),
                                  st.session_state.get("max_analogues", 15)))
    st.divider()
