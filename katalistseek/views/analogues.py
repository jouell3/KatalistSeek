import time
import streamlit as st
from .. import ui_jobs, workers
from ..serialize import analogues_to_dict
from ..ui import draw_molecule


def _cards(records_serialized):
    for a in records_serialized:
        with st.container(border=True):
            cols = st.columns([1, 2])
            with cols[0]:
                img = draw_molecule(a["smiles"])
                if img is not None:
                    st.image(img, caption=a.get("name") or a["analogue"]["value"])
            with cols[1]:
                prov = a["analogue"]["provenance"]
                st.markdown(f"**[{a['analogue']['value']}]({prov['url']})** — {a.get('name') or ''}")
                t = a.get("transformation")
                if t:
                    badge = "grounded (Rhea)" if a["rhea"] else f"inferred · {t['reasoning']['model']}"
                    arrow = "→ target" if t["direction"] == "target_is_product" else (
                            "target →" if t["direction"] == "target_is_substrate" else "↔ target")
                    st.markdown(f"**{t['reaction_class']}** ({arrow}) · _{badge}_")
                    st.caption(t["rationale"])
                if a["rhea"]:
                    st.markdown(f"Curated: [{a['rhea']['rhea_id']}]({a['rhea']['rhea_url']}) — {a['rhea']['equation']}")
                if a["organism_overlap"]:
                    st.caption("Shared organism(s): " + ", ".join(a["organism_overlap"]))


def render():
    raw = st.session_state.get("dossier_raw")
    if not raw or not raw.get("smiles"):
        st.info("Run Mode 1 first — analogue search needs the target structure.")
        return
    target = raw["smiles"].value
    fetch = ui_jobs.get_job("analogue_fetch")
    if fetch is None:
        st.info("No analogue search yet — click Run.")
        return
    fres = fetch.get("result") or {}
    if "error" in fres:
        st.error(fres["error"]); return

    reason = ui_jobs.get_job("analogue_reason")
    # records to render: prefer the reason job's progressively-filled list, else the fetched cards
    records = (reason.get("result") if reason and reason.get("result") else fres.get("analogues")) or []

    fetch_done = fetch["status"] == "done"
    st.caption(f"{fres.get('shown', 0)} distinct analogues of {fres.get('total', '?')} above COCONUT's "
               "similarity threshold. Transformations are inferred (model-proposed), not curated facts.")

    # Reasoning trigger: auto (once fetch done) or a manual button.
    if fetch_done and records:
        auto = st.session_state.get("analogue_auto", False)
        if reason is None:
            if auto or st.button("Classify transformations", key="ana_reason"):
                recs = fres["analogues"]
                # UI labels (local/cloud) -> make_llm backends (ollama/anthropic)
                backend = "ollama" if st.session_state.get("backend", "local") == "local" else "anthropic"
                ui_jobs.start_job("analogue_reason", target,
                                  lambda h: workers.analogue_reason_worker(h, target, recs, backend))
                st.rerun()
        elif reason["status"] == "error":
            st.warning(f"Reasoning unavailable ({reason['error']}) — analogues shown without transformations.")

    _cards(analogues_to_dict(records))

    # Poll while either job is still running.
    running = (fetch["status"] == "running") or (reason and reason["status"] == "running")
    if running:
        with st.spinner("COCONUT fetch / transformation reasoning…"):
            time.sleep(1.5)
        st.rerun()
