"""Mode 2 Discovery (Step 1): candidate substrate analogues for the picked enzyme. Display mirrors
the Mode 1 Discovery cards so the user is not lost. Grounded, no LLM — every candidate is a live
COCONUT record; the list is a set of HYPOTHESES."""
import streamlit as st
from .. import ui_jobs, workers
from ..ui import draw_molecule_highlighted, draw_molecule
from ..chem import delta_highlight_atoms
from .theme import pill
from ._guide_widgets import page_help_expander


def _candidate_card(a):
    sim = (a.get("delta") or {}).get("core_fraction") or 0.0
    name, url = a.get("name") or "?", a.get("coconut_url")
    head = f"**[{name}]({url})**" if url else f"**{name}**"
    orgs = ", ".join(a.get("organisms") or [])[:80]
    badge = (pill(f"known substrate · {', '.join(a['rhea_reactions']) or 'in Rhea'}", "#2ca02c")
             if a.get("rhea_grounded") else pill("structural only", "#999999"))
    st.markdown(f"{head} · sim {sim:.0%}" + (f" · {orgs}" if orgs else ""), unsafe_allow_html=True)
    st.markdown(badge, unsafe_allow_html=True)
    hi = delta_highlight_atoms(a["smiles"], (a.get("delta") or {}).get("mcs_smarts", ""))
    img = draw_molecule_highlighted(a["smiles"], hi, size=(240, 180))
    if img:
        st.image(img, width="stretch")


_GRID_COLS = 4   # compact tiles (name + structure), so a grid beats full-width rows — mirrors Mode 1


def _candidate_grid(cards, cols_per_row=_GRID_COLS):
    """Candidate tiles in a compact grid (like Mode 1's Section-2 grid) instead of full-width rows."""
    for i in range(0, len(cards), cols_per_row):
        row = st.columns(cols_per_row)
        for col, a in zip(row, cards[i:i + cols_per_row]):
            with col, st.container(border=True):
                _candidate_card(a)


def render():
    page_help_expander("discovery")
    st.title("Mode 2 Discovery — candidate substrates")
    sel = st.session_state.get("enzyme_selected")
    if not sel:
        st.info("Pick an enzyme on the **Enzyme scope** page first — this proposes analogue substrates for it.")
        return
    acc = sel["accession"].value
    st.caption(f"Candidate substrates for **{sel.get('protein_name') or acc}** ({acc}). These are "
               "structurally-similar natural products — HYPOTHESES, not evidence of activity.")
    hits = ((ui_jobs.get_job(f"blast::enzyme:{acc}") or {}).get("result") or {}).get("hits") or []
    key = f"mode2disc::{acc}"
    ui_jobs.start_job(key, acc, lambda h, a=acc, hh=list(hits): workers.candidate_substrates_worker(h, a, hh))
    job = ui_jobs.get_job(key) or {}
    if job.get("status") == "running":
        import time
        with st.spinner("Finding candidate substrates…"):
            time.sleep(1.0)
        st.rerun(); return
    res = job.get("result") or {}
    if res.get("err"):
        st.warning(f"Discovery failed: {res['err']}"); return
    payload = res.get("payload") or {}
    if not payload.get("source"):
        st.info("No annotated reaction on this enzyme or its homologues — can't derive a native substrate."); return
    natives = payload.get("native") or []
    src = payload["source"]
    st.markdown(f"**Native substrate** ({'from this enzyme' if src=='seed' else 'from '+src}, {payload.get('rhea_id')}):")
    for n in natives:
        img = draw_molecule(n["smiles"], size=(220, 170))
        if img: st.image(img, caption=n["chebi"], width="content")
    analogues = payload.get("analogues") or []
    if not analogues:
        st.caption("No similar natural products found in COCONUT for this substrate."); return
    grounded = [a for a in analogues if a.get("rhea_grounded")]
    ungrounded = [a for a in analogues if not a.get("rhea_grounded")]
    # Two sections, mirroring the Mode 1 discovery buckets.
    if grounded:
        st.markdown(f"### Analogue substrates with a Rhea reference ({len(grounded)})")
        _candidate_grid(grounded)
    if ungrounded:
        st.markdown(f"### No enzymatic reaction found for these analogue molecules ({len(ungrounded)})")
        st.caption("Not documented in Rhea — but they are natural products, worth a look.")
        _candidate_grid(ungrounded)
