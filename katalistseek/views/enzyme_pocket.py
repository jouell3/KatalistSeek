"""Mode-2 pocket page: the 3D binding-pocket view for the enzyme the user searched on the Enzyme
scope page, plus on-demand pocket resolution for up to 5 family homologues. Reuses resolve_pocket
(grounded) via a background job and the shared render_pocket + pocket3d viewer. Read-only."""
import time
import streamlit as st
from .. import ui_jobs, workers
from .pocket import render_pocket

_MAX_HOMOLOGUES = 5


def _pocket_job(acc):
    """Start (idempotent) and return the mode2_pocket job for one accession."""
    key = f"mode2_pocket::{acc}"
    ui_jobs.start_job(key, acc, lambda h, a=acc: workers.enzyme_pocket_worker(h, a))
    return ui_jobs.get_job(key) or {}


def _render_pocket_job(acc, *, header):
    """Render the header then the resolved pocket for one accession, polling while it runs."""
    st.markdown(header)
    job = _pocket_job(acc)
    if job.get("status") == "running":
        with st.spinner("Resolving pocket…"):
            time.sleep(1.0)
        st.rerun()
        return
    res = job.get("result") or {}
    if res.get("err"):
        st.warning(res["err"])
        return
    render_pocket(res)


def render():
    sel = st.session_state.get("enzyme_selected")
    if not sel:
        st.info("Search & pick an enzyme on the Enzyme scope page first.")
        return
    acc = sel["accession"].value
    st.title("Pocket viewer (Mode 2)")
    st.caption("The 3D binding pocket of the enzyme you searched, with grounded residues. Resolve up "
               "to five family homologues on demand to compare pocket morphology.")
    _render_pocket_job(acc, header=f"### {sel.get('protein_name') or acc} · `{acc}` · {sel.get('organism') or '?'}")
