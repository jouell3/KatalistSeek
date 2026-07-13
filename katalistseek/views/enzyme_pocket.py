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


def _family_hits(seed_acc):
    """Read (starting it if missing) the Mode-2 family BLAST and return its hits, or None while it
    is still running. Same job key as the Enzyme scope page, so no duplicate search."""
    key = f"blast::enzyme:{seed_acc}"
    ui_jobs.start_job(key, seed_acc, lambda h, s=seed_acc: workers.blast_branch_worker(h, s))
    job = ui_jobs.get_job(key) or {}
    if job.get("status") == "running":
        return None
    return (job.get("result") or {}).get("hits") or []


def _top_homologues(hits, *, seed, n=_MAX_HOMOLOGUES):
    """Top n non-seed hits by identity, normalized to {accession, protein_name, organism, identity}."""
    out = []
    for h in hits:
        a = h["accession"]
        acc = a["value"] if isinstance(a, dict) else a.value
        if acc == seed:
            continue
        out.append({"accession": acc, "protein_name": h.get("protein_name"),
                    "organism": h.get("organism"), "identity": h.get("identity") or 0.0})
    out.sort(key=lambda r: r["identity"], reverse=True)
    return out[:n]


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

    st.divider()
    st.markdown("#### Family homologues")
    hits = _family_hits(acc)
    if hits is None:
        with st.spinner("Searching Swiss-Prot for homologues…"):
            time.sleep(1.0)
        st.rerun()
        return
    top = _top_homologues(hits, seed=acc)
    if not top:
        st.caption("No family homologues found for this enzyme.")
        return
    st.caption("Resolve a homologue's pocket to compare it with the seed above.")
    for h in top:
        hacc = h["accession"]
        c1, c2 = st.columns([4, 1], vertical_alignment="center")
        with c1:
            st.markdown(f"**{h.get('protein_name') or hacc}** — {h.get('organism') or '?'} · "
                        f"{h['identity']:.0f}% identity · `{hacc}`")
        with c2:
            trigger = st.button("Resolve pocket", key=f"resolvepk_{hacc}")
        # render once triggered, and keep rendering after (the job exists) across reruns
        if trigger or ui_jobs.get_job(f"mode2_pocket::{hacc}"):
            _render_pocket_job(hacc, header=f"##### {h.get('protein_name') or hacc} · `{hacc}`")
