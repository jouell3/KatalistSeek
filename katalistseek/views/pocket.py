"""Pocket / fit-discrimination view: read the background 'pocket' fetch job and render
one representative pocket per EC class as a residue table. Polls only while running.

Presentation: the pocket tier (grounded / inferred-by-homology / none) renders as a pill
badge; its colour is unchanged (ui.pocket_tier_badge). The residue table is st.dataframe,
styled by the global theme."""
import time
import streamlit as st
from .. import ui_jobs
from ..ui import pocket_tier_badge
from ._guide_widgets import page_help_expander
from .theme import pill
from . import pocket3d

_ROLE_ORDER = {"binding": 0, "catalytic": 1, "site": 2}


def render_pocket(pk):
    """Render one pocket dossier: tier pill + structure/template links + 3D viewer + residue
    table + note. Shared by the Mode-1 Pocket page (per EC group) and the Mode-2 pocket page."""
    pk = pk or {}
    text, color = pocket_tier_badge(pk.get("tier"))
    bits = [pill(text, color)]
    struct = pk.get("structure")
    prov = struct.get("provenance") if isinstance(struct, dict) else None
    if prov and prov.get("url"):
        bits.append(f"[AlphaFold {prov.get('record_id')}]({prov['url']})")
    if pk.get("template_accession"):
        bits.append(f"template: {pk['template_accession']}")
    st.markdown(" &nbsp;·&nbsp; ".join(bits), unsafe_allow_html=True)

    residues = pk.get("residues") or []
    # 3D structure viewer (embedded HTML/3Dmol.js) — rendered when we can resolve the AlphaFold
    # accession; the residue table below is the grounded source of truth either way.
    acc = pocket3d.accession_from(pk)
    if acc:
        pocket3d.render(acc, residues)
    if residues:
        rows = sorted(residues, key=lambda r: _ROLE_ORDER.get(r.get("role"), 3))
        st.dataframe(
            [{"pos": r.get("position"), "aa": r.get("amino_acid"), "role": r.get("role"),
              "pLDDT": r.get("plddt"),
              "confidence": "⚠ low" if (r.get("plddt") or 100) < 70 else "",
              "label": (r.get("residue") or {}).get("label"),
              "cites": ((r.get("residue") or {}).get("provenance") or {}).get("url")}
             for r in rows],
            column_config={"pLDDT": st.column_config.NumberColumn("pLDDT", format="%.1f"),
                           "cites": st.column_config.LinkColumn("cites")},
            hide_index=True)
    if pk.get("note"):
        st.caption(pk["note"])


def _render_group(g):
    st.markdown(f"### EC {g.get('ec', '?')} — {g.get('protein_name') or '(unnamed)'} · {len(g.get('members') or [])} member(s)")
    render_pocket(g.get("pocket") or {})


def render():
    page_help_expander("pocket")
    if not st.session_state.get("dossier_raw"):
        st.info("Run Mode 1 first — pocket resolution needs grounded candidates.")
        return
    job = ui_jobs.get_job("pocket")
    if job is None:
        st.info("No pocket job — Mode 1 found no candidates.")
        return
    st.caption("Representative pocket per EC class (AlphaFold structure + UniProt-annotated "
               "residues). Binding residues discriminate substrate fit; catalytic residues are "
               "conserved across the fold. 3D viewer coming later.")
    for g in job.get("result") or []:
        _render_group(g)
    if job.get("status") == "error":
        st.error(job.get("error"))
    elif job.get("status") == "running":
        with st.spinner("Resolving pockets…"):
            time.sleep(1.0)
        st.rerun()
