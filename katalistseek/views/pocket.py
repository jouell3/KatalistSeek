"""Pocket / fit-discrimination view: read the background 'pocket' fetch job and render
one representative pocket per EC class as a residue table. Polls only while running."""
import time
import streamlit as st
from .. import ui_jobs
from ..ui import pocket_tier_badge, positive_control_badge
from ._guide_widgets import page_help_expander

_ROLE_ORDER = {"binding": 0, "catalytic": 1, "site": 2}


def _render_measured_pocket(pk):
    """Render measured fpocket descriptors when present; render NOTHING when absent.
    (Representative pockets from the pocket fetch job never carry geometry — only
    discovery-resolved pockets do — so silence-when-absent avoids a misleading note.)"""
    geom = (pk or {}).get("geometry")
    if not geom:
        return
    st.markdown("**Measured pocket (fpocket):**")
    st.markdown(
        f"volume **{geom['volume']:.0f} Å³** · hydrophobicity **{geom['hydrophobicity']:.0f}** · "
        f"polarity **{geom['polarity']:.0f}** · druggability **{geom['druggability']:.2f}** · "
        f"anchored on **{geom['residue_overlap']}** grounded residue(s)")
    cite = (geom.get("geometry") or {}).get("provenance") or {}
    if cite.get("url"):
        st.caption(f"computed by {cite.get('source')} · [{cite.get('record_id')}]({cite['url']})")


def _render_group(g):
    pk = g.get("pocket") or {}
    st.markdown(f"### EC {g.get('ec', '?')} — {g.get('protein_name') or '(unnamed)'} · {len(g.get('members') or [])} member(s)")
    text, color = pocket_tier_badge(pk.get("tier"))
    bits = [f"<span style='color:{color}'>**{text}**</span>"]
    struct = pk.get("structure")
    prov = struct.get("provenance") if isinstance(struct, dict) else None
    if prov and prov.get("url"):
        bits.append(f"[AlphaFold {prov.get('record_id')}]({prov['url']})")
    if pk.get("template_accession"):
        bits.append(f"template: {pk['template_accession']}")
    st.markdown(" · ".join(bits), unsafe_allow_html=True)

    residues = pk.get("residues") or []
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
    _render_measured_pocket(pk)
    if pk.get("note"):
        st.caption(pk["note"])


def _render_discovery_fits():
    reason = ui_jobs.get_job("discovery_reason")
    result = reason.get("result") if reason else None
    if not result:
        return
    fits = [(route, c) for route in (result.get("product_homologue") or [])
            for c in (route.get("classes") or []) if c.get("verdict")]
    if not fits:
        return
    st.divider(); st.subheader("Measured pocket & fit (from Discovery)")
    for _route, cls in fits:
        v = cls["verdict"]
        st.markdown(f"**EC {cls.get('ec','?')}** — {v.get('rationale','')} — _{v.get('pocket_features','')}_")
        _render_measured_pocket(cls.get("pocket") or {})
        text, color = positive_control_badge(v.get("positive_control"))
        if text:
            st.markdown(f"<span style='color:{color}'>**{text}**</span>", unsafe_allow_html=True)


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
    _render_discovery_fits()
