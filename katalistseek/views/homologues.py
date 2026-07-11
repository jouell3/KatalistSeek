"""Homologues view: fan out BLAST over the ranked producing reactions — one Swiss-Prot search
per relevant (tier 1+2) Rhea reaction, each in its own expander. Reads the 'rank' job for the
reactions and starts one 'blast::<rhea_id>' job per branch (view-orchestrates, like discovery)."""
import time
import streamlit as st
from .. import ui_jobs, workers
from ..core.homology import branches_from_rank
from ..serialize import homologues_to_dict
from ..ui import relevance_tier_badge
from ._guide_widgets import page_help_expander


def _hits_table(hits):
    rows = homologues_to_dict(hits)
    st.dataframe(
        [{"accession": r["accession"]["value"], "reviewed": "✓" if r.get("reviewed") else "",
          "identity %": r.get("identity"), "e-value": r.get("evalue"),
          "protein": r.get("protein_name"), "organism": r.get("organism"),
          "source": (r["accession"].get("provenance") or {}).get("url")} for r in rows],
        column_config={"e-value": st.column_config.NumberColumn("e-value", format="%.1e"),
                       "identity %": st.column_config.NumberColumn("identity %", format="%.1f"),
                       "source": st.column_config.LinkColumn("source")},
        hide_index=True)


def _render_branch(b):
    name = b.get("protein_name") or "(unnamed)"
    ec = b.get("ec") or "—"
    label, color = relevance_tier_badge(b.get("tier") or "unclear")
    if not b.get("seed_accession"):
        with st.expander(f"{name} · EC {ec} · {label} — no reviewed seed enzyme"):
            st.caption("No usable seed enzyme for this reaction — skipped.")
        return
    key = f"blast::{b['rhea_id']}"
    ui_jobs.start_job(key, b["seed_accession"],
                      lambda h, s=b["seed_accession"]: workers.blast_branch_worker(h, s))
    job = ui_jobs.get_job(key) or {}
    res = job.get("result") or {}
    hits = res.get("hits") or []
    # A BLAST-level failure lands in res["err"]; an ESCAPED exception (e.g. seq_from_accession /
    # submit_blast network error) is caught by the ui_jobs runner and lands in job["error"] with
    # status "error". Surface BOTH so a failed branch never silently reads as "0 homologues".
    err = res.get("err") or (job.get("error") if job.get("status") == "error" else None)
    if job.get("status") == "running":
        head = "⏳ searching…"
    elif err:
        head = "⚠ failed"
    else:
        head = f"{len(hits)} homologue(s)"
    with st.expander(f"{name} · EC {ec} · {label} · {head}"):
        if hits:
            _hits_table(hits)
        if err:
            st.warning(err)
        if job.get("status") == "running":
            st.caption("Swiss-Prot BLAST in progress…")


def render():
    page_help_expander("homologues")
    if not st.session_state.get("dossier_raw"):
        st.info("Run Mode 1 first — expansion fans out over the grounded producing reactions.")
        return
    rank = ui_jobs.get_job("rank")
    if rank is None:
        st.warning("Rank the reactions on the Mode 1 page first — homology searches fan out "
                   "over the ranked producing reactions.")
        return
    if rank.get("status") == "running":
        with st.spinner("Reactions are being ranked — homology searches will start once that finishes…"):
            time.sleep(1.5)
        st.rerun()
        return
    ranked = rank.get("result") or {}
    all_tiers = bool(st.session_state.get("blast_all_tiers"))
    if ranked.get("ranking_error"):
        st.caption(f"reaction-relevance unavailable ({ranked['ranking_error']}) — searching all "
                   "producing reactions (not tier-ordered).")
        branches = branches_from_rank(ranked, all_tiers=True)
    else:
        branches = branches_from_rank(ranked, all_tiers=all_tiers)
    if not branches:
        st.info("No relevant reactions to expand.")
        return
    for b in branches:
        _render_branch(b)
    if not all_tiers and not ranked.get("ranking_error"):
        if st.button("BLAST all tiers (incl. incidental-release / unclear)"):
            st.session_state["blast_all_tiers"] = True
            st.rerun()
    if any(j.get("status") == "running" for j in ui_jobs.jobs_by_prefix("blast::").values()):
        with st.spinner("Searching Swiss-Prot…"):
            time.sleep(1.5)
        st.rerun()
