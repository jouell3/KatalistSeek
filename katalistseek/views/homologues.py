"""Homologues view: read the background BLAST job and render its result.
Polls only while the job status is 'running'; done/error renders statically."""
import time
import streamlit as st
from .. import ui_jobs
from ..serialize import homologues_to_dict
from ._guide_widgets import page_help_expander


def render():
    page_help_expander("homologues")
    if not st.session_state.get("dossier_raw"):
        st.info("Run Mode 1 first — expansion needs a grounded seed enzyme.")
        return
    job = ui_jobs.get_job("blast")
    if job is None:
        st.info("No BLAST job — Mode 1 found no reviewed seed enzyme.")
        return
    res = job.get("result") or {}
    hits = res.get("hits") or []
    if hits:
        rows = homologues_to_dict(hits)
        st.dataframe(
            [{"accession": r["accession"]["value"], "reviewed": "✓" if r["reviewed"] else "",
              "identity %": r.get("identity"), "e-value": r.get("evalue"),
              "protein": r.get("protein_name"), "organism": r.get("organism"),
              "source": r["accession"]["provenance"]["url"]} for r in rows],
            column_config={"e-value": st.column_config.NumberColumn("e-value", format="%.1e"),
                           "identity %": st.column_config.NumberColumn("identity %", format="%.1f"),
                           "source": st.column_config.LinkColumn("source")})
    for err in (res.get("sp_err"), res.get("full_err")):
        if err:
            st.warning(err)
    if job["status"] == "error":
        st.error(job["error"])
    elif job["status"] == "running":
        p = job["progress"]
        with st.spinner(f"Searching UniProtKB… ({p['done']}/{p['total']} phases done)"):
            time.sleep(1.5)
        st.rerun()
