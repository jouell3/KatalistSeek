"""Homologues view: fan out BLAST over the ranked producing reactions — one Swiss-Prot search
per relevant (tier 1+2) Rhea reaction, each in its own expander. Reads the 'rank' job for the
reactions and starts one 'blast::<rhea_id>' job per branch (view-orchestrates, like discovery)."""
import time
import streamlit as st
from .. import ui_jobs, workers
from ..core.homology import branches_from_rank
from ..core.msa import (family_is_coherent, family_members, best_nonseed_identity,
                        columns_for_positions, window, POPOVER_WINDOW,
                        MIN_FAMILY_MEMBERS, MIN_FAMILY_IDENTITY)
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


def _normalize_hits(hits):
    return [{"accession": h["accession"]["value"] if isinstance(h["accession"], dict)
                           else h["accession"].value,
             "identity": h.get("identity"), "organism": h.get("organism"),
             "protein_name": h.get("protein_name")} for h in hits]


def _render_conservation_popover(msa):
    """Focused, windowed conservation view: rows = organisms, one column per seed pocket
    residue showing a +/-3 window with the center residue bracketed."""
    alignment = msa.get("alignment") or {}
    order = msa.get("order") or []
    organisms = msa.get("organisms") or {}
    pockets = msa.get("pocket_residues") or []
    if not pockets:
        st.caption("No grounded binding residues for the seed — a focused pocket view "
                   "isn't possible here. The full alignment is available to download.")
        return
    seed = order[0] if order else None
    seed_aligned = alignment.get(seed, "")
    positions = [p["position"] for p in pockets]
    cols = columns_for_positions(seed_aligned, positions)   # {pos: col}
    with st.popover("Conserved pocket residues"):
        st.caption("Each column is a seed binding residue (±3 neighbours); the centre "
                   "residue is bracketed. Read down a column to see where orthologs diverge.")
        rows = []
        for acc in order:
            row = {"organism": organisms.get(acc) or acc, "accession": acc}
            for p in pockets:
                col = cols.get(p["position"])
                label = f"{p['amino_acid']}{p['position']}"
                if col is None:
                    row[label] = "—"
                    continue
                slic = window(alignment, col, w=POPOVER_WINDOW).get(acc, "")
                center = min(col, POPOVER_WINDOW)   # index of the centre residue within the (clamped) slice
                if slic:
                    row[label] = slic[:center] + "[" + slic[center:center + 1] + "]" + slic[center + 1:]
                else:
                    row[label] = "—"
            rows.append(row)
        st.dataframe(rows, hide_index=True)
        # Surface the pocket-residue labels in markdown too (stable for tests + quick scan).
        st.markdown("Pocket columns: " + " · ".join(f"`{p['amino_acid']}{p['position']}`" for p in pockets))


def _render_family_section(b, hits):
    seed = b["seed_accession"]
    norm = _normalize_hits(hits)
    if not family_is_coherent(norm, seed):
        best = best_nonseed_identity(norm, seed)
        st.caption(f"No coherent homologue family — best non-seed identity {best:.0f}%, "
                   f"need ≥{MIN_FAMILY_MEMBERS} members ≥{MIN_FAMILY_IDENTITY:.0f}%. Family "
                   f"alignment and pocket comparison aren't biologically meaningful here.")
        return
    fam = family_members(norm, seed)
    rhea = b["rhea_id"]
    msa_key = f"msa::{rhea}"
    msa_job = ui_jobs.get_job(msa_key)
    if msa_job is None:
        if st.button("Build family alignment", key=f"build_msa_{rhea}"):
            ui_jobs.start_job(msa_key, seed, lambda h, s=seed, m=list(fam): workers.msa_worker(h, s, m))
            st.rerun()
        return
    if msa_job.get("status") == "running":
        with st.spinner("Aligning the family (Clustal-Omega)…"):
            time.sleep(1.5)
        st.rerun()
        return
    msa = msa_job.get("result") or {}
    if msa.get("err"):
        st.warning(f"Alignment failed: {msa['err']}")
        return
    _render_conservation_popover(msa)
    if msa.get("raw"):
        st.download_button("Download alignment (.aln)", data=msa["raw"],
                           file_name=f"{seed}_family.aln", mime="text/plain",
                           key=f"dl_aln_{rhea}")
    prov = msa.get("provenance")
    if prov and prov.get("url"):
        st.caption(f"Alignment computed by [{prov.get('source', 'Clustal Omega')}]({prov['url']}).")
    _render_volume_section(b, msa, fam)   # Task 7


_DESCRIPTOR_COLS = [("volume", "volume Å³"), ("hydrophobicity", "hydrophobicity"),
                    ("polarity", "polarity"), ("druggability", "druggability"),
                    ("polar_sasa", "polar SASA"), ("apolar_sasa", "apolar SASA")]


def _descriptor_row(entry):
    """One table row from a {'accession','organism','descriptors'} entry."""
    d = entry.get("descriptors") or {}
    base = {"organism": entry.get("organism") or entry.get("accession"),
            "accession": entry.get("accession")}
    if "skipped" in d:
        return {**base, **{lbl: "—" for _k, lbl in _DESCRIPTOR_COLS}, "anchored-on": "—",
                "source": "—", "_skip": d["skipped"]}
    row = {**base}
    for k, lbl in _DESCRIPTOR_COLS:
        v = d.get(k)
        row[lbl] = round(float(v), 1) if isinstance(v, (int, float)) else "—"
    row["anchored-on"] = f"{d.get('residue_overlap', 0)}/{d.get('n_anchor', 0)}"
    row["source"] = d.get("model") or "—"
    row["_skip"] = ""
    return row


def _render_volume_section(b, msa, fam):
    rhea = b["rhea_id"]
    seed = b["seed_accession"]
    if not (msa.get("pocket_residues")):
        return   # no grounded seed pocket -> anchoring impossible; Button 2 not offered
    vol_key = f"volume::{rhea}"
    vol_job = ui_jobs.get_job(vol_key)
    if vol_job is None:
        if st.button("Measure pocket descriptors", key=f"build_vol_{rhea}"):
            ui_jobs.start_job(vol_key, seed,
                              lambda h, s=seed, m=list(fam), a=dict(msa): workers.volume_batch_worker(h, s, m, a))
            st.rerun()
        return
    if vol_job.get("status") == "running":
        with st.spinner("Measuring pockets (AlphaFold + fpocket)…"):
            time.sleep(1.5)
        st.rerun()
        return
    res = vol_job.get("result") or {}
    if res.get("err"):
        st.warning(f"Pocket measurement failed: {res['err']}")
        return
    seed_row = res.get("seed_row")
    rows = ([seed_row] if seed_row else []) + list(res.get("rows") or [])
    table = [_descriptor_row(r) for r in rows]
    st.dataframe([{k: v for k, v in r.items() if k != "_skip"} for r in table], hide_index=True)
    skips = [f"{r['accession']}: {r['_skip']}" for r in table if r.get("_skip")]
    if skips:
        st.caption("Skipped: " + " · ".join(skips))
    st.caption("Measured fpocket descriptors at the conserved pocket across orthologs "
               "(seed row = reference). Compare, but don't over-read — bigger or different "
               "may or may not change substrate scope.")


def _render_branch(b):
    name = b.get("protein_name") or "(unnamed)"
    ec = b.get("ec") or "—"
    label, _ = relevance_tier_badge(b.get("tier") or "unclear")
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
        if hits and not err:
            _render_family_section(b, hits)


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
