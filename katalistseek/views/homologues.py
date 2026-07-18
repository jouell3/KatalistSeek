"""Homologues view: fan out BLAST over the ranked producing reactions — one Swiss-Prot search
per relevant (tier 1+2) Rhea reaction, each in its own expander. Reads the 'rank' job for the
reactions and starts one 'blast::<rhea_id>' job per branch (view-orchestrates, like discovery)."""
import html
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


_VERDICT_BADGE = {"seed": "★ reference", "identical": "✓ same architecture",
                  "differs": "⚠ differs", "rearranged": "⚠ rearranged",
                  "retrieval_failed": "⚠ retrieval failed",
                  "no_seed_baseline": "—"}


def _domain_member_set(norm, seed):
    """Non-seed homologues, most-similar first, capped at 15 (matches the MSA cap). Applied
    independently of the family-coherence gate."""
    members = [h for h in norm if h.get("accession") != seed]
    members.sort(key=lambda h: (h.get("identity") or 0), reverse=True)
    return members[:15]


def _domain_flag_text(row):
    """Grounded, human note for a member row, derived from its deterministic verdict."""
    verdict = row.get("verdict")
    if verdict in ("seed", "identical", "no_seed_baseline"):
        return ""
    if verdict == "retrieval_failed":
        return "retrieval failed"
    bits = []
    if row.get("missing"):
        bits.append("lacks " + ", ".join(row["missing"]))
    if row.get("extra"):
        bits.append("has additional " + ", ".join(row["extra"]))
    if verdict == "rearranged" and not bits:
        bits.append("domain order/count differs")
    return "; ".join(bits)


def _seed_caption(seed_row):
    """Grounded seed-state message for the domain panel. Distinguishes a seed whose OWN
    InterPro fetch FAILED (retrieval failure — say so loudly) from a seed that was fetched
    fine but simply carries no Pfam annotation (grounded empty). Returns (kind, text) where
    kind is 'error' | 'empty' | 'ok'; text is '' when kind == 'ok'."""
    if not seed_row:
        return ("ok", "")
    if seed_row.get("error"):
        return ("error", f"The seed enzyme's Pfam domains could not be retrieved from InterPro "
                         f"({seed_row['error']}) — this is a retrieval failure, not a 'no domains' result.")
    if not seed_row.get("domains"):
        return ("empty", "The seed enzyme has no Pfam domains in InterPro — a seed-vs-member "
                        "comparison isn't possible, but members' architectures are still shown.")
    return ("ok", "")


def _domains_arch_str(domains):
    return " → ".join(d.get("pfam_acc") for d in domains) if domains else "—"


def _domain_table(rows):
    table = [{"": _VERDICT_BADGE.get(r.get("verdict"), r.get("verdict") or ""),
              "organism": r.get("organism") or r.get("accession"),
              "accession": r.get("accession"),
              "Pfam architecture": _domains_arch_str(r.get("domains")),
              "note": _domain_flag_text(r),
              "source": (r.get("provenance") or {}).get("url")} for r in rows]
    st.dataframe(table, hide_index=True, width="stretch",
                 column_config={"source": st.column_config.LinkColumn("source")})


def _render_domain_section(b, hits):
    """Grounded Pfam domain-architecture panel. Rendered inside the family section but
    INDEPENDENT of the coherence gate — differing architecture often explains an incoherent
    family, so it is most useful exactly when the MSA/pocket block is suppressed."""
    rhea, seed = b["rhea_id"], b["seed_accession"]
    members = _domain_member_set(_normalize_hits(hits), seed)
    dkey = f"domains::{rhea}"
    job = ui_jobs.get_job(dkey)
    if job is None:
        st.caption("Fetch each homologue's Pfam domain architecture (via InterPro) and compare it "
                   "to the seed enzyme's — a grounded check on whether the family members are "
                   "structurally comparable. Differing architecture often explains an incoherent family.")
        if st.button("Show domain architecture", key=f"build_dom_{rhea}"):
            ui_jobs.start_job(dkey, seed,
                              lambda h, s=seed, m=list(members): workers.domains_worker(h, s, m))
            st.rerun()
        return
    if job.get("status") == "running":
        with st.spinner("Fetching Pfam domains (InterPro)…"):
            time.sleep(1.5)
        st.rerun()
        return
    res = job.get("result") or {}
    err = res.get("err") or (job.get("error") if job.get("status") == "error" else None)
    if err:
        st.warning(f"Domain architecture unavailable: {err}")
        return
    seed_row = res.get("seed_row")
    members_rows = list(res.get("rows") or [])
    # seed pinned first; only genuinely comparable-and-different members are surfaced above the
    # rest — 'identical' and 'no_seed_baseline' (nothing to flag, no baseline) stay in group 2.
    _FLAGGED = {"differs", "rearranged", "retrieval_failed"}
    flagged = [r for r in members_rows if r.get("verdict") in _FLAGGED]
    rest = [r for r in members_rows if r.get("verdict") not in _FLAGGED]
    rows = ([seed_row] if seed_row else []) + flagged + rest
    kind, text = _seed_caption(seed_row)
    if kind == "error":
        st.warning(text)
    elif kind == "empty":
        st.caption(text)
    _domain_table(rows)
    st.caption("Pfam domains via InterPro; each member's architecture compared to the seed by exact "
               "accession match. Grounded retrieval — no model, no prediction.")


def _interpretation_target(rhea_id, session_target):
    """A Mode-2 enzyme branch (rhea_id 'enzyme:<acc>') has no target molecule — don't leak the
    last Mode-1 target_name into its interpretation prompt."""
    return None if str(rhea_id or "").startswith("enzyme:") else session_target


def _fmt_window(slic, center_idx, conserved):
    """One ±window slice as HTML: flanks muted + slightly smaller; centre residue bold, one size
    bigger, isolated by a small gap on each side (green if conserved, red if not)."""
    c = "#1a7f37" if conserved else "#cf222e"
    left, ctr, right = slic[:center_idx], slic[center_idx:center_idx + 1], slic[center_idx + 1:]
    return (f"<span style='color:#9aa0aa;font-size:0.8em'>{html.escape(left)}</span>"
            f"<b style='color:{c};font-size:1.2em;margin:0 4px'>{html.escape(ctr)}</b>"
            f"<span style='color:#9aa0aa;font-size:0.8em'>{html.escape(right)}</span>")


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
        st.caption("Each column is a seed binding residue (±3 neighbours); the centre residue is "
                   "bold — green if conserved, red if it diverges. Read down a column to see where "
                   "orthologs diverge; the last row counts conserved orthologs.")
        # seed's centre residue per pocket column (the conservation reference)
        seed_center = {}
        for p in pockets:
            col = cols.get(p["position"])
            slic = window(alignment, col, w=POPOVER_WINDOW).get(seed, "") if col is not None else ""
            ci = min(col, POPOVER_WINDOW) if col is not None else 0
            seed_center[p["position"]] = slic[ci:ci + 1] if slic else None
        labels = [f"{p['amino_acid']}{p['position']}" for p in pockets]
        head = ("<tr><th style='text-align:left'>organism</th><th>accession</th>"
                + "".join(f"<th>{html.escape(l)}</th>" for l in labels) + "</tr>")
        counts = {p["position"]: 0 for p in pockets}
        n_members, body = 0, []
        for acc in order:
            is_seed = acc == seed
            n_members += 0 if is_seed else 1
            cells = []
            for p in pockets:
                col = cols.get(p["position"])
                slic = window(alignment, col, w=POPOVER_WINDOW).get(acc, "") if col is not None else ""
                if col is None or not slic:
                    cells.append("—"); continue
                ci = min(col, POPOVER_WINDOW)
                conserved = slic[ci:ci + 1] == seed_center[p["position"]]
                if conserved and not is_seed:
                    counts[p["position"]] += 1
                cells.append(_fmt_window(slic, ci, conserved))
            body.append("<tr><td style='text-align:left'>" + html.escape(organisms.get(acc) or acc) + "</td>"
                        f"<td>{html.escape(acc)}</td>"
                        + "".join(f"<td style='font-family:monospace'>{c}</td>" for c in cells) + "</tr>")
        summary = ("<tr><td style='text-align:left'><b>conserved</b></td><td></td>"
                   + "".join(f"<td>{counts[p['position']]} / {n_members}</td>" for p in pockets) + "</tr>")
        st.markdown("<div style='overflow-x:auto'><table>"
                    + head + "".join(body) + summary + "</table></div>", unsafe_allow_html=True)
        # Surface the pocket-residue labels in markdown too (stable for tests + quick scan).
        st.markdown("Pocket columns: " + " · ".join(f"`{p['amino_acid']}{p['position']}`" for p in pockets))


def _render_lit_results(heading, payload):
    results = payload.get("results") or []
    hit = payload.get("hit_count") or 0
    st.markdown(f"**{heading}** — {hit} result(s), showing newest {len(results)}")
    if hit > 40:
        st.caption("Lots of results — add keywords above to narrow (e.g. an organism, 'structure', 'kinetics').")
    if not results:
        st.caption("No results — try a broader term.")
        return
    for r in results:
        title = r.get("title") or "(untitled)"
        url = r.get("url")
        link = f"[{title}]({url})" if url else title
        oa = " · 🟢 open access" if r.get("is_open_access") else ""
        venue = r.get("journal") or ("Patent" if r.get("source") == "PAT" else (r.get("source") or ""))
        st.markdown(f"- {link} — {r.get('authors') or ''} · {venue} {r.get('year') or ''}{oa}")
        if r.get("abstract"):
            with st.popover("Abstract"):   # popover, not expander -> nests inside the Mode-1 branch expander
                st.write(r["abstract"])
    web_url = payload.get("web_url")
    if web_url and hit > len(results):
        st.markdown(f"[See all {hit} results on Europe PMC ↗]({web_url})")


def _render_literature_search(protein_name, acc, *, auto=True, wkey=None):
    # wkey namespaces the widget + job keys. Mode 2 (a single enzyme) leaves it None -> keyed by acc.
    # Mode 1 passes the branch's rhea_id, because the SAME seed enzyme can top several reactions
    # (several branches) and acc alone would collide -> StreamlitDuplicateElementKey crashes the page.
    k = wkey or acc
    st.markdown("### Search the literature (Europe PMC)")
    term = st.text_input("Search term", value=protein_name or "", key=f"litq_{k}")
    narrow = st.text_input("Narrow with keywords (optional)", key=f"litn_{k}",
                           placeholder="e.g. structure kinetics")
    patents = st.checkbox("Include patents", key=f"litp_{k}")
    if not (term or "").strip():
        st.caption("Enter a search term to find papers on this enzyme.")
        return
    q = f"{term}||{narrow}"
    key = f"litsearch::{k}::{q}"
    # Mode 2 (auto) searches as soon as a term is present. Mode 1 (auto=False; many branches
    # rendered at once) defers the Europe PMC call behind a Search button, then keeps rendering
    # once the job exists so results persist across reruns.
    if not (auto or st.button("Search", key=f"litbtn_{k}") or ui_jobs.get_job(key)):
        return
    ui_jobs.start_job(key, q, lambda h, t=term, n=narrow: workers.literature_search_worker(h, t, narrow=n))
    job = ui_jobs.get_job(key) or {}
    if job.get("status") == "running":
        with st.spinner("Searching Europe PMC…"):
            time.sleep(1.0)
        st.rerun()
        return
    res = job.get("result") or {}
    if res.get("err"):
        st.warning(f"Literature search failed: {res['err']}")
        return
    _render_lit_results("Papers & preprints", res.get("payload") or {})
    if patents:
        pkey = f"litsearch_pat::{k}::{q}"
        ui_jobs.start_job(pkey, q, lambda h, t=term, n=narrow: workers.literature_search_worker(h, t, narrow=n, patents=True))
        pjob = ui_jobs.get_job(pkey) or {}
        if pjob.get("status") == "running":
            with st.spinner("Searching patents…"):
                time.sleep(1.0)
            st.rerun()
            return
        pres = pjob.get("result") or {}
        if pres.get("err"):
            st.warning(pres["err"])
        else:
            _render_lit_results("Patents", pres.get("payload") or {})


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
        st.caption("Build a multiple-sequence alignment of the up-to-15 closest homologues (≥50% "
                   "identity to the seed enzyme). Once built, you can see how the grounded pocket "
                   "residues are conserved across the family, and download the full alignment.")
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


def _render_one_interpretation(res):
    """Render one advisory interpretation result (or its friendly failure caption)."""
    if not res:
        return
    if not res.get("ok"):
        st.caption(res.get("message", "interpretation unavailable"))
        return
    st.markdown(f"### Interpretation by {res.get('model')}")
    st.markdown(f"**What these numbers mean** — {res.get('metrics_meaning', '')}")
    st.markdown(f"**What your family shows** — {res.get('family_reading', '')}")
    st.markdown(f"**Where to look first** — {res.get('where_to_look', '')}")


def _render_summary_popover(b, rows):
    """Advisory LLM reading of the descriptor table, behind a popover. Buttons start background
    jobs (no auto-rerun); the user reopens the popover to read results. Primary runs on the default
    backend; a cloud second opinion is offered only when the primary was local."""
    rhea = b["rhea_id"]
    # The header stores the backend as a UI label ("local"/"cloud"); make_llm expects the engine
    # name ("ollama"/"anthropic"). Translate before handing it to the worker — mirroring mode1.py /
    # discovery.py — else make_llm raises ValueError. Keep the UI label as the job `target` so the
    # caption and the cloud-second-opinion gate (target == "local") stay correct.
    ui_backend = st.session_state.get("backend", "local")
    engine = "ollama" if ui_backend == "local" else "anthropic"
    context = {"target": _interpretation_target(b.get("rhea_id"), st.session_state.get("target_name")),
               "ec": b.get("ec"), "seed_name": b.get("protein_name")}
    table_rows = [{"accession": r.get("accession"), "organism": r.get("organism"),
                   "descriptors": r.get("descriptors")} for r in rows]
    skey, ckey = f"pocket_summary::{rhea}", f"pocket_summary_cloud::{rhea}"
    with st.popover("Interpretation of this information"):
        job = ui_jobs.get_job(skey)
        if job is None:
            st.caption(f"Generate a plain-language reading of this table (uses the {ui_backend} model).")
            if st.button("Generate", key=f"gen_sum_{rhea}"):
                ui_jobs.start_job(skey, ui_backend,
                    lambda h, e=engine, tr=table_rows, cx=context: workers.pocket_summary_worker(h, e, tr, cx))
        elif job.get("status") == "running":
            st.caption("⏳ Generating… reopen this popover in a moment.")
        else:
            res = job.get("result") or {}
            _render_one_interpretation(res)
            # cloud second opinion only when the PRIMARY was local (job target = the backend used)
            if res.get("ok") and job.get("target") == "local":
                cjob = ui_jobs.get_job(ckey)
                if cjob is None:
                    if st.button("Second opinion (cloud)", key=f"so_sum_{rhea}"):
                        ui_jobs.start_job(ckey, "cloud",
                            lambda h, tr=table_rows, cx=context: workers.pocket_summary_second_opinion_worker(h, tr, cx))
                elif cjob.get("status") == "running":
                    st.caption("⏳ Cloud second opinion… reopen this popover in a moment.")
                else:
                    _render_one_interpretation(cjob.get("result") or {})
        st.caption("⚠️ Model reading of the measured numbers — a starting point, not a result. "
                   "Nothing here has been experimentally validated. Every suggestion is a "
                   "hypothesis to test, not evidence of activity.")

    # Outside the popover: the popover can't surface live progress or an auto-arriving result
    # (Streamlit closes it on the rerun that would carry them). So show a spinner here while a
    # summary job runs — the poll also forces the rerun that renders the finished result INTO the
    # popover body — then, once done, nudge the user to reopen the popover to read it.
    summary_running = any((ui_jobs.get_job(k) or {}).get("status") == "running" for k in (skey, ckey))
    if summary_running:
        with st.spinner("Generating interpretation… (reopen the popover when this finishes)"):
            time.sleep(1.5)
        st.rerun()
    elif (ui_jobs.get_job(skey) or {}).get("status") == "done":
        st.caption("✅ Interpretation ready — reopen “Interpretation of this information” above to read it.")


def _render_volume_section(b, msa, fam):
    rhea = b["rhea_id"]
    seed = b["seed_accession"]
    if not (msa.get("pocket_residues")):
        return   # no grounded seed pocket -> anchoring impossible; Button 2 not offered
    vol_key = f"volume::{rhea}"
    vol_job = ui_jobs.get_job(vol_key)
    if vol_job is None:
        st.caption("Measure each family member's binding-pocket geometry with fpocket — volume, "
                   "hydrophobicity, polarity, SASA, druggability — anchored on the aligned pocket "
                   "residues, so you can compare how the pocket differs across orthologs.")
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
    if any("skipped" not in (r.get("descriptors") or {}) for r in rows):
        _render_summary_popover(b, rows)


_DRIFT_BADGE = {"seed": "★ seed", "same reaction": "= same",
                "differs": "✦ differs", "no annotated reaction": "—"}


def _substrate_rows_table(rows):
    table = []
    for r in rows:
        rxns = r.get("reactions") or []
        eq = "; ".join(x.get("equation") or "" for x in rxns if x.get("equation")) or "—"
        ec = "; ".join(sorted({x.get("ec") for x in rxns if x.get("ec")})) or "—"
        table.append({"": _DRIFT_BADGE.get(r.get("drift"), r.get("drift") or ""),
                      "organism": r.get("organism") or r.get("accession"),
                      "accession": r.get("accession"), "reaction": eq, "EC": ec})
    st.dataframe(table, hide_index=True, width="stretch")


def _render_substrate_scope(b, hits, *, auto=False):
    """Grounded 'substrate scope across the family': each homologue's own annotated reaction with a
    drift-vs-seed flag. Shown whenever hits exist — NOT gated on pocket-family coherence. Shared by
    both modes via render_seed_family. The section header is always rendered; the ~16-call UniProt
    fan-out itself is deferred behind a button unless `auto` (Mode 2, single branch) or the job
    already exists (already started once)."""
    if not hits:
        return
    seed, rhea = b["seed_accession"], b["rhea_id"]
    st.markdown("**Substrate scope across the family**")
    key = f"substrate::{rhea}"
    if ui_jobs.get_job(key) is None and not auto:
        st.caption("Each homologue's own annotated reaction, from UniProt.")
        if not st.button("Show substrate scope", key=f"substrate_btn_{rhea}"):
            return
    members = [{"accession": (h["accession"]["value"] if isinstance(h["accession"], dict)
                              else h["accession"].value),
                "organism": h.get("organism"), "protein_name": h.get("protein_name")}
               for h in hits[:15]]
    ui_jobs.start_job(key, seed,
                      lambda hd, m=members, s=seed: workers.substrate_scope_worker(hd, m, s))
    job = ui_jobs.get_job(key) or {}
    if job.get("status") == "running":
        with st.spinner("Reading annotated reactions across the family…"):
            time.sleep(1.0)
        st.rerun()
        return
    res = job.get("result") or {}
    if res.get("err"):
        st.warning(f"Substrate scope failed: {res['err']}")
        return
    rows = res.get("rows") or []
    if not rows:
        st.caption("No annotated reactions across the family.")
        return
    _substrate_rows_table(rows)
    if res.get("skipped"):
        st.caption(f"{len(res['skipped'])} homologue(s) skipped (annotation fetch failed).")


def render_seed_family(b, *, auto_substrate=False):
    """Start/read the seed's Swiss-Prot BLAST and render its hits + the family analysis (gate ->
    conservation popover -> descriptor table -> interpretation). Shared by Mode 1 (inside a reaction
    expander) and Mode 2 (the enzyme page, no expander). No framing of its own. `auto_substrate`
    controls whether the substrate-scope fan-out auto-fires (Mode 2, single branch) or waits for a
    button click (Mode 1, many branches rendered at once)."""
    key = f"blast::{b['rhea_id']}"
    ui_jobs.start_job(key, b["seed_accession"],
                      lambda h, s=b["seed_accession"]: workers.blast_branch_worker(h, s))
    job = ui_jobs.get_job(key) or {}
    res = job.get("result") or {}
    hits = res.get("hits") or []
    # A BLAST-level failure lands in res["err"]; an ESCAPED exception is caught by the ui_jobs runner
    # and lands in job["error"] with status "error". Surface BOTH so a failure never reads as "0".
    err = res.get("err") or (job.get("error") if job.get("status") == "error" else None)
    if hits:
        _hits_table(hits)
    if err:
        st.warning(err)
    if job.get("status") == "running":
        st.caption("Swiss-Prot BLAST in progress…")
    if hits and not err:
        _render_domain_section(b, hits)                         # ungated — precedes the coherence gate
        _render_family_section(b, hits)
        _render_substrate_scope(b, hits, auto=auto_substrate)   # independent of the coherence gate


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
    err = res.get("err") or (job.get("error") if job.get("status") == "error" else None)
    if job.get("status") == "running":
        head = "⏳ searching…"
    elif err:
        head = "⚠ failed"
    else:
        head = f"{len(hits)} homologue(s)"
    with st.expander(f"{name} · EC {ec} · {label} · {head}"):
        render_seed_family(b)
        # One literature search per branch, seeded with the branch's enzyme name. Gated by the SAME
        # family-coherence condition as the alignment/pocket work (no lit search for a trivial 1-seed
        # branch), and button-gated (auto=False) so the page doesn't fire many searches on load.
        if hits and not err and family_is_coherent(_normalize_hits(hits), b["seed_accession"]):
            _render_literature_search(b.get("protein_name"), b["seed_accession"], auto=False, wkey=b["rhea_id"])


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
