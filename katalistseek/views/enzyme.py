"""Mode 2 — enzyme entry. Search a grounded UniProt enzyme, pick one, see its identity + own
catalysed reactions, and run the SAME Homologues family analysis on its sequence. THE ONE RULE:
candidates and reactions come from live UniProt/Rhea calls; nothing is invented."""
import time
import streamlit as st
from .. import ui_jobs
from .. import workers
from ..clients import uniprot
from .homologues import render_seed_family


def _run_search(query):
    acc = uniprot.resolve_accession(query)
    if acc:                                   # accession fast-path -> a single grounded entry
        s = uniprot.entry_summary(acc)
        if not s:
            return []
        from ..provenance import Provenance, Claim, now_iso
        prov = Provenance("UniProt", s["accession"], f"https://www.uniprot.org/uniprotkb/{s['accession']}/entry", now_iso())
        return [{"accession": Claim(s["accession"], "grounded", prov), "protein_name": s["protein_name"],
                 "ec": Claim(s["ec"], "grounded", prov) if s["ec"] else None,
                 "organism": s["organism"], "reviewed": s["reviewed"]}]
    return uniprot.search_enzymes(query)


def _dossier(sel):
    acc = sel["accession"].value
    ec = sel["ec"].value if sel.get("ec") else None
    summary = uniprot.entry_summary(acc) or {}
    st.subheader(sel.get("protein_name") or acc)
    st.caption(f"{acc} · {sel.get('organism') or '?'} · EC {ec or '?'} · "
               f"{summary.get('sequence_length') or '?'} aa · "
               f"{'reviewed' if sel.get('reviewed') else 'unreviewed'}")
    reactions = uniprot.catalytic_reactions(acc)
    if reactions:
        st.markdown("**Catalysed reactions (grounded):**")
        for r in reactions:
            rid = f" ([{r['rhea_id']}](https://www.rhea-db.org/rhea/{r['rhea_id'].split(':')[-1]}))" if r.get("rhea_id") else ""
            st.markdown(f"- {r.get('equation') or '(no equation)'}{rid}")
    elif ec and uniprot.enzymes_by_ec(ec):
        st.caption(f"No reaction annotated on this record; showing homologues for its EC class {ec}.")
    else:
        st.caption("No grounded reaction is annotated for this enzyme — the family analysis below "
                   "runs on its sequence regardless.")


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
            with st.expander("Abstract"):
                st.write(r["abstract"])


def _render_literature_search(protein_name, acc):
    st.markdown("### Search the literature (Europe PMC)")
    term = st.text_input("Search term", value=protein_name or "", key=f"litq_{acc}")
    narrow = st.text_input("Narrow with keywords (optional)", key=f"litn_{acc}",
                           placeholder="e.g. structure kinetics")
    patents = st.checkbox("Include patents", key=f"litp_{acc}")
    if not (term or "").strip():
        st.caption("Enter a search term to find papers on this enzyme.")
        return
    q = f"{term}||{narrow}"
    key = f"litsearch::{acc}::{q}"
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
        pkey = f"litsearch_pat::{acc}::{q}"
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


def render():
    st.title("Enzyme scope (Mode 2)")
    st.caption("Search a UniProt/SwissProt enzyme (name, gene, EC, or accession), pick one, and get "
               "its homologue family analysis — the same pocket comparison as Mode 1.")
    query = st.text_input("Enzyme", key="enzyme_query",
                          placeholder="e.g. chalcone isomerase, or an accession like P41088")
    if st.button("Search", type="primary") and query.strip():
        with st.spinner(f"Searching UniProt for “{query}”…"):
            st.session_state["enzyme_candidates"] = _run_search(query.strip())
        st.session_state.pop("enzyme_selected", None)

    cands = st.session_state.get("enzyme_candidates")
    if cands is not None and not cands:
        st.warning("No matching reviewed enzyme found. Try a different name, gene, EC, or accession.")
    elif cands:
        labels = [f"{c['accession'].value} · {c.get('protein_name') or '?'} · {c.get('organism') or '?'}"
                  f" (EC {c['ec'].value if c.get('ec') else '?'})" for c in cands]
        idx = st.selectbox("Pick the enzyme", range(len(cands)), format_func=lambda i: labels[i],
                           key="enzyme_pick")
        if st.button("Use this enzyme"):
            st.session_state["enzyme_selected"] = cands[idx]

    sel = st.session_state.get("enzyme_selected")
    if not sel:
        st.info("Search for an enzyme above to begin.")
        return

    st.divider()
    _dossier(sel)
    st.divider()
    acc = sel["accession"].value
    b = {"rhea_id": f"enzyme:{acc}", "ec": sel["ec"].value if sel.get("ec") else None,
         "seed_accession": acc, "protein_name": sel.get("protein_name")}
    render_seed_family(b, auto_substrate=True)
    # The BLAST runs in a background job; poll while it's running so its result appears without a
    # manual page refresh (Mode 1's Homologues page does the same at its page level). The MSA /
    # descriptor / interpretation steps carry their own polls inside render_seed_family.
    if (ui_jobs.get_job(f"blast::{b['rhea_id']}") or {}).get("status") == "running":
        with st.spinner("Searching Swiss-Prot…"):
            time.sleep(1.5)
        st.rerun()
    # Literature search lives at the very end — after the family analysis (Jimmy's placement).
    st.divider()
    _render_literature_search(sel.get("protein_name"), acc)
