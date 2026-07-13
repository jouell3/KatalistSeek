"""Mode 2 — enzyme entry. Search a grounded UniProt enzyme, pick one, see its identity + own
catalysed reactions, and run the SAME Homologues family analysis on its sequence. THE ONE RULE:
candidates and reactions come from live UniProt/Rhea calls; nothing is invented.

Layout mirrors Mode 1: the search and the pick each sit in a bordered command card (input
left, primary action right), and the enzyme dossier is wrapped in a card like Mode 1's target
panel. Logic is unchanged."""
import time
import streamlit as st
from .. import ui_jobs
from .. import workers
from ..clients import uniprot
from ._examples import MODE2_EXAMPLES
from .homologues import render_seed_family, _render_literature_search
from .theme import chip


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
    meta = (f"{acc} · {sel.get('organism') or '?'} · EC {ec or '?'} · "
            f"{summary.get('sequence_length') or '?'} aa")
    reviewed = sel.get("reviewed")
    st.markdown(
        f"<span style='color:#69707f;font-size:0.85rem'>{meta}</span> &nbsp; "
        + (chip("reviewed", "#1a7f37") if reviewed else chip("unreviewed")),
        unsafe_allow_html=True)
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


def _use_enzyme_example(value):
    """Chip on_click callback: set the enzyme_query widget value + the run flag. Runs before the
    rerun re-creates the widget, so setting the widget-keyed `enzyme_query` is allowed here (doing
    it inside the click body — after the widget is instantiated — raises StreamlitAPIException)."""
    st.session_state["enzyme_query"] = value
    st.session_state["_ex2_run"] = value


def render():
    st.title("Enzyme scope (Mode 2)")
    st.caption("Search a UniProt/SwissProt enzyme (name, gene, EC, or accession), pick one, and get "
               "its homologue family analysis — the same pocket comparison as Mode 1.")

    # Search command card (mirrors Mode 1's target/Run header).
    with st.container(border=True):
        s1, s2 = st.columns([4, 1], vertical_alignment="bottom")
        with s1:
            query = st.text_input("Enzyme", key="enzyme_query",
                                  placeholder="e.g. chalcone isomerase, or an accession like P41088")
        with s2:
            search = st.button("Search", type="primary", width="stretch")

    st.caption("Examples — click to try:")
    ecols = st.columns(len(MODE2_EXAMPLES))
    for col, (label, value) in zip(ecols, MODE2_EXAMPLES):
        with col:
            # on_click runs BEFORE the rerun re-instantiates the widget — the only place we may set
            # the widget-keyed `enzyme_query` (writing it after the text_input is instantiated raises
            # StreamlitAPIException). It also sets the run flag the guard below consumes.
            st.button(label, key=f"ex2_{value}", width="stretch",
                      on_click=_use_enzyme_example, args=(value,))

    ex = st.session_state.pop("_ex2_run", None)
    if (search and query.strip()) or ex:
        q = ex or query.strip()
        with st.spinner(f'Searching UniProt for "{q}"...'):
            st.session_state["enzyme_candidates"] = _run_search(q)
        st.session_state.pop("enzyme_selected", None)

    cands = st.session_state.get("enzyme_candidates")
    if cands is not None and not cands:
        st.warning("No matching reviewed enzyme found. Try a different name, gene, EC, or accession.")
    elif cands:
        # Pick card (input left, action right — same shape as the search card).
        with st.container(border=True):
            p1, p2 = st.columns([4, 1], vertical_alignment="bottom")
            labels = [f"{c['accession'].value} · {c.get('protein_name') or '?'} · {c.get('organism') or '?'}"
                      f" (EC {c['ec'].value if c.get('ec') else '?'})" for c in cands]
            with p1:
                idx = st.selectbox("Pick the enzyme", range(len(cands)),
                                   format_func=lambda i: labels[i], key="enzyme_pick")
            with p2:
                use = st.button("Use this enzyme", width="stretch")
        if use:
            st.session_state["enzyme_selected"] = cands[idx]

    sel = st.session_state.get("enzyme_selected")
    if not sel:
        st.info("Search for an enzyme above to begin.")
        return

    st.divider()
    # Enzyme dossier in a card, like Mode 1's target panel.
    with st.container(border=True):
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
