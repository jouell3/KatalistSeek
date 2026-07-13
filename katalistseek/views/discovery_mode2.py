"""Mode 2 Discovery (Step 1): candidate substrate analogues for the picked enzyme. Display mirrors
the Mode 1 Discovery cards so the user is not lost. Grounded, no LLM — every candidate is a live
COCONUT record; the list is a set of HYPOTHESES."""
import streamlit as st
from .. import ui_jobs, workers
from ..ui import draw_molecule_highlighted, draw_molecule, draw_reaction
from ..chem import delta_highlight_atoms
from .theme import pill
from ._guide_widgets import page_help_expander


def _candidate_card(a):
    sim = (a.get("delta") or {}).get("core_fraction") or 0.0
    name, url = a.get("name") or "?", a.get("coconut_url")
    head = f"**[{name}]({url})**" if url else f"**{name}**"
    orgs = ", ".join(a.get("organisms") or [])[:80]
    badge = (pill(f"known substrate · {', '.join(a['rhea_reactions']) or 'in Rhea'}", "#2ca02c")
             if a.get("rhea_grounded") else pill("structural only", "#999999"))
    st.markdown(f"{head} · sim {sim:.0%}" + (f" · {orgs}" if orgs else ""), unsafe_allow_html=True)
    st.markdown(badge, unsafe_allow_html=True)
    hi = delta_highlight_atoms(a["smiles"], (a.get("delta") or {}).get("mcs_smarts", ""))
    img = draw_molecule_highlighted(a["smiles"], hi, size=(240, 180))
    if img:
        st.image(img, width="stretch")


_GRID_COLS = 4   # compact tiles (name + structure), so a grid beats full-width rows — mirrors Mode 1


def _candidate_grid(cards, cols_per_row=_GRID_COLS):
    """Candidate tiles in a compact grid (like Mode 1's Section-2 grid) instead of full-width rows."""
    for i in range(0, len(cards), cols_per_row):
        row = st.columns(cols_per_row)
        for col, a in zip(row, cards[i:i + cols_per_row]):
            with col, st.container(border=True):
                _candidate_card(a)


def _grounded_expander(a):
    """One grounded analogue as a single expander: label = name · sim%; body = all its Rhea
    reactions drawn as full reactions (cofactors omitted). No per-reaction buttons — it's grounded."""
    sim = (a.get("delta") or {}).get("core_fraction") or 0.0
    with st.expander(f"{a.get('name') or '?'} · sim {sim:.0%}"):
        for r in a.get("rhea_reactions") or []:
            img = draw_reaction(r.get("reactant_smiles") or [], r.get("product_smiles") or [], subimg=(220, 180))
            if img:
                st.image(img, width="stretch")
            rid = r.get("rhea_id") or ""
            link = f"[{rid}](https://www.rhea-db.org/rhea/{rid.split(':')[-1]})" if rid else ""
            eq = r.get("equation")
            st.caption(link + (f" · {eq}" if eq else ""))
            enzymes = r.get("enzymes") or []
            if enzymes:
                shown = "; ".join(
                    (f"[{e.get('name') or e['accession']}](https://www.uniprot.org/uniprotkb/{e['accession']}/entry)"
                     if e.get("accession") else (e.get("name") or "?"))
                    + (f" ({e['organism']})" if e.get("organism") else "")
                    for e in enzymes[:6])
                more = f" · +{len(enzymes) - 6} more" if len(enzymes) > 6 else ""
                st.caption(f"enzyme(s): {shown}{more}")


def render():
    page_help_expander("discovery")
    st.title("Mode 2 Discovery — candidate substrates")
    sel = st.session_state.get("enzyme_selected")
    if not sel:
        st.info("Pick an enzyme on the **Enzyme scope** page first — this proposes analogue substrates for it.")
        return
    acc = sel["accession"].value
    st.caption(f"Candidate substrates for **{sel.get('protein_name') or acc}** ({acc}). These are "
               "structurally-similar natural products — HYPOTHESES, not evidence of activity.")
    hits = ((ui_jobs.get_job(f"blast::enzyme:{acc}") or {}).get("result") or {}).get("hits") or []
    key = f"mode2disc::{acc}"
    ui_jobs.start_job(key, acc, lambda h, a=acc, hh=list(hits): workers.candidate_substrates_worker(h, a, hh))
    job = ui_jobs.get_job(key) or {}
    if job.get("status") == "running":
        import time
        with st.spinner("Finding candidate substrates…"):
            time.sleep(1.0)
        st.rerun(); return
    res = job.get("result") or {}
    if res.get("err"):
        st.warning(f"Discovery failed: {res['err']}"); return
    payload = res.get("payload") or {}
    if not payload.get("source"):
        st.info("No annotated reaction on this enzyme or its homologues — can't derive a native substrate."); return
    natives = payload.get("native") or []
    src = payload["source"]
    st.markdown(f"**Enzyme reaction** ({'from this enzyme' if src=='seed' else 'from '+src}, {payload.get('rhea_id')}):")
    er = payload.get("enzyme_reaction") or {}
    rxn_img = draw_reaction(er.get("reactant_smiles") or [], er.get("product_smiles") or [], subimg=(240, 190))
    if rxn_img:
        st.image(rxn_img, caption="the reaction the search substrate comes from (cofactors omitted)", width="content")
    else:                                        # no drawable product side — fall back to the substrate structure
        for n in natives:
            img = draw_molecule(n["smiles"], size=(220, 170))
            if img: st.image(img, caption=n["chebi"], width="content")
    analogues = payload.get("analogues") or []
    if not analogues:
        st.caption("No similar natural products found in COCONUT for this substrate."); return
    grounded = [a for a in analogues if a.get("rhea_grounded")]
    ungrounded = [a for a in analogues if not a.get("rhea_grounded")]
    # Two sections, mirroring the Mode 1 discovery buckets.
    if grounded:
        st.markdown(f"### Analogue substrates with a Rhea reference ({len(grounded)})")
        for a in grounded:
            _grounded_expander(a)
    if ungrounded:
        st.markdown(f"### No enzymatic reaction found for these analogue molecules ({len(ungrounded)})")
        st.caption("Not documented in Rhea — but they are natural products, worth a look.")
        _candidate_grid(ungrounded)
