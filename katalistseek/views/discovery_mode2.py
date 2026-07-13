"""Mode 2 Discovery (Step 1): candidate substrate analogues for the picked enzyme. Display mirrors
the Mode 1 Discovery cards so the user is not lost. Grounded, no LLM — every candidate is a live
COCONUT record; the list is a set of HYPOTHESES."""
import time
import streamlit as st
from .. import ui_jobs, workers
from ..ui import draw_molecule_highlighted, draw_molecule, draw_reaction
from ..chem import delta_highlight_atoms
from .theme import pill
from ._guide_widgets import page_help_expander


_FAMILY_MAX = 10   # seed + top-9 homologues


def _family_members(acc, sel, hits):
    """Seed (native reference) + top-9 homologues by identity, seed excluded from the homologue list."""
    members = [{"accession": acc, "protein_name": sel.get("protein_name"),
                "organism": sel.get("organism"), "is_seed": True}]
    homs = []
    for h in hits:
        a = h["accession"]
        hacc = a["value"] if isinstance(a, dict) else a.value
        if hacc == acc:
            continue
        homs.append({"accession": hacc, "protein_name": h.get("protein_name"),
                     "organism": h.get("organism"), "is_seed": False, "identity": h.get("identity") or 0.0})
    homs.sort(key=lambda m: m["identity"], reverse=True)
    return members + [{k: v for k, v in m.items() if k != "identity"} for m in homs[:_FAMILY_MAX - 1]]


def _render_rank_table(res, analog_name):
    """Render one model's ranked family pocket-fit: badge + hypotheses disclaimer + a narrow table
    (protein[seed starred] · accession · volume · hydrophobicity · likelihood) + a 'Why these scores?'
    popover (overall reasoning + per-row rationale). Popover, NOT expander — this renders inside the
    grounded-analogue expander and Streamlit forbids nested expanders."""
    rows = res.get("rows") or []
    st.markdown(f"**Likelihood each family pocket accepts _{analog_name}_** "
                f"<span style='color:gray;font-size:0.85em'>· scored by {res.get('model')} (inferred)</span>",
                unsafe_allow_html=True)
    st.caption("⚠ Hypotheses from pocket geometry — not experimentally validated. Treat as leads to "
               "test, not evidence of activity.")
    st.dataframe(
        [{"protein": ("★ " if r.get("is_seed") else "") + (r.get("protein_name") or r["accession"]),
          "accession": r["accession"],
          "volume Å³": round((r.get("descriptors") or {}).get("volume", 0.0)),
          "hydrophobicity": round((r.get("descriptors") or {}).get("hydrophobicity", 0.0)),
          "likelihood (1–5)": r.get("score")}
         for r in rows],
        hide_index=True)
    skipped = res.get("skipped") or []
    if skipped:
        st.caption("No measurable pocket (not scored): "
                   + ", ".join(f"{s.get('protein_name') or s['accession']}" for s in skipped))
    if res.get("reasoning") or any(r.get("rationale") for r in rows):
        with st.popover("Why these scores?"):
            if res.get("reasoning"):
                st.write(res["reasoning"])
            for r in rows:
                if r.get("rationale"):
                    star = "★ " if r.get("is_seed") else ""
                    st.markdown(f"**{star}{r.get('protein_name') or r['accession']}** "
                                f"({r.get('score')}) — {r['rationale']}")


def _render_pocket_fit(a, acc, sel, native_smiles, hits, backend, slot):
    """On-demand: rank the family's measured pockets by likelihood of accepting analogue `a`.
    `slot` is a per-render position string (unique across the grounded + ungrounded lists), used
    for widget/job keys instead of the raw SMILES — duplicate-SMILES analogues would otherwise
    collide on both the button key and the rank-job key."""
    analog = a["smiles"]
    if not st.button("Which homologue could accept this?", key=f"pfit_{acc}_{slot}"):
        # keep rendering once the ranking job exists (persist across reruns)
        if not ui_jobs.get_job(f"pocket_rank::{slot}::{acc}"):
            return
    if not native_smiles:
        st.caption("No native substrate resolved — can't compare pockets."); return
    # Stage 1: family descriptors (resolved once per enzyme, reused across analogues)
    fkey = f"family_pockets::{acc}"
    ui_jobs.start_job(fkey, acc, lambda h, m=_family_members(acc, sel, hits): workers.family_pockets_worker(h, m))
    fjob = ui_jobs.get_job(fkey) or {}
    if fjob.get("status") == "running":
        with st.spinner("Measuring family pockets (fpocket)…"):
            time.sleep(1.0)
        st.rerun(); return
    fres = fjob.get("result") or []
    if isinstance(fres, dict) and fres.get("err"):
        st.warning(fres["err"]); return
    # Stage 2: comparative ranking for THIS analogue
    rkey = f"pocket_rank::{slot}::{acc}"
    ui_jobs.start_job(rkey, analog, lambda h, mm=list(fres), n=native_smiles, b=backend:
                      workers.pocket_rank_worker(h, analog, n, mm, b))
    rjob = ui_jobs.get_job(rkey) or {}
    if rjob.get("status") == "running":
        with st.spinner("Reasoning over pocket geometry…"):
            time.sleep(1.0)
        st.rerun(); return
    res = rjob.get("result") or {}
    if not res.get("ok"):
        st.warning(res.get("message") or "Ranking unavailable."); return
    _render_rank_table(res, a.get("name") or analog)
    # Cloud second opinion — only when the primary ran local (translated backend == "ollama").
    # Reuses pocket_rank_worker with the cloud engine; on-demand (billed), never auto-fires.
    if backend == "ollama":
        ckey = f"pocket_rank_cloud::{slot}::{acc}"
        cjob = ui_jobs.get_job(ckey)
        if cjob is None:
            if st.button("Second opinion (cloud)", key=f"so_pfit_{acc}_{slot}"):
                ui_jobs.start_job(ckey, "cloud", lambda h, mm=list(fres), n=native_smiles:
                                  workers.pocket_rank_worker(h, analog, n, mm, "anthropic"))
                st.rerun()
        elif cjob.get("status") == "running":
            with st.spinner("Cloud second opinion…"):
                time.sleep(1.0)
            st.rerun()
        else:
            cres = cjob.get("result") or {}
            if cres.get("ok"):
                _render_rank_table(cres, a.get("name") or analog)
            elif cres.get("message"):
                st.warning(cres["message"])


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


def _candidate_grid(cards, acc, sel, native_smiles, hits, backend, cols_per_row=_GRID_COLS):
    """Candidate tiles in a compact grid (like Mode 1's Section-2 grid) instead of full-width rows."""
    for i in range(0, len(cards), cols_per_row):
        row = st.columns(cols_per_row)
        for col, (j, a) in zip(row, list(enumerate(cards))[i:i + cols_per_row]):
            with col, st.container(border=True):
                _candidate_card(a)
                _render_pocket_fit(a, acc, sel, native_smiles, hits, backend, slot=f"u{j}")


def _grounded_expander(a, acc, sel, native_smiles, hits, backend, slot):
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
        _render_pocket_fit(a, acc, sel, native_smiles, hits, backend, slot=slot)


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
    # make_llm accepts only "ollama"/"anthropic" — translate the UI label before it reaches the
    # worker (matches mode1.py); passing "local"/"cloud" through raises ValueError inside the
    # worker, which swallows it into an "unavailable" message and the ranking never renders.
    backend = "ollama" if st.session_state.get("backend", "local") == "local" else "anthropic"
    key = f"mode2disc::{acc}"
    ui_jobs.start_job(key, acc, lambda h, a=acc, hh=list(hits): workers.candidate_substrates_worker(h, a, hh))
    job = ui_jobs.get_job(key) or {}
    if job.get("status") == "running":
        with st.spinner("Finding candidate substrates…"):
            time.sleep(1.0)
        st.rerun(); return
    res = job.get("result") or {}
    if res.get("err"):
        st.warning(f"Discovery failed: {res['err']}"); return
    payload = res.get("payload") or {}
    native_smiles = ((payload.get("native") or [{}])[0]).get("smiles")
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
            if img: st.image(img, caption=n.get("chebi"), width="content")
    analogues = payload.get("analogues") or []
    if not analogues:
        st.caption("No similar natural products found in COCONUT for this substrate."); return
    grounded = [a for a in analogues if a.get("rhea_grounded")]
    ungrounded = [a for a in analogues if not a.get("rhea_grounded")]
    # Two sections, mirroring the Mode 1 discovery buckets.
    if grounded:
        st.markdown(f"### Analogue substrates with a Rhea reference ({len(grounded)})")
        for i, a in enumerate(grounded):
            _grounded_expander(a, acc, sel, native_smiles, hits, backend, slot=f"g{i}")
    if ungrounded:
        st.markdown(f"### No enzymatic reaction found for these analogue molecules ({len(ungrounded)})")
        st.caption("Not documented in Rhea — but they are natural products, worth a look.")
        _candidate_grid(ungrounded, acc, sel, native_smiles, hits, backend)
