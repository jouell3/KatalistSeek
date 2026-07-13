"""Mode 1 view: grounded candidate dossier, grouped by producing reaction.
Filters (grounding type + organism) live in the page body, not the sidebar.

Presentation: the target panel is wrapped in a bordered card, and the grounding /
relevance / reviewed tags render as pill badges (theme.pill / theme.chip). The badge
COLOURS are unchanged — they come straight from ui.grounding_badge etc. and carry
meaning (grounded / inferred / unknown)."""
import time
import streamlit as st
from collections import OrderedDict
from ..ui import draw_molecule, draw_reaction, grounding_badge, natural_signal_badge, claim_link_md, relevance_tier_badge
from ..depict import reaction_depiction
from .. import ui_jobs, workers
from ._guide_widgets import page_help_expander
from .theme import pill, chip


@st.cache_data(show_spinner=False)
def _depiction(rhea_num: str):
    return reaction_depiction(rhea_num)


def _render_reaction_group(head, group, relevance=None):
    """Render one producing-reaction and its candidate cards. `relevance` is a serialized
    ReactionRelevance dict (or None) — when present, show the tier badge + role + rationale."""
    rhea_id = head.get("rhea_id")
    rhea_num = str(rhea_id).split(":")[-1] if rhea_id else ""
    dep = _depiction(rhea_num) if rhea_num else None
    img = draw_reaction(dep["reactant_smiles"], dep["product_smiles"]) if dep and dep["drawable"] else None
    if relevance:
        label, color = relevance_tier_badge(relevance["tier"])
        role = f" &nbsp; {relevance['role']}" if relevance.get("role") else ""
        st.markdown(pill(label, color) + role, unsafe_allow_html=True)
    if img is not None:
        st.image(img)
        st.markdown(f"**{head.get('reaction_equation') or rhea_id}**")
        if dep["undrawable"]:
            st.caption("not shown (no drawable structure): " + ", ".join(dep["undrawable"]))
    else:
        st.markdown(f"### {head.get('reaction_equation') or rhea_id or '(reaction)'}")
    if head.get("rhea_url"):
        st.caption(f"[{rhea_id}]({head['rhea_url']})")
    if relevance and relevance.get("rationale"):
        st.caption(f"_{relevance['rationale']}_ — inferred by {relevance['reasoning']['model']}")
    for c in group:
        text, color = grounding_badge(c.get("grounding"))
        reviewed = c.get("reviewed")
        with st.container(border=True):
            st.markdown(
                f"**{c.get('protein_name') or '(unnamed)'}** — {c.get('organism') or '?'} &nbsp; "
                f"{pill(text, color)} &nbsp; "
                f"{chip('reviewed', '#1a7f37') if reviewed else chip('TrEMBL')}",
                unsafe_allow_html=True)
            ec_claim = c.get("ec") or c.get("reaction_ec")
            st.markdown(f"Accession: {claim_link_md(c.get('accession'))} &nbsp;·&nbsp; "
                        f"EC: {claim_link_md(ec_claim)}")


def _render_enzymeless_reaction(m):
    """A curated producing reaction with a grounded EC but NO UniProt enzyme sequence — the
    reaction is real, the enzyme is unknown (never invented). Rendered under the orange banner."""
    rhea_id = m.get("rhea_id")
    rhea_num = str(rhea_id).split(":")[-1] if rhea_id else ""
    dep = _depiction(rhea_num) if rhea_num else None
    img = draw_reaction(dep["reactant_smiles"], dep["product_smiles"]) if dep and dep["drawable"] else None
    with st.container(border=True):
        if img is not None:
            st.image(img)
        st.markdown(f"**{m.get('equation') or rhea_id}**")
        if m.get("rhea_url"):
            st.caption(f"[{rhea_id}]({m['rhea_url']})")
        ec = m.get("ec")
        st.markdown(pill("no grounded enzyme sequence", "#b35900")
                    + f" &nbsp; EC {claim_link_md(ec) if ec else '—'}", unsafe_allow_html=True)
        st.caption("Reaction curated in Rhea, but no UniProt protein carries this EC or "
                   "cross-references it — a real gap (enzyme unknown), never invented.")


def render():
    page_help_expander("mode1")
    dossier = st.session_state.get("dossier")
    if not dossier:
        st.info("Enter a molecule and click Run.")
        return

    # --- Target panel (bordered card) ---
    with st.container(border=True):
        left, right = st.columns([1, 2])
        smi = dossier.get("smiles")
        with left:
            if smi and smi.get("value"):
                img = draw_molecule(smi["value"])
                if img is not None:
                    st.image(img, caption=dossier.get("target"))
        with right:
            st.subheader(dossier.get("target", ""))
            if smi and smi.get("value"):
                # SMILES verbatim in monospace -- bracket atoms like [C@H] would mangle a Markdown link.
                st.markdown(f"**SMILES:** `{smi.get('value')}`")
                prov = smi.get("provenance")
                if isinstance(prov, dict) and prov.get("url"):
                    st.caption(f"source: [{prov.get('source')} {prov.get('record_id')}]({prov['url']})")
            sig = dossier.get("natural_signal")
            if sig:
                text, color = natural_signal_badge(sig)
                st.markdown(f"**Natural-product signal:** {pill(text, color)}", unsafe_allow_html=True)
                orgs = sig.get("organisms") if isinstance(sig, dict) else None
                if orgs:
                    st.caption("Reported in: " + ", ".join(orgs))
            if dossier.get("np_note"):
                st.caption(dossier["np_note"])

    st.divider()

    # --- Refusal / issue panel ---
    if not dossier.get("grounded"):
        st.warning(f"**Not grounded** — {dossier.get('message', '')}")
    else:
        st.success(dossier.get("message", ""))

        # --- Relevance ranking: gated reason job (local auto / cloud manual) ---
        raw = st.session_state.get("dossier_raw")
        rank = ui_jobs.get_job("rank")
        if raw and raw.get("grounded") and raw.get("candidates"):
            auto = st.session_state.get("rank_auto", False)
            if rank is None:
                if auto or st.button("Rank by relevance"):
                    backend = "ollama" if st.session_state.get("backend", "local") == "local" else "anthropic"
                    result = raw                                   # capture on the script thread
                    ui_jobs.start_job("rank", raw.get("target", ""),
                                      lambda h: workers.rank_worker(h, result, backend))
                    st.rerun()
            elif rank["status"] == "error":
                st.warning(f"Ranking unavailable ({rank['error']}) — showing grounded order.")

        ranked = rank.get("result") if rank else None
        if ranked and not ranked.get("ranking_error") and ranked.get("reactions"):
            for r in ranked["reactions"]:
                members = r.get("members", [])
                if members:
                    _render_reaction_group(members[0], members, relevance=r.get("relevance"))
        else:
            if ranked and ranked.get("ranking_error"):
                st.warning(f"Ranking unavailable — showing grounded order. ({ranked['ranking_error']})")
            cands = dossier.get("candidates", [])
            groundings = sorted({c.get("grounding") for c in cands if c.get("grounding")})
            organisms = sorted({c.get("organism") for c in cands if c.get("organism")})
            sel_g = st.multiselect("Grounding", groundings, default=groundings)
            sel_o = st.multiselect("Organism", organisms, default=organisms)
            filtered = [c for c in cands if c.get("grounding") in sel_g
                        and (not c.get("organism") or c.get("organism") in sel_o)]
            groups = OrderedDict()
            for c in filtered:
                groups.setdefault(c.get("rhea_id"), []).append(c)
            if not groups:
                st.info("No candidates match the current filters.")
            for rhea_id, group in groups.items():
                _render_reaction_group(group[0], group)

        if rank and rank["status"] == "running":
            with st.spinner("Ranking candidates by relevance…"):
                time.sleep(1.5)
            st.rerun()

    # Producing reactions that are curated in Rhea but have NO grounded enzyme sequence —
    # shown below the grounded ones under an orange banner (real reaction, unknown enzyme).
    enzymeless = dossier.get("enzymeless_reactions") or []
    if enzymeless:
        st.warning(f"{len(enzymeless)} curated producing reaction(s) with **no grounded enzyme "
                   f"sequence** — documented in Rhea, but no UniProt protein is linked "
                   f"(enzyme unknown, never invented).")
        for m in enzymeless:
            _render_enzymeless_reaction(m)
