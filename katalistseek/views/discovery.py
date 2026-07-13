"""Discovery view: bridge a novel target to grounded structural analogs and reason about
whether documented enzymes could accept it. Outputs are cited HYPOTHESES, never facts.

Presentation only: the deterministic / consumes-target / pocket-fit / positive-control
badges render as pill()s (colours unchanged — they map straight through theme._resolve).
All weighted-verdict logic, job wiring, and grounding is exactly as before."""
import html
import time
from collections import Counter
import streamlit as st
from .. import ui_jobs, workers
from ..ui import (draw_molecule_highlighted, transfer_feasibility_badge,
                  draw_molecule, draw_reaction, size_delta_label,
                  positive_control_badge)
from ..chem import delta_highlight_atoms
from ._guide_widgets import page_help_expander
from .theme import pill


def _render_measured_pocket(pk):
    """Measured fpocket descriptors for a reasoned class; renders NOTHING when geometry is absent
    (e.g. fpocket unavailable or no cavity at the grounded site). Shown inline on the discovery
    card next to the reaction + enzyme + verdict, where it has context."""
    geom = (pk or {}).get("geometry")
    if not geom:
        return
    st.markdown(
        f"**Measured pocket:** volume **{geom['volume']:.0f} Å³** · hydrophobicity "
        f"**{geom['hydrophobicity']:.0f}** · polarity **{geom['polarity']:.0f}** · druggability "
        f"**{geom['druggability']:.2f}** · anchored on **{geom['residue_overlap']}** grounded residue(s)")
    cite = (geom.get("geometry") or {}).get("provenance") or {}
    if cite.get("url"):
        st.caption(f"computed by {cite.get('source')} · [{cite.get('record_id')}]({cite['url']})")


def _ec_link(ec):
    """EC number as a clickable link to its Rhea search page (grounded identifier, per
    katalistseek/clients/rhea.py's EC-search URL convention). No link if ec is missing."""
    if not ec:
        return "EC —"
    ec = html.escape(str(ec))   # grounded id, but escape defensively — it lands in an href + text
    return f"<a href='https://www.rhea-db.org/rhea?query=ec:{ec}' target='_blank'>EC {ec}</a>"


def _uniprot_link(accession):
    """A UniProt accession as a clickable link to its entry page (grounded identifier, per
    katalistseek/clients/blast.py and uniprot.py's entry URL convention)."""
    accession = html.escape(str(accession))   # grounded id, escaped defensively (lands in href + text)
    return f"<a href='https://www.uniprot.org/uniprotkb/{accession}/entry' target='_blank'>{accession}</a>"


def _ortholog_links(members, cap=8):
    """Comma-joined clickable UniProt links for each ortholog accession, capped to `cap`."""
    return ", ".join(_uniprot_link(m["accession"]) for m in (members or [])[:cap])


# Provenance bands: every fact on a card belongs to one of three sources, and they must be
# visually distinct so a scientist can tell a documented fact from a computed signal from a
# model opinion at a glance. Each band is a click-to-open popover inside the reaction expander;
# grounded = green/database (Rhea/UniProt), deterministic = orange/rule (the free RDKit gate),
# reasoning = violet/brain (the advisory LLM).
_BANDS = {
    "grounded":      ("green",  "database",   "Grounded reaction"),
    "deterministic": ("orange", "rule",       "Deterministic gate"),
    "reasoning":     ("violet", "neurology",  "Model reasoning"),
    "pocket":        ("blue",   "biotech",    "Pocket analysis"),
}


def _band_label(kind):
    """Colored, icon-led label for a band's popover button."""
    color, icon, label = _BANDS[kind]
    return f":{color}[:material/{icon}: {label}]"


# The deterministic gate only ever DEMOTES to incompatible or leaves 'uncertain' — it never claims
# compatible (a positional check can't confirm compatibility). So 'uncertain' reads as an honest
# "possible — needs confirmation" (triage it yourself or ask a model); green 'reaction-compatible'
# appears only once a model opinion confirms it.
_DET_BADGE = {"compatible": ("reaction-compatible", "green"),
              "incompatible": ("reaction-incompatible", "orange"),
              "uncertain": ("possible — needs confirmation", "gray")}


def _reaction_deterministic_badge(pr):
    return _DET_BADGE.get(pr.get("signal_verdict"), _DET_BADGE["uncertain"])


_COMPAT_ORDER = {"compatible": 0, "uncertain": 1, "incompatible": 2}


def _opinion_job_key(analog, rhea):
    """Job key for the PRIMARY reaction-compat opinion of one reaction. Built in one place so the
    vote lookup (_compat_votes) and the button dispatch (_product_reaction_row) can never drift
    apart — a mismatch would silently drop the opinion from the weighted resolution."""
    return f"discovery_opinion::{analog}::{rhea}"


def _cloud_opinion_job_key(analog, rhea):
    """Job key for the on-demand CLOUD second opinion of one reaction (built in one place, mirrors
    _opinion_job_key)."""
    return f"discovery_opinion_cloud::{analog}::{rhea}"


# Reaction-compatibility votes are WEIGHTED: the free deterministic gate is a weak signal, the local
# model outweighs it, and the cloud (bigger) model outweighs the deterministic + local votes combined
# (4 > 1 + 2). Powers of two → the weighted tally can never tie while any definite vote exists.
_COMPAT_WEIGHTS = {"deterministic": 1, "local": 2, "cloud": 4}


def _opinion_source(res):
    """Which weight class a model opinion counts as — a cloud-backed read (the user's default backend
    is cloud, or the dedicated cloud second opinion) is the big model."""
    return "cloud" if res.get("backend") == "anthropic" else "local"


def _compat_votes(pr, analog):
    """All reaction-compatibility votes available for this reaction now, each as
    (source, verdict, weight): the deterministic signal (always) plus the local/cloud model opinions
    the user requested that landed ok. Drives the weighted resolution and the on-screen tally.
    'uncertain' verdicts are shown but abstain from the resolution.

    INVARIANT (load-bearing for the powers-of-two no-tie guarantee): each weight class contributes
    at most once. The primary opinion is one job (keyed by reaction, not backend, and never
    overwritten — ui_jobs.start_job's anti-restart guard), and the cloud second-opinion button is
    offered ONLY when the primary was local (_product_reaction_row), so a cloud primary and a cloud
    second opinion can never both exist for one reaction. Don't add a code path that lets the same
    class vote twice, or ties become possible."""
    rhea = pr.get("rhea_id")
    votes = [("deterministic", pr.get("signal_verdict") or "uncertain", _COMPAT_WEIGHTS["deterministic"])]
    primary = (ui_jobs.get_job(_opinion_job_key(analog, rhea)) or {}).get("result") or {}
    if primary.get("ok") and primary.get("compatible"):
        src = _opinion_source(primary)
        votes.append((src, primary["compatible"], _COMPAT_WEIGHTS[src]))
    cloud = (ui_jobs.get_job(_cloud_opinion_job_key(analog, rhea)) or {}).get("result") or {}
    if cloud.get("ok") and cloud.get("compatible"):
        votes.append(("cloud", cloud["compatible"], _COMPAT_WEIGHTS["cloud"]))
    return votes


def _effective_compat(pr, analog):
    """Weight-resolve all available votes into ONE verdict — the single source of truth for pocket
    gating (D) and reaction ordering + label colour (E). deterministic×1, local×2, cloud×4, so the
    bigger model can outrun the deterministic + local votes together; 'uncertain' abstains; the
    powers-of-two weights make a tie impossible while any definite vote exists. Recomputed every
    rerun, so a new/heavier opinion immediately re-resolves colour, order, and the pocket button."""
    compat = incompat = 0
    for _src, verdict, w in _compat_votes(pr, analog):
        if verdict == "compatible":
            compat += w
        elif verdict == "incompatible":
            incompat += w
    if compat > incompat:
        return "compatible"
    if incompat > compat:
        return "incompatible"
    return "uncertain"


def _reaction_label(pr, analog):
    """Colour-coded expander label for one reaction: the effective-verdict word (green compatible /
    orange incompatible / gray uncertain) + the Rhea id, via Streamlit colour-markdown, so the
    at-a-glance read is right even collapsed and updates when a model opinion changes the verdict.
    A reaction whose native substrate IS the target is a distinct case (it consumes the target, a
    downstream route) — labelled informational blue, not failure-orange."""
    if pr.get("substrate_is_target"):
        return f":blue[consumes the target] · {pr.get('rhea_id')}"
    text, color = _DET_BADGE.get(_effective_compat(pr, analog), _DET_BADGE["uncertain"])
    return f":{color}[{text}] · {pr.get('rhea_id')}"


def _reaction_ec_display(reaction):
    """(ec_value, from_enzyme): the EC to show for a reaction. Prefer the Rhea reaction-level EC;
    when Rhea has none (common for directional child reactions), fall back to the grounded
    ENZYME-level EC (the consensus among the reaction's UniProt enzymes) so the row isn't a bare
    'EC —' when the EC is in fact grounded. from_enzyme flags the fallback so the UI can label it.
    (None, False) when no EC exists anywhere — an honest gap. THE ONE RULE holds: the enzyme EC
    came from a live UniProt call, not recall."""
    ec = reaction.get("ec")
    ec_val = ec.get("value") if isinstance(ec, dict) else ec
    if ec_val:
        return ec_val, False
    enzymes = reaction.get("enzymes") or []

    def _tally(pool):
        c = Counter()
        for e in pool:
            eec = e.get("ec")
            v = eec.get("value") if isinstance(eec, dict) else eec
            if v:
                c[v] += 1
        return c

    # Prefer the consensus among REVIEWED (Swiss-Prot) enzymes — a curated EC should outweigh an
    # unreviewed auto-annotated outlier — matching the repo's reviewed-first convention
    # (core/pocket.py, core/relevance.py). Fall back to all enzymes only if none are reviewed.
    counts = _tally([e for e in enzymes if e.get("reviewed")]) or _tally(enzymes)
    if not counts:
        return None, False
    return counts.most_common(1)[0][0], True


def _ec_line(reaction):
    """The EC link for a reaction row, with a subtle 'enzyme-annotated' marker when the EC is the
    enzyme-level fallback (Rhea had no reaction-level EC of its own)."""
    ec_val, from_enzyme = _reaction_ec_display(reaction)
    link = _ec_link(ec_val)
    if from_enzyme:
        link += " <span style='color:gray;font-size:0.8em'>(enzyme-annotated)</span>"
    return link


def _enzyme_links(enzymes, cap=8):
    """Comma-joined 'Name (UniProt-linked accession)' for each enzyme, capped to `cap`. Protein
    names are UniProt-sourced text (not identifiers), so escape defensively before display."""
    out = []
    for e in (enzymes or [])[:cap]:
        acc = (e.get("accession") or {}).get("value") if isinstance(e.get("accession"), dict) else e.get("accession")
        if not acc:
            continue
        name = e.get("protein_name")
        out.append(f"{html.escape(name, quote=False)} ({_uniprot_link(acc)})" if name else _uniprot_link(acc))
    return ", ".join(out)


def _card_header(card, target_smiles):
    delta = card.get("delta") or {}
    name = card.get("analog_name") or (card.get("analog") or {}).get("value", "?")
    prov = (card.get("analog") or {}).get("provenance") or {}
    st.markdown(f"**[{name}]({prov.get('url','')})** · sim {card.get('core_fraction',0):.0%} · "
                f"Δ {size_delta_label(delta)}"
                + (" · :orange[oligomer]" if (card.get('oligomer') or {}).get('drop') else ""))
    cols = st.columns(2)
    with cols[0]:
        hi = delta_highlight_atoms(card["analog_smiles"], delta.get("mcs_smarts", ""))
        img = draw_molecule_highlighted(card["analog_smiles"], hi, size=(240, 180))
        if img is not None:
            st.image(img, caption="analog (documented)", width="content")
    with cols[1]:
        tgt_hi = delta_highlight_atoms(target_smiles, delta.get("mcs_smarts", ""))
        tgt = draw_molecule_highlighted(target_smiles, tgt_hi, size=(240, 180))
        if tgt is not None:
            st.image(tgt, caption="target — Δ highlighted", width="content")


def _section1_card(card, target_smiles):
    with st.container(border=True):
        _card_header(card, target_smiles)
        prs = card.get("product_reactions") or []
        srs = card.get("substrate_reactions") or []
        if prs:
            analog = card["analog_smiles"]
            st.markdown("**Analog is the product** — could this reaction yield the target instead?")
            # order + colour by the CURRENT effective verdict (compatible first) so the credible
            # reactions surface and the read updates when a model opinion changes a verdict.
            prs = sorted(prs, key=lambda pr: _COMPAT_ORDER.get(_effective_compat(pr, analog), 1))
            for pr in prs:
                with st.expander(_reaction_label(pr, analog), expanded=False):
                    _product_reaction_row(pr, card, target_smiles)
        if srs:
            st.markdown("**Analog is the substrate** — Route B (deeper reasoning coming next)")
            name = card.get("analog_name") or (card.get("analog") or {}).get("value", "?")
            plural = "reaction" if len(srs) == 1 else "reactions"
            with st.expander(f"{name} · {len(srs)} {plural} where it is the substrate", expanded=False):
                analog = card["analog_smiles"]
                for i, sr in enumerate(srs):
                    if i:
                        st.divider()
                    _substrate_reaction_row(sr, analog)


def _substrate_reaction_row(sr, analog_smiles):
    # drawn reaction: the analogue (substrate) -> its main product, cofactors omitted, so the user
    # sees the transformation by eye. The product SMILES is grounded from Rhea participants; when it
    # can't be resolved we skip the drawing (never invent) and fall back to the equation text below.
    prod = sr.get("product_smiles")
    if prod:
        rxn = draw_reaction([analog_smiles], [prod], subimg=(220, 180))
        if rxn is not None:
            st.image(rxn, caption="core reaction (cofactors omitted) — analogue → main product",
                     width="content")
    st.markdown(f"<span style='color:gray'>{sr.get('rhea_id')}</span> · {_ec_line(sr)}",
                unsafe_allow_html=True)
    if sr.get("equation"):
        st.caption(sr["equation"])
    links = _enzyme_links(sr.get("enzymes"))
    if links:
        st.markdown(f"<span style='color:gray;font-size:0.85em'>enzymes: {links}</span>", unsafe_allow_html=True)


def _product_reaction_row(pr, card, target_smiles):
    # identity line: deterministic verdict + EC (falls back to the grounded enzyme EC when Rhea
    # has no reaction-level EC of its own). A reaction whose native substrate IS the target is a
    # distinct case — it consumes the target (a downstream/metabolic route), so label it as such
    # rather than the misleading "reaction-incompatible".
    if pr.get("substrate_is_target"):
        st.markdown(pill("consumes the target", "#1f77b4") + f" &nbsp;·&nbsp; {_ec_line(pr)}",
                    unsafe_allow_html=True)
        st.caption("This reaction's native substrate IS the target — it acts ON the target (its "
                   "downstream / metabolic fate), not a way to make it.")
    else:
        label, color = _reaction_deterministic_badge(pr)
        st.markdown(pill(f"deterministic: {label}", color)
                    + " <span style='color:gray;font-size:0.8em'>×1</span>"
                    + f" &nbsp;·&nbsp; {_ec_line(pr)}", unsafe_allow_html=True)
    if pr.get("equation"):
        st.caption(f"reaction (Rhea): {pr['equation']}")
    sub = pr.get("substrate_smiles")
    analog = card["analog_smiles"]
    # drawn core reaction (native substrate → this analog product); helps a chemist judge the
    # transformation by eye. Cofactors are omitted — the native substrate is the one resolved.
    if sub:
        rxn = draw_reaction([sub], [analog], subimg=(220, 180))
        if rxn is not None:
            st.image(rxn, caption="core reaction (cofactors omitted) — native substrate → this product",
                     width="content")
    links = _enzyme_links(pr.get("enzymes"))
    if links:
        st.markdown(f"<span style='color:gray;font-size:0.85em'>enzymes: {links}</span>", unsafe_allow_html=True)
    if pr.get("note") and not pr.get("substrate_is_target"):   # the incompatible note is misleading here
        st.caption(pr["note"])
    if pr.get("substrate_is_target"):
        # Informational only: the target IS the substrate, so there's no precursor to find and no
        # "could it yield the target" to ask — suppress all action buttons (precursor/opinion/pocket).
        return
    if not sub:
        st.caption("native substrate not resolvable — no model opinion available")
        return
    rhea = pr.get("rhea_id")
    okey = _opinion_job_key(analog, rhea)
    ckey = _cloud_opinion_job_key(analog, rhea)
    ojob = ui_jobs.get_job(okey)
    backend = "ollama" if st.session_state.get("backend", "local") == "local" else "anthropic"
    # Grounded primary: what precursor would this reaction need, and does it exist? (retro check)
    prkey = f"discovery_precursor::{analog}::{rhea}"
    prjob = ui_jobs.get_job(prkey)
    if prjob is None:
        if st.button("Find required precursor", key=f"pr_{prkey}"):
            ui_jobs.start_job(prkey, rhea, lambda h, s=sub, a=analog, t=target_smiles, b=backend:
                              workers.discovery_precursor_worker(h, s, a, t, b))
            st.rerun()
    else:
        _render_precursor(prjob.get("result") or {}, prjob.get("status"))
    if ojob is None:
        if st.button("Get the model's opinion", key=f"op_{okey}"):
            ui_jobs.start_job(okey, rhea, lambda h, s=sub, a=analog, t=target_smiles, b=backend:
                              workers.discovery_reaction_opinion_worker(h, s, a, t, b))
            st.rerun()
    else:
        _render_opinion(ojob.get("result") or {}, ojob.get("status"), pr, "primary")
        primary = ojob.get("result") or {}
        if primary.get("ok") and primary.get("backend") != "anthropic":
            cjob = ui_jobs.get_job(ckey)
            if cjob is None:
                if st.button("Second opinion (cloud)", key=f"so_{ckey}"):
                    ui_jobs.start_job(ckey, rhea, lambda h, s=sub, a=analog, t=target_smiles:
                                      workers.discovery_second_opinion_worker(h, s, a, t))
                    st.rerun()
            else:
                _render_opinion(cjob.get("result") or {}, cjob.get("status"), pr, "cloud")
    # Weighted-verdict tally: once any model has voted, show how the sources resolve (so the label
    # colour + pocket-button state are explained, not mysterious). Deterministic-only reactions
    # already read their verdict from the identity line + label, so skip the line there.
    votes = _compat_votes(pr, analog)
    if len(votes) > 1:
        eff = _effective_compat(pr, analog)
        etext, ecolor = _DET_BADGE.get(eff, _DET_BADGE["uncertain"])
        tally = " + ".join(f"{s} {v} ×{w}" for s, v, w in votes)
        st.markdown(f"**Weighted verdict:** :{ecolor}[{etext}] — _{tally}_")
    # Phase 3 pocket fit is offered ONLY when the reaction does not resolve to incompatible —
    # assessing how a substrate docks a pocket, for a reaction judged unable to yield the target, is
    # the exact non-credible behaviour this redesign set out to kill. The verdict is the WEIGHTED
    # resolution of all votes, so a heavy cloud 'incompatible' hides the button even when the
    # deterministic + local votes said compatible, and a heavy 'compatible' unlocks it the other way.
    if _effective_compat(pr, analog) == "incompatible":
        st.caption("Pocket fit isn't assessed for a reaction judged incompatible.")
        return
    pkey = f"discovery_pocket::{analog}::{rhea}"
    pjob = ui_jobs.get_job(pkey)
    if pjob is None:
        if st.button("Assess pocket fit", key=f"pk_{pkey}"):
            ui_jobs.start_job(pkey, rhea, lambda h, a=analog, t=target_smiles, r=pr, b=backend:
                              workers.discovery_pocket_fit_worker(h, a, t, r, b))
            st.rerun()
    else:
        _render_pocket_fit(pjob.get("result") or {}, pjob.get("status"))


def _render_pocket_fit(res, status):
    if status == "running":
        st.caption("assessing pocket fit (structure + fpocket)…"); return
    if not res:
        return
    if not res.get("ok"):
        st.caption(res.get("message", "pocket assessment unavailable")); return
    label, color = transfer_feasibility_badge(res["feasible"])
    st.markdown(pill(f"pocket fit: {label}", color)
                + f" &nbsp; confidence {res.get('confidence')}", unsafe_allow_html=True)
    pc = res.get("positive_control")
    if pc is not None:
        pc_text, pc_color = positive_control_badge({"fits": pc.get("fits")})
        if pc_text:
            fit = "fits its own pocket ✓" if pc.get("fits") else "did not fit solidly ⚠"
            st.markdown(pill(f"positive control: native substrate {fit}", pc_color),
                        unsafe_allow_html=True)
    st.markdown(f"{res.get('rationale','')} — _{res.get('pocket_features','')}_")
    if res.get("model"):
        st.caption(f"inferred by {res['model']}")
    _render_measured_pocket({"geometry": res.get("geometry")})
    links = _enzyme_links([{"accession": {"value": (m.get('accession'))}} for m in (res.get("members") or [])])
    if links:
        st.markdown(f"<span style='color:gray;font-size:0.85em'>orthologs: {links}</span>", unsafe_allow_html=True)


def _render_precursor(res, status):
    if status == "running":
        st.caption("deriving + grounding the required precursor…"); return
    if not res:
        return
    if not res.get("ok"):
        st.caption(res.get("message", "precursor check unavailable")); return
    st.markdown("**Required precursor** — what this reaction would consume to make the target:")
    img = draw_molecule(res["s_prime"])
    if img is not None:
        st.image(img, caption="proposed precursor S′ (inferred)", width="content")
    ex = res.get("existence") or {}
    if ex.get("natural"):
        cid = ex.get("coconut_id"); name = ex.get("name") or ""
        orgs = ", ".join(ex.get("organisms") or [])
        url = (ex.get("provenance") or {}).get("url")
        link = f"[{cid}]({url})" if url else (cid or "")
        st.markdown(f":green[**Biosynthesizable** — documented natural product {link}]"
                    + (f" · {html.escape(name, quote=False)}" if name else "")
                    + (f" · made by {html.escape(orgs, quote=False)}" if orgs else ""))
    else:
        st.markdown(":orange[**Not documented in COCONUT** — this route would need to retro the precursor itself.]")
    if not res.get("consistent", True):
        st.caption("⚠ the proposed precursor may not match this reaction's net atom change — treat as low-confidence.")
    if res.get("rationale"):
        st.markdown(f"_{res['rationale']}_")
    if res.get("model"):
        st.caption(f"precursor proposed by {res['model']}")


def _render_opinion(res, status, pr, which):
    if status == "running":
        st.caption("model reasoning…"); return
    if not res:
        return
    if not res.get("ok"):
        st.caption(res.get("message", "opinion unavailable")); return
    src = "cloud" if (which == "cloud" or res.get("backend") == "anthropic") else "local"
    verdict = res.get("compatible")
    # colour each opinion by its OWN verdict; the reaction's resolved (weighted) verdict is shown by
    # the expander label colour + the Weighted-verdict tally line, not by comparing to one other vote.
    color = _DET_BADGE.get(verdict, _DET_BADGE["uncertain"])[1]
    st.markdown(f"**:{color}[{src} model: {verdict}]** ·×{_COMPAT_WEIGHTS[src]} "
                f"(confidence {res.get('confidence')})")
    if res.get("rationale"):
        st.markdown(f"_{res['rationale']}_")


_SECTION2_COLS = 4   # tiles per row — these entries carry almost no text, so a grid beats full-width rows


def _section2_grid(cards, cols_per_row=_SECTION2_COLS):
    """Section 2 ('No enzymatic reaction identified yet') as a compact tile grid (name + structure).
    Each entry is just a molecule + name, so full-width rows waste most of the width — a grid packs
    them tightly."""
    for i in range(0, len(cards), cols_per_row):
        row = st.columns(cols_per_row)
        for col, card in zip(row, cards[i:i + cols_per_row]):
            name = card.get("analog_name") or (card.get("analog") or {}).get("value", "?")
            prov = (card.get("analog") or {}).get("provenance") or {}
            with col, st.container(border=True):
                st.markdown(f"**[{name}]({prov.get('url','')})** · sim {card.get('core_fraction',0):.0%}")
                img = draw_molecule(card["analog_smiles"])
                if img is not None:
                    st.image(img, width="stretch")


def render():
    page_help_expander("discovery")
    raw = st.session_state.get("dossier_raw")
    if not raw or not raw.get("smiles"):
        st.info("Run Mode 1 first — discovery needs the target structure.")
        return
    target = raw["smiles"].value
    st.caption("Discovery: bridge the target to grounded analogs. Free deterministic work runs "
               "automatically; ask the model per reaction. Outputs are cited HYPOTHESES, not facts.")
    survey = ui_jobs.get_job("discovery_survey")
    if survey is None:
        n = st.session_state.get("max_analogues", 25)
        ui_jobs.start_job("discovery_survey", target, lambda h: workers.discovery_survey_worker(h, target, n))
        st.rerun()
    if survey["status"] == "error":
        # Job-level failure (the worker raised past its own try/except, or start_job's wrapper
        # caught it): result is None here, so the graceful "error" in res branch below never fires.
        # Surface it loud instead of silently rendering a blank page (fail-loud, per project rule).
        st.error(f"Discovery survey failed — {survey.get('error')}")
        return
    res = survey.get("result") or {}
    if "error" in res:
        st.error(res["error"]); return
    if survey["status"] == "running":
        with st.spinner("Surveying analogs (Rhea reactions)…"):
            time.sleep(1.0)
        st.rerun()
    if res.get("refused"):
        st.warning(f"**No route** — {res.get('message','')}")
        return
    if res.get("message"):
        st.caption(res["message"])
    section1 = res.get("section1") or []
    section2 = res.get("section2") or []
    if section1:
        st.markdown("### Rhea reaction identified")
        for card in section1:
            _section1_card(card, target)
    if section2:
        st.markdown("### No enzymatic reaction identified yet")
        st.caption("These analogs are documented in a natural-product database, so an enzyme must "
                   "produce them — that biosynthesis simply isn't recorded in Rhea yet.")
        _section2_grid(section2)
    # keep polling while any on-demand opinion/pocket job runs (wired in Tasks 7-8)
    if any(j.get("status") == "running"
           for pref in ("discovery_opinion::", "discovery_opinion_cloud::", "discovery_pocket::",
                        "discovery_precursor::")
           for j in ui_jobs.jobs_by_prefix(pref).values()):
        with st.spinner("Model reasoning…"):
            time.sleep(1.0)
        st.rerun()
