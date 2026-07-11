import html
import time
import streamlit as st
from .. import ui_jobs, workers
from ..ui import (draw_molecule_highlighted, transfer_feasibility_badge, relevance_tier_badge,
                  draw_molecule, draw_reaction, size_delta_label, grounded_badge_text, headline_verdict,
                  positive_control_badge)
from ..chem import delta_highlight_atoms
from ._guide_widgets import page_help_expander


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


def _representative_name(c):
    """The representative enzyme's name. `classes` dicts (resolve_representative_pockets)
    carry it at the top level; `demoted_classes` dicts (split_route_by_relevance) only carry
    it per-member, so look it up there by matching the representative accession."""
    name = c.get("protein_name")
    if not name:
        rep_acc = c.get("representative")
        member = next((m for m in (c.get("members") or []) if m.get("accession") == rep_acc), None)
        name = (member or {}).get("protein_name") or "(unnamed enzyme)"
    # UniProt-sourced; every caller embeds it in unsafe_allow_html, so escape here (text content,
    # quote=False keeps apostrophes like "3',5'-hydroxylase" intact).
    return html.escape(name, quote=False)


def _second_opinion_widget(sub_smi, ec, analog_smiles, target_smiles):
    """Advisory, on-demand cloud second opinion for one class — never touches the gate or any stored
    verdict. Renders a button; a missing ANTHROPIC_API_KEY surfaces a friendly message, not a crash."""
    if not sub_smi:
        return
    so_key = f"{ec or '?'}::{analog_smiles}"
    job = f"second_opinion::{so_key}"
    existing = ui_jobs.get_job(job)
    if st.button("Get a second opinion (cloud)", key=f"so_{so_key}"):
        ui_jobs.clear_job(job)
        ui_jobs.start_job(job, so_key,
            lambda h, s=sub_smi, a=analog_smiles, t=target_smiles:
                workers.discovery_second_opinion_worker(h, s, a, t))
        st.rerun()
    res = (existing or {}).get("result") or {}
    if (existing or {}).get("status") == "running":
        st.caption("cloud reasoning…")
    elif res.get("ok"):
        # no unsafe_allow_html: the model/rationale are LLM-sourced; markdown bold renders without
        # raw HTML, so any markup in the text is escaped rather than executed.
        st.markdown(f"**cloud second opinion ({res.get('model')}):** "
                    f"{res.get('compatible')} — {res.get('rationale')}")
        if res.get("reasoning"):
            st.caption(res["reasoning"])
    elif res:
        st.caption(res.get("message", "cloud second opinion unavailable"))


def _claim_val(x):
    """Value out of a serialized Claim dict ({"value",...}) or a plain value."""
    return x.get("value") if isinstance(x, dict) else x


# Provenance bands: every fact on a card belongs to one of three sources, and they must be
# visually distinct so a scientist can tell a documented fact from a computed signal from a
# model opinion at a glance. Grounded = green/database (from Rhea/UniProt); deterministic =
# orange/rule (the free RDKit gate); reasoning = violet/brain (the advisory LLM).
_BANDS = {
    "grounded":      ("green",  "database",  "Grounded — documented in Rhea"),
    "deterministic": ("orange", "rule",      "Deterministic gate — free RDKit signals"),
    "reasoning":     ("violet", "neurology", "Model reasoning — advisory only"),
}


def _band(kind):
    """A small colored, icon-led section header labelling where the following lines come from."""
    color, icon, label = _BANDS[kind]
    st.markdown(f":{color}[:material/{icon}: **{label}**]")


def _grounded_preview(route):
    """Pending state: show the grounded producing reaction(s) + enzymes AND the DETERMINISTIC
    reaction-compat verdict (the free gate, computed at fetch — no LLM) immediately; only the LLM's
    advisory read fills in later from the background reason job. Falls back to plain grounding for a
    route that predates the gate."""
    gate = route.get("gate")
    if gate:
        for g in gate:
            # escape the UniProt-sourced name (text content -> quote=False keeps apostrophes intact)
            sv = g.get("signal_verdict")
            name = html.escape(g.get("protein_name") or "?", quote=False)
            if sv == "incompatible":
                st.markdown(f"<span style='color:#b35900'>reaction-incompatible (deterministic)</span> · "
                            f"{name} · {_ec_link(g.get('ec'))}", unsafe_allow_html=True)
                if g.get("note"):
                    st.caption(g["note"])
            elif sv == "compatible":
                st.markdown(f"<span style='color:#1a7f37'>reaction-compatible (deterministic)</span> · "
                            f"{name} · {_ec_link(g.get('ec'))}", unsafe_allow_html=True)
            else:
                st.markdown(f"<span style='color:gray;font-weight:600'>grounded</span> · "
                            f"{name} · {_ec_link(g.get('ec'))}", unsafe_allow_html=True)
            sig = g.get("signals") or {}
            if sig:
                st.caption(f"signals — reaction-centre overlap: {sig.get('reaction_centre_overlap')} · "
                           f"Δ-direction peak: {sig.get('delta_direction_peak')}")
            if g.get("reaction_equation"):
                st.caption(g["reaction_equation"])
        st.caption("deterministic gate above is final · the LLM's advisory read is coming…")
        return
    cands = route.get("candidates") or []
    if not cands:
        st.caption("no grounded producing enzyme resolved for this analog")
        return
    groups = {}
    for c in cands:
        groups.setdefault(_claim_val(c.get("reaction_ec") or c.get("ec")), []).append(c)
    for ec_val, members in groups.items():
        names = ", ".join(sorted({m.get("protein_name") or "?" for m in members}))
        if len(names) > 120:
            names = names[:117] + "…"
        st.markdown(f"<span style='color:gray;font-weight:600'>grounded</span> · {_ec_link(ec_val)} · {names}",
                    unsafe_allow_html=True)
        eq = members[0].get("reaction_equation")
        if eq:
            st.caption(eq)
    st.caption("reasoning about substrate fit… (the grounded reactions above are live)")


def _class_card(c, route, target_smiles):
    """One enzyme-class row, rendered as three visually-distinct provenance bands so the
    relevant information is easy to find:
      GROUNDED       — the documented Rhea reaction string + its native substrate (drawn), so
                       a human can judge the transformation with their own expertise;
      DETERMINISTIC  — the free RDKit reaction-compat gate (verdict + signals);
      MODEL REASONING — the advisory LLM read (transfer feasibility, per-reaction compat,
                        disagreement flag) + an always-available cloud second opinion.
    A class with neither a verdict, an incompatible gate, nor a resolvable substrate has
    nothing grounded to show and is skipped (unchanged from before)."""
    v = c.get("verdict")
    rc = c.get("reaction_compat") or {}
    sv = rc.get("signal_verdict")
    if not v and sv != "incompatible" and not c.get("substrate"):
        return
    ec_link = _ec_link(c.get("ec"))
    enzyme_name = _representative_name(c)
    sub_smiles = (v.get("substrate_smiles") if v else None) or (c.get("substrate") or {}).get("smiles")

    with st.container(border=True):
        # header: transfer/status badge + grounded enzyme identity (name + EC link)
        if v:
            label, color = transfer_feasibility_badge(v["feasible"])
            st.markdown(f"<span style='color:{color};font-weight:600'>{label}</span> · "
                        f"confidence {v['confidence']} · {enzyme_name} · {ec_link}", unsafe_allow_html=True)
        elif sv == "incompatible":
            st.markdown(f"<span style='color:#b35900;font-weight:600'>reaction-incompatible</span> · "
                        f"{enzyme_name} · {ec_link}", unsafe_allow_html=True)
        else:
            st.markdown(f"<span style='color:gray;font-weight:600'>grounded</span> · "
                        f"{enzyme_name} · {ec_link}", unsafe_allow_html=True)

        # GROUNDED band — the documented reaction. The text equation is the COMPLETE Rhea string
        # (cofactors and all); the drawn image is the cofactor-free core (native substrate → this
        # product, which the analog IS) so a human can eyeball the actual transformation.
        eq = c.get("reaction_equation")
        if eq or sub_smiles:
            _band("grounded")
            if eq:
                st.caption(f"reaction (Rhea): {eq}")   # plain caption -> the grounded string is escaped
            if sub_smiles:
                rxn = draw_reaction([sub_smiles], [route["analog_smiles"]], subimg=(200, 165))
                if rxn is not None:
                    st.image(rxn, caption="core reaction (cofactors omitted) — native substrate → this product",
                             width="content")

        # DETERMINISTIC band — the free gate verdict + signals
        if sv:
            _band("deterministic")
            st.markdown({"incompatible": ":orange[reaction-incompatible]",
                         "compatible": ":green[reaction-compatible]"}.get(sv, ":gray[uncertain]"))
            if not v and c.get("note"):
                st.caption(c["note"])
            sig = rc.get("signals") or {}
            if sig:
                st.caption(f"signals — reaction-centre overlap: {sig.get('reaction_centre_overlap')} · "
                           f"Δ-direction peak: {sig.get('delta_direction_peak')}")

        # MODEL REASONING band — advisory LLM + always-available cloud second opinion
        _band("reasoning")
        if v:
            st.markdown(f"{v['rationale']} — _{v['pocket_features']}_")
            st.caption(f"inferred by {v['reasoning']['model']}")
            # Measured pocket geometry + native-substrate positive control, shown here (with the
            # reaction + enzyme + verdict for context) rather than on the lonely Pocket page.
            _render_measured_pocket(c.get("pocket") or {})
            pc_text, pc_color = positive_control_badge(v.get("positive_control"))
            if pc_text:
                st.markdown(f"<span style='color:{pc_color}'>**Positive control:** {pc_text}</span>",
                            unsafe_allow_html=True)
        rc_v = rc.get("compatible")
        if rc.get("disagrees"):
            st.markdown(":orange[**local model disagrees**] — it reads the reaction differently; "
                        "a cloud second opinion may help.")
            if rc_v:
                st.caption(f"local model verdict: {rc_v}")
        elif rc_v:
            st.caption(f"local model: {rc_v} — agrees with the signals")
        if rc.get("reasoning") or rc.get("rationale"):
            st.caption(f"local model rationale: {rc.get('reasoning') or rc.get('rationale')}")
        if v:
            reps = _ortholog_links(c.get("members"))
            if reps:
                st.markdown(f"<span style='color:gray;font-size:0.85em'>orthologs: {reps}</span>",
                            unsafe_allow_html=True)
        _second_opinion_widget(sub_smiles, c.get("ec"), route["analog_smiles"], target_smiles)


# Order classes best-first: plausible transfer > uncertain > unlikely > grounded-only (no verdict)
# > reaction-incompatible (demoted). Same feasibility order as core.discovery._FEASIBLE_RANK.
_FEASIBLE_ORDER = {"plausible": 0, "uncertain": 1, "unlikely": 2}


def _class_visible(c):
    """A class is worth rendering if it has a verdict, a demoting incompatible gate, or at least a
    resolved substrate to show — the same skip rule _class_card applies internally."""
    sv = (c.get("reaction_compat") or {}).get("signal_verdict")
    return bool(c.get("verdict")) or sv == "incompatible" or bool(c.get("substrate"))


def _class_rank(c):
    v = c.get("verdict")
    if v:
        return _FEASIBLE_ORDER.get(v.get("feasible"), 3)
    return 5 if (c.get("reaction_compat") or {}).get("signal_verdict") == "incompatible" else 4


def _class_headline(c):
    """Short label for a folded reaction's popover button: verdict/status + enzyme name."""
    v = c.get("verdict")
    if v:
        return f"{v.get('feasible')} · {_representative_name(c)}"
    sv = (c.get("reaction_compat") or {}).get("signal_verdict")
    return f"{'reaction-incompatible' if sv == 'incompatible' else 'grounded'} · {_representative_name(c)}"


def _flow_card(route, target_smiles):
    """Route A: the analog IS a documented product (shares the target's scaffold + a real,
    grounded reaction). For each candidate enzyme class we show its actual native substrate
    (verdict.substrate_smiles, grounded via Rhea/ChEBI — not the analog itself) and ask
    whether that pocket would also accept the substrate plus the analog→target Δ. Rendered
    inside a per-molecule processed banner."""
    delta = route.get("delta") or {}
    with st.container(border=True):
        cols = st.columns(2)
        with cols[0]:
            hi = delta_highlight_atoms(route["analog_smiles"], delta.get("mcs_smarts", ""))
            img = draw_molecule_highlighted(route["analog_smiles"], hi)
            if img is not None:
                st.image(img, caption=f"analog (documented product): "
                                       f"{route.get('analog_name') or route['analog']['value']}")
        with cols[1]:
            tgt_hi = delta_highlight_atoms(target_smiles, delta.get("mcs_smarts", ""))
            tgt = draw_molecule_highlighted(target_smiles, tgt_hi)
            if tgt is not None:
                st.image(tgt, caption="target — Δ from the analog highlighted")
        prov = route["analog"].get("provenance") or {}
        head = f"**analog [{route['analog']['value']}]({prov.get('url','')})** · core {route['core_fraction']:.0%}"
        st.markdown(head)
        st.caption(f"documented reaction produces this analog · Δ to target: {size_delta_label(delta)}")
        if "classes" not in route:   # reasoning sets route["classes"] (even to []); its absence = pending
            _grounded_preview(route)  # show grounded reactions/enzymes now; verdicts fill in later
            return
        # Rank the analog's reactions best-first; show the top one open, fold the rest into
        # per-reaction popovers (expanders can't nest inside this banner's expander).
        classes = sorted((c for c in (route.get("classes") or []) if _class_visible(c)), key=_class_rank)
        for i, c in enumerate(classes):
            if i == 0:
                _class_card(c, route, target_smiles)
            else:
                with st.popover(_class_headline(c), width="stretch"):
                    _class_card(c, route, target_smiles)
        for c in route.get("demoted_classes", []) or []:
            rel = c.get("relevance") or {}
            tier = rel.get("tier") if isinstance(rel, dict) else None
            label, color = relevance_tier_badge(tier or "unclear")
            ec_link = _ec_link(c.get("ec"))
            enzyme_name = _representative_name(c)
            rep_acc = c.get("representative")
            rep_link = _uniprot_link(rep_acc) if rep_acc else "?"
            st.markdown(f"<span style='color:{color}'>demoted · {label}</span> · {enzyme_name} · {ec_link} "
                        f"({rep_link})", unsafe_allow_html=True)
            st.caption(c.get("note", "not pursued for substrate-fit"))


def _processed_banner(route, target_smiles, *, headline):
    """One foldable per-molecule banner. `headline` is a (text, color) the caller picks per
    bucket (transfer verdict / 'substrate-route candidate' / 'pending')."""
    name = route.get("analog_name") or route.get("analog", {}).get("value", "?")
    gtext, gcolor = grounded_badge_text(route)
    htext, hcolor = headline
    label = (f"**{name}** · sim {route.get('core_fraction', 0):.0%} · Δ {size_delta_label(route.get('delta') or {})}"
             f" · :{gcolor}[{gtext}] · :{hcolor}[{htext}]")
    with st.expander(label, expanded=False):
        _flow_card(route, target_smiles)


def _bucket(title, routes, target_smiles, headline_fn):
    """Render a labelled processed bucket (heading + banners) only when it has members."""
    if not routes:
        return
    st.subheader(title)
    for route in routes:
        _processed_banner(route, target_smiles, headline=headline_fn(route))


def _render_grid(grid, target):
    """The 'Other candidates' grid: tiles + a narrow show-N dropdown + per-tile Run that
    fetches + reasons that one analog on demand (promoting it into a bucket)."""
    if not grid:
        return
    head_col, show_col = st.columns([4, 1])
    with head_col:
        st.subheader("Other candidates")
    with show_col:
        options = [5, 10, 15, 20, "all"]
        choice = st.selectbox("show", options, index=0, key="grid_show_n")  # narrow column keeps it from stretching
    st.caption("Not resolved into a bucket above — click Run to fetch + reason a candidate on demand.")
    n = len(grid) if choice == "all" else min(int(choice), len(grid))
    st.caption(f"showing {n} of {len(grid)}")
    cols_per_row = 5
    shown = grid[:n]
    for i in range(0, len(shown), cols_per_row):
        row = st.columns(cols_per_row)
        for col, entry in zip(row, shown[i:i + cols_per_row]):
            with col, st.container(border=True):
                img = draw_molecule(entry["analog_smiles"])
                if img is not None:
                    st.image(img, width="stretch")
                name = entry.get("analog_name") or (entry.get("analog") or {}).get("value", "?")
                st.caption(f"**{name}**")
                st.caption(f"sim {entry.get('core_fraction', 0):.0%} · Δ {size_delta_label(entry.get('delta') or {})}")
                key_id = (entry.get("analog") or {}).get("value", entry["analog_smiles"])
                if st.button("Run", key=f"run_{key_id}_{entry['analog_smiles']}", width="stretch"):
                    backend = "ollama" if st.session_state.get("backend", "local") == "local" else "anthropic"
                    job = f"discovery_run::{entry['analog_smiles']}"
                    ui_jobs.clear_job(job)                                  # allow a fresh retry
                    ui_jobs.start_job(job, entry["analog_smiles"],
                                      lambda h, e=entry: workers.discovery_run_one_worker(h, target, backend, e))
                    st.rerun()


def _collect_promotions():
    """Gather the results of on-demand per-analog Run jobs. Returns (buckets, promoted_smiles,
    any_running): buckets merges product_homologue/substrate_homologue across all runs;
    promoted_smiles are analogs that landed in a bucket (so they leave the grid)."""
    buckets = {"product_homologue": [], "substrate_homologue": []}
    promoted_smiles, any_running = set(), False
    for name, job in ui_jobs.jobs_by_prefix("discovery_run::").items():
        smi = name.split("::", 1)[1]
        if job.get("status") == "running":
            any_running = True
        res = job.get("result") or {}
        for b in buckets:
            got = res.get(b) or []
            if got:
                buckets[b] += got
                promoted_smiles.add(smi)
    return buckets, promoted_smiles, any_running


def render():
    page_help_expander("discovery")
    raw = st.session_state.get("dossier_raw")
    if not raw or not raw.get("smiles"):
        st.info("Run Mode 1 first — discovery needs the target structure.")
        return
    target = raw["smiles"].value
    fetch = ui_jobs.get_job("discovery_fetch")
    if fetch is None:
        st.info("No discovery search yet — click Run.")
        return
    fres = fetch.get("result") or {}
    if "error" in fres:
        st.error(fres["error"]); return

    st.caption("Discovery: bridge the target to grounded analogs, then reason (chemistry → structure) "
               "about which enzymes could accept it. Outputs are cited HYPOTHESES, not facts.")

    if fres.get("refused"):
        st.warning(f"**No route** — {fres.get('message','')}")
        return

    reason = ui_jobs.get_job("discovery_reason")
    reasoned = bool(reason and reason.get("result"))
    result = (reason.get("result") if reasoned else fres)

    # Reasoning trigger: local auto / cloud manual (mirrors analogue/rank).
    if fetch["status"] == "done" and fres.get("routes"):
        auto = st.session_state.get("discovery_auto", False)
        if reason is None:
            if auto or st.button("Reason about routes"):
                backend = "ollama" if st.session_state.get("backend", "local") == "local" else "anthropic"
                n = st.session_state.get("max_analogues", 15)              # capture on script thread
                ui_jobs.start_job("discovery_reason", target,
                                  lambda h: workers.discovery_reason_worker(h, target, backend, n))
                st.rerun()
        elif reason["status"] == "error":
            st.warning(f"Reasoning unavailable ({reason['error']}) — routes shown without verdicts.")

    if reasoned and result.get("reasoning_error"):
        st.warning(f"Reasoning degraded — routes shown without verdicts. ({result['reasoning_error']})")
    if reasoned and result.get("relevance_error"):
        st.caption(f"reaction-relevance ranking degraded ({result['relevance_error']}) — all classes reasoned.")

    if fres.get("message"):
        st.caption(fres["message"])

    promoted, promoted_smiles, any_run = _collect_promotions()   # on-demand Run results
    grid = (result.get("grid") if reasoned else fres.get("grid", [])) or []
    grid = [g for g in grid if g["analog_smiles"] not in promoted_smiles]   # promoted ones leave the grid

    # Buckets = auto-reasoned (once the main reason pass is done) + anything promoted on demand.
    auto = (lambda b: (result.get(b) or []) if reasoned else [])
    product = promoted["product_homologue"]  + auto("product_homologue")
    substrate = promoted["substrate_homologue"] + auto("substrate_homologue")
    if product or substrate:
        _bucket("Product homologue", product, target, headline_verdict)
        _bucket("Substrate homologue — Route B (coming soon)", substrate, target,
                lambda r: ("substrate-route candidate", "gray"))
    if not reasoned:
        pending = (fres.get("routes") or []) + (fres.get("substrate_only") or [])
        if pending:
            st.subheader("Processed — reasoning pending")
            for route in pending:
                _processed_banner(route, target, headline=("pending", "gray"))

    _render_grid(grid, target)

    # A cloud second-opinion runs in its own background job; keep polling so its result renders
    # when it lands (otherwise the answer arrives — visible in the API log — but never redraws).
    so_running = any(j.get("status") == "running"
                     for j in ui_jobs.jobs_by_prefix("second_opinion::").values())
    running = ((fetch["status"] == "running") or (reason and reason["status"] == "running")
               or any_run or so_running)
    if running:
        if reasoned:   # streaming: show how many analogues have finished so it's visibly progressing
            ph = result.get("product_homologue") or []
            done = sum("classes" in r for r in ph)
            st.caption(f"reasoning… {done}/{len(ph)} analogues done — results appear as each reaction finishes")
        with st.spinner("Analog bridge / transfer reasoning…"):
            time.sleep(1.5)
        st.rerun()
