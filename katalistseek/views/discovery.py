import html
import time
import streamlit as st
from .. import ui_jobs, workers
from ..ui import (draw_molecule_highlighted, transfer_feasibility_badge, relevance_tier_badge,
                  draw_molecule, size_delta_label, grounded_badge_text, headline_verdict)
from ..chem import delta_highlight_atoms
from ._guide_widgets import page_help_expander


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
        for c in route.get("classes", []) or []:
            v = c.get("verdict")
            if not v:
                rc = c.get("reaction_compat") or {}
                if rc.get("signal_verdict") != "incompatible":
                    continue  # substrate-unresolvable etc. — not demoted by the gate, skip as before
                ec_link = _ec_link(c.get("ec"))
                enzyme_name = _representative_name(c)
                st.markdown(f"<span style='color:#b35900'>reaction-incompatible</span> · "
                            f"{enzyme_name} · {ec_link}", unsafe_allow_html=True)
                st.caption(c.get("note", "reaction-incompatible"))
                signals = rc.get("signals") or {}
                st.caption(f"signals — reaction-centre overlap: {signals.get('reaction_centre_overlap')} · "
                           f"Δ-direction peak: {signals.get('delta_direction_peak')}")
                # The gate is deterministic, but the LLM's independent read is advisory — always show
                # it so the deterministic note isn't the only voice. If it dissents (thinks the demoted
                # reaction could work), flag it in amber and nudge a second opinion.
                rc_v = rc.get("compatible")
                if rc_v and rc.get("disagrees"):
                    # static HTML only — never interpolate LLM-sourced values into unsafe_allow_html;
                    # the verdict + rationale go through st.caption, which does not render raw HTML.
                    st.markdown("<span style='color:#b35900;font-weight:600'>local model disagrees</span>"
                                " — it reads this differently; consider a second opinion.",
                                unsafe_allow_html=True)
                    st.caption(f"local model verdict: {rc_v}")
                elif rc_v:
                    st.caption(f"local model: {rc_v} — agrees with the signals")
                if rc.get("rationale"):
                    st.caption(f"local model rationale: {rc['rationale']}")
                _second_opinion_widget((c.get("substrate") or {}).get("smiles"), c.get("ec"),
                                       route["analog_smiles"], target_smiles)
                continue
            label, color = transfer_feasibility_badge(v["feasible"])
            ec_link = _ec_link(c.get("ec"))
            enzyme_name = _representative_name(c)
            st.markdown(f"<span style='color:{color};font-weight:600'>{label}</span> · "
                        f"confidence {v['confidence']} · {enzyme_name} · {ec_link}", unsafe_allow_html=True)
            sub_smiles = v.get("substrate_smiles")
            if sub_smiles:
                sub_img = draw_molecule(sub_smiles)
                if sub_img is not None:
                    st.image(sub_img, caption="this class's native substrate (grounded) — "
                                               "would the pocket also accept it + Δ?", width="content")
            st.caption(f"{v['rationale']} — _{v['pocket_features']}_ · inferred by {v['reasoning']['model']}")
            reps = _ortholog_links(c.get("members"))
            if reps:
                st.markdown(f"<span style='color:gray;font-size:0.85em'>orthologs: {reps}</span>",
                            unsafe_allow_html=True)
            rc = c.get("reaction_compat") or {}
            if rc.get("disagrees"):
                st.markdown("<span style='color:#b35900;font-weight:600'>local model disagrees</span> — "
                            "it reads this reaction as incompatible; consider a second opinion.",
                            unsafe_allow_html=True)
                if rc.get("reasoning") or rc.get("rationale"):
                    st.caption(f"local model: {rc.get('reasoning') or rc.get('rationale')}")
            _second_opinion_widget(v.get("substrate_smiles") or (c.get("substrate") or {}).get("smiles"),
                                   c.get("ec"), route["analog_smiles"], target_smiles)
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

    running = (fetch["status"] == "running") or (reason and reason["status"] == "running") or any_run
    if running:
        if reasoned:   # streaming: show how many analogues have finished so it's visibly progressing
            ph = result.get("product_homologue") or []
            done = sum("classes" in r for r in ph)
            st.caption(f"reasoning… {done}/{len(ph)} analogues done — results appear as each reaction finishes")
        with st.spinner("Analog bridge / transfer reasoning…"):
            time.sleep(1.5)
        st.rerun()
