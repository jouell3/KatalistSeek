"""KatalistSeek Mode-1 UI. A thin read-only view over run_mode1: it renders the
serialized dossier and never touches Claim objects or synthesizes an identifier."""
import time
from collections import OrderedDict
import streamlit as st
from katalistseek.core.modes import run_mode1, seed_from_mode1
from katalistseek.serialize import dossier_to_dict, homologues_to_dict, analogues_to_dict
from katalistseek.core.analogues import analogue_transformations
from katalistseek.clients import blast
from katalistseek.ui import draw_molecule, grounding_badge, natural_signal_badge, claim_link_md
from katalistseek.depict import reaction_depiction
from katalistseek.ui import draw_reaction


@st.cache_data(show_spinner=False)
def _depiction(rhea_num: str):
    return reaction_depiction(rhea_num)


st.set_page_config(page_title="KatalistSeek", layout="wide")
st.title("KatalistSeek — Mode 1: how do I make this molecule?")

with st.sidebar:
    name = st.text_input("Target molecule", value="naringenin")
    gate = st.toggle("Natural-product gate (stop if not in COCONUT)", value=False)
    run = st.button("Run", type="primary")

if run and name.strip():
    with st.spinner(f"Grounding '{name}' across PubChem / COCONUT / Rhea / UniProt…"):
        raw = run_mode1(name.strip(), gate_on_natural=gate)
    st.session_state["dossier_raw"] = raw
    st.session_state["dossier"] = dossier_to_dict(raw)
    st.session_state.pop("blast", None)   # reset expansion when the target changes

dossier = st.session_state.get("dossier")
if not dossier:
    st.info("Enter a molecule and click Run.")
    st.stop()


def _render_homologues():
    raw = st.session_state.get("dossier_raw")
    if not raw or not raw.get("candidates"):
        st.info("Run Mode 1 first — expansion needs a grounded seed enzyme.")
        return
    seed = seed_from_mode1(raw)
    if not seed:
        st.warning("No reviewed candidate to seed a BLAST search.")
        return

    st.caption(
        f"Seed enzyme: **{seed}** (BLASTp vs UniProtKB). "
        "Homologues are inferred by homology — a hypothesis, not confirmed activity."
    )

    bs = st.session_state.get("blast")
    if bs is None or bs.get("seed") != seed:
        # First render for this seed: submit BOTH phases (Swiss-Prot fast, full incl. TrEMBL).
        try:
            seq = blast.seq_from_accession(seed)
            bs = {
                "seed": seed,
                "seq": seq,
                "sp_job": blast.submit_blast(seq, "uniprotkb_swissprot"),
                "full_job": blast.submit_blast(seq, "uniprotkb"),
                "sp": None,
                "full": None,
                "sp_err": None,
                "full_err": None,
                "started": time.time(),
            }
            st.session_state["blast"] = bs
        except Exception as e:
            st.error(f"Could not start BLAST: {e}")
            return

    # Poll each unfinished job once per rerun.
    for phase, job_key, res_key, err_key in [
        ("Swiss-Prot", "sp_job", "sp", "sp_err"),
        ("UniProtKB (incl. TrEMBL)", "full_job", "full", "full_err"),
    ]:
        if bs.get(res_key) is None and bs.get(err_key) is None:
            try:
                status = blast.blast_status(bs[job_key])
                if status == "FINISHED":
                    bs[res_key] = blast.fetch_homologues(
                        bs[job_key], max_hits=50, seed_accession=seed
                    )
                elif status in ("ERROR", "FAILURE", "NOT_FOUND"):
                    bs[err_key] = f"{phase} search {status}"
                elif time.time() - bs["started"] > blast._MAX_WAIT:
                    # Fail loud, don't spin forever: a stuck or unknown-status job
                    # (RUNNING/QUEUED/unexpected) resolves to a rendered timeout warning.
                    bs[err_key] = (f"{phase} search timed out after "
                                   f"{int(blast._MAX_WAIT)}s (last status: {status})")
            except Exception as e:
                bs[err_key] = f"{phase} search failed: {e}"
    st.session_state["blast"] = bs

    # Display whatever has grounded so far (Swiss-Prot first, then TrEMBL appended).
    sp = bs.get("sp") or []
    full = bs.get("full") or []
    merged = blast.merge_homologues(sp, full) if sp else full
    if merged:
        rows = homologues_to_dict(merged)
        st.dataframe(
            [
                {
                    "accession": r["accession"]["value"],
                    "reviewed": "✓" if r["reviewed"] else "",
                    "identity %": r.get("identity"),
                    "e-value": r.get("evalue"),
                    "protein": r.get("protein_name"),
                    "organism": r.get("organism"),
                    "source": r["accession"]["provenance"]["url"],
                }
                for r in rows
            ],
            column_config={
                "e-value": st.column_config.NumberColumn("e-value", format="%.1e"),
                "identity %": st.column_config.NumberColumn("identity %", format="%.1f"),
                "source": st.column_config.LinkColumn("source"),
            },
        )

    for err in (bs.get("sp_err"), bs.get("full_err")):
        if err:
            st.warning(err)   # partial result — labeled, never hidden

    pending = [
        p
        for p, k in [("Swiss-Prot", "sp"), ("UniProtKB+TrEMBL", "full")]
        if bs.get(k) is None and bs.get(k + "_err") is None
    ]
    if pending:
        with st.spinner(f"Searching {', '.join(pending)}…"):
            time.sleep(3)
        st.rerun()


def _render_analogues():
    raw = st.session_state.get("dossier_raw")
    if not raw or not raw.get("smiles"):
        st.info("Run Mode 1 first — analogue search needs the target structure.")
        return
    target = raw["smiles"].value
    target_orgs = (raw.get("natural_signal") or {}).get("organisms") or []
    n = st.slider("Max analogues to classify", 5, 100, 30,
                  help="COCONUT top-100 (deduped) fed to the model; trim for latency on a local model.")
    if not st.button("Find analogues & propose transformations", key="ana_run"):
        return
    with st.spinner("COCONUT similarity → transformation reasoning…"):
        res = analogue_transformations(target, target_organisms=target_orgs,
                                       target_rhea_matches=raw.get("rhea_matches"), max_analogues=n)
    if "error" in res:
        st.error(res["error"])
        return
    st.caption(f"Showing {res['shown']} distinct analogues of {res.get('total', '?')} above "
               "COCONUT's similarity threshold. Transformations are inferred (model-proposed), "
               "not curated facts.")
    if res.get("reasoning_error"):
        st.warning(f"Reasoning unavailable ({res['reasoning_error']}) — analogues shown without transformations.")
    for a in analogues_to_dict(res["analogues"]):
        with st.container(border=True):
            cols = st.columns([1, 2])
            with cols[0]:
                img = draw_molecule(a["smiles"])
                if img is not None:
                    st.image(img, caption=a.get("name") or a["analogue"]["value"])
            with cols[1]:
                prov = a["analogue"]["provenance"]
                st.markdown(f"**[{a['analogue']['value']}]({prov['url']})** — {a.get('name') or ''}")
                t = a.get("transformation")
                if t:
                    badge = "grounded (Rhea)" if a["rhea"] else f"inferred · {t['reasoning']['model']}"
                    arrow = "→ target" if t["direction"] == "target_is_product" else (
                            "target →" if t["direction"] == "target_is_substrate" else "↔ target")
                    st.markdown(f"**{t['reaction_class']}** ({arrow}) · _{badge}_")
                    st.caption(t["rationale"])
                if a["rhea"]:
                    st.markdown(f"Curated: [{a['rhea']['rhea_id']}]({a['rhea']['rhea_url']}) — {a['rhea']['equation']}")
                if a["organism_overlap"]:
                    st.caption("Shared organism(s): " + ", ".join(a["organism_overlap"]))


tab1, tab2, tab3 = st.tabs(["Mode 1 — grounded candidates", "Homologue expansion (BLAST)",
                            "Analogues & transformations"])

with tab1:
    # --- Target panel ---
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
            text, _ = natural_signal_badge(sig)
            st.markdown(f"**Natural-product signal:** {text}")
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

        # --- Filters (grounding type + organism) ---
        cands = dossier.get("candidates", [])
        groundings = sorted({c.get("grounding") for c in cands if c.get("grounding")})
        organisms = sorted({c.get("organism") for c in cands if c.get("organism")})
        with st.sidebar:
            st.divider()
            sel_g = st.multiselect("Grounding", groundings, default=groundings)
            sel_o = st.multiselect("Organism", organisms, default=organisms)

        filtered = [c for c in cands
                    if c.get("grounding") in sel_g
                    and (not c.get("organism") or c.get("organism") in sel_o)]

        # --- Candidate cards, grouped by producing reaction ---
        groups = OrderedDict()
        for c in filtered:
            groups.setdefault(c.get("rhea_id"), []).append(c)

        if not groups:
            st.info("No candidates match the current filters.")

        for rhea_id, group in groups.items():
            head = group[0]
            rhea_num = str(rhea_id).split(":")[-1] if rhea_id else ""
            dep = _depiction(rhea_num) if rhea_num else None
            img = draw_reaction(dep["reactant_smiles"], dep["product_smiles"]) if dep and dep["drawable"] else None
            if img is not None:
                st.image(img)
                st.markdown(f"**{head.get('reaction_equation') or rhea_id}**")
                if dep["undrawable"]:
                    st.caption("not shown (no drawable structure): " + ", ".join(dep["undrawable"]))
            else:
                st.markdown(f"### {head.get('reaction_equation') or rhea_id or '(reaction)'}")
            if head.get("rhea_url"):
                st.caption(f"[{rhea_id}]({head['rhea_url']})")
            for c in group:
                text, color = grounding_badge(c.get("grounding"))
                with st.container(border=True):
                    st.markdown(
                        f"**{c.get('protein_name') or '(unnamed)'}** — {c.get('organism') or '?'}  "
                        f"· <span style='color:{color}'>{text}</span>  "
                        f"· {'reviewed' if c.get('reviewed') else 'TrEMBL'}",
                        unsafe_allow_html=True)
                    ec_claim = c.get("ec") or c.get("reaction_ec")
                    st.markdown(
                        f"Accession: {claim_link_md(c.get('accession'))} &nbsp;·&nbsp; "
                        f"EC: {claim_link_md(ec_claim)}")

with tab2:
    _render_homologues()

with tab3:
    _render_analogues()
