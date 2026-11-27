"""Headless job workers: bridge existing clients/core logic to a JobHandle. Run inside
ui_jobs daemon threads — they must NOT call st.*. Each writes incremental results via the
handle so the UI can poll and render progressively."""
from __future__ import annotations
import dataclasses
import time
from .clients import blast, clustalo, uniprot, europepmc, rhea_index, interpro
from .core.analogues import fetch_analogues, classify_analogues
from .core.domains import compare_to_seed
from .core.discovery import reaction_compatibility, survey_analogs, assess_pocket_fit_one, derive_and_ground_precursor
from .core.pocket import resolve_representative_pockets, resolve_pocket
from .core.pocket_summary import summarize_pocket_family
from .core.relevance import rank_candidates
from .core.msa import columns_for_positions, residues_at_columns
from .core.pocket_volume import anchored_descriptors
from .core import mode2_discovery
from .core import pathway_engine
from .core.mode2_pocket_fit import resolve_family_pocket_descriptors, rank_family_pocket_fit
from .clients.alphafold import fetch_prediction, fetch_structure
from .model import make_llm, AnthropicLLM
from .serialize import pocket_to_dict, ranked_to_dict, discovery_to_dict

_BRANCH_DB = "uniprotkb_swissprot"


def _rhea_index():
    """The local Rhea/ChEBI index for grounding analogues. Self-heal: if the on-disk index is
    missing (e.g. a fresh checkout — INDEX_PATH is per-checkout), BUILD it once rather than let
    grounding silently fail (every analogue -> ungrounded). Falls back to None on build failure."""
    idx = rhea_index.load_index()
    if idx is None:
        try:
            idx = rhea_index.build_index()
        except Exception:
            idx = None
    return idx


def candidate_substrates_worker(handle, seed_acc, hits) -> None:
    """Mode 2 discovery step 1 (worker-failure contract)."""
    try:
        payload = mode2_discovery.candidate_substrates(seed_acc, hits, index=_rhea_index())
        handle.set_result({"payload": payload, "err": None}); handle.set_progress(1, 1)
    except Exception as e:
        handle.set_result({"payload": None, "err": str(e)}); handle.set_progress(1, 1)


def family_pockets_worker(handle, members) -> None:
    """Resolve measured pocket descriptors for a family (seed + homologues), ONCE per enzyme.
    Failure-safe. Headless — no st.*."""
    handle.set_progress(0, 1)
    try:
        handle.set_result(resolve_family_pocket_descriptors(members))
    except Exception as e:
        handle.set_result({"err": f"Family pockets unavailable ({type(e).__name__})."})
    handle.set_progress(1, 1)


def pocket_rank_worker(handle, analog_smiles, native_substrate_smiles, member_rows, backend) -> None:
    """Comparative pocket-fit ranking for ONE analogue over the family's measured pockets.
    Failure-safe: any error becomes {"ok": False, "message": ...}. Headless."""
    handle.set_progress(0, 1)
    try:
        llm = make_llm(backend=backend)
        handle.set_result(rank_family_pocket_fit(analog_smiles, native_substrate_smiles, member_rows, llm=llm))
    except Exception as e:
        handle.set_result({"ok": False, "message": f"Ranking unavailable ({type(e).__name__})."})
    handle.set_progress(1, 1)


def _poll_status(status_fn, job: str) -> str:
    """Read one EBI Job Dispatcher status, tolerating a transient upstream failure.

    EBI returns an occasional 500 on /status while the job itself runs fine (seen live
    2026-11-27: the job that 500'd answered QUEUED, 200, on the next request). A failed
    status read is a MISSED READING, not a result — returning "" keeps the caller's loop
    polling, and its own _MAX_WAIT still bounds the wait."""
    try:
        return status_fn(job)
    except Exception:
        return ""


def blast_branch_worker(handle, seed: str) -> None:
    """One SwissProt-only BLAST for a single seed accession. Sets {"hits", "err"}. EVERY failure
    (bad status, timeout, or an exception fetching the seq / submitting / polling) is recorded in
    err with status 'done' — NOT raised — so the branch's expander shows it without sinking the
    other branches or the page, AND without the job re-submitting on every rerun (start_job would
    restart a job left in 'error' status)."""
    try:
        seq = blast.seq_from_accession(seed)
        job = blast.submit_blast(seq, _BRANCH_DB)
        started = time.time()
        while True:
            status = _poll_status(blast.blast_status, job)
            if status == "FINISHED":
                hits = blast.fetch_homologues(job, max_hits=50, seed_accession=seed)
                handle.set_result({"hits": hits, "err": None}); handle.set_progress(1, 1); return
            if status in ("ERROR", "FAILURE", "NOT_FOUND"):
                handle.set_result({"hits": [], "err": f"Swiss-Prot search {status}"}); handle.set_progress(1, 1); return
            if time.time() - started > blast._MAX_WAIT:
                handle.set_result({"hits": [], "err": f"Swiss-Prot search timed out after "
                                                      f"{int(blast._MAX_WAIT)}s (last: {status})"})
                handle.set_progress(1, 1); return
            time.sleep(blast._POLL_INTERVAL)
    except Exception as e:
        handle.set_result({"hits": [], "err": f"Swiss-Prot search error: {type(e).__name__}: {str(e)[:200]}"})
        handle.set_progress(1, 1)


def analogue_fetch_worker(handle, target, target_organisms, target_rhea_matches, max_analogues) -> None:
    handle.set_result(fetch_analogues(target, target_organisms=target_organisms,
                                      target_rhea_matches=target_rhea_matches,
                                      max_analogues=max_analogues))


def pocket_worker(handle, candidates) -> None:
    """Fetch job: resolve ONE representative pocket per EC class, store serialized dicts.
    Headless — no st.*. resolve_representative_pockets is the tested unit."""
    handle.set_progress(0, len(candidates))    # show progress immediately
    groups = resolve_representative_pockets(candidates)
    handle.set_result([{**g, "pocket": pocket_to_dict(g["pocket"])} for g in groups])
    handle.set_progress(len(groups), len(groups))


def enzyme_pocket_worker(handle, acc) -> None:
    """Resolve ONE enzyme's grounded pocket (serialized) for the Mode-2 pocket page. Failure-safe:
    any error becomes {"err": ...} rather than a daemon-thread crash. Headless — no st.*."""
    handle.set_progress(0, 1)
    try:
        handle.set_result(pocket_to_dict(resolve_pocket(acc)))
    except Exception as e:
        handle.set_result({"err": f"Pocket unavailable ({type(e).__name__})."})
    handle.set_progress(1, 1)


def analogue_reason_worker(handle, target, records, backend) -> None:
    llm = make_llm(backend=backend)
    work = list(records)
    handle.set_progress(0, len(work))
    handle.set_result(list(work))
    done = 0
    for i, t in classify_analogues(work, target, llm=llm):
        work[i] = dataclasses.replace(work[i], transformation=t)
        done += 1
        handle.set_result(list(work))
        handle.set_progress(done, len(work))


def rank_worker(handle, result, backend) -> None:
    """Reason step: rank grounded Mode-1 candidates by relevance. Headless — no st.*.
    rank_candidates is the tested unit; it fails loud into ranking_error, never raises here."""
    handle.set_progress(0, 1)
    ranked = rank_candidates(result, llm=make_llm(backend=backend))
    handle.set_result(ranked_to_dict(ranked))
    handle.set_progress(1, 1)


def discovery_reaction_opinion_worker(handle, substrate_smiles, analog_smiles, target_smiles, backend) -> None:
    """Phase-2 primary: reaction-compatibility opinion for ONE product-side reaction on the default
    backend (local unless the user switched to cloud). Advisory — never mutates any stored verdict.
    Failure-safe: any error becomes {"ok": False, "message": ...}, never a daemon-thread crash."""
    handle.set_progress(0, 1)
    try:
        llm = make_llm(backend=backend)
        out = reaction_compatibility(llm, substrate_smiles, analog_smiles, target_smiles)
        handle.set_result({"ok": True, **out})
    except Exception as e:
        handle.set_result({"ok": False, "message": f"Opinion unavailable ({type(e).__name__})."})
    handle.set_progress(1, 1)


def discovery_pocket_fit_worker(handle, analog_smiles, target_smiles, reaction, backend) -> None:
    """Phase-3 on-demand: scoped pocket-fit dossier for ONE reaction on the default backend.
    Failure-safe: any error becomes {"ok": False, "message": ...}."""
    handle.set_progress(0, 1)
    try:
        llm = make_llm(backend=backend)
        handle.set_result(assess_pocket_fit_one(analog_smiles, target_smiles, reaction, llm=llm))
    except Exception as e:
        handle.set_result({"ok": False, "message": f"Pocket assessment unavailable ({type(e).__name__})."})
    handle.set_progress(1, 1)


def discovery_precursor_worker(handle, substrate_smiles, analog_smiles, target_smiles, backend) -> None:
    """On-demand grounded retro: model proposes the required precursor S' and COCONUT grounds whether it
    is a documented natural product. Serialized (existence carries a Provenance). Failure-safe."""
    handle.set_progress(0, 1)
    try:
        llm = make_llm(backend=backend)
        handle.set_result(discovery_to_dict(
            derive_and_ground_precursor(substrate_smiles, analog_smiles, target_smiles, llm=llm)))
    except Exception as e:
        handle.set_result({"ok": False, "message": f"Precursor check unavailable ({type(e).__name__})."})
    handle.set_progress(1, 1)


def discovery_second_opinion_worker(handle, substrate_smiles, analog_smiles, target_smiles) -> None:
    """On-demand cloud second opinion for ONE reaction. It stores a fresh cloud reading; it never
    mutates a stored verdict itself, but the discovery view WEIGHTS this cloud read at ×4 in the
    reaction-compatibility resolution (it is the biggest model), so it can outrun the deterministic
    + local votes. Wrapped so a missing/invalid ANTHROPIC_API_KEY is a friendly message, not a
    daemon-thread crash."""
    handle.set_progress(0, 1)
    try:
        llm = AnthropicLLM()
        out = reaction_compatibility(llm, substrate_smiles, analog_smiles, target_smiles)
        handle.set_result({"ok": True, "model": llm.model, **out})
    except Exception as e:
        handle.set_result({"ok": False,
            "message": f"Cloud second opinion unavailable — set ANTHROPIC_API_KEY to enable. ({type(e).__name__})"})
    handle.set_progress(1, 1)


def pocket_summary_worker(handle, backend, table_rows, context) -> None:
    """On-demand advisory interpretation of a branch's pocket-descriptor table on the default
    backend. Failure-safe: any error becomes {"ok": False, "message": ...}, status 'done'."""
    handle.set_progress(0, 1)
    try:
        llm = make_llm(backend=backend)
        handle.set_result(summarize_pocket_family(llm, table_rows, context))
    except Exception as e:
        handle.set_result({"ok": False,
                           "message": f"Interpretation unavailable ({type(e).__name__})."})
    handle.set_progress(1, 1)


def pocket_summary_second_opinion_worker(handle, table_rows, context) -> None:
    """On-demand CLOUD second opinion for the pocket-descriptor interpretation. Advisory only.
    A missing/invalid ANTHROPIC_API_KEY is a friendly message, not a daemon-thread crash."""
    handle.set_progress(0, 1)
    try:
        llm = AnthropicLLM()
        handle.set_result(summarize_pocket_family(llm, table_rows, context))
    except Exception:
        handle.set_result({"ok": False,
            "message": "Cloud second opinion unavailable — set ANTHROPIC_API_KEY to enable."})
    handle.set_progress(1, 1)


def discovery_survey_worker(handle, target, max_analogues) -> None:
    """Phase-1 SURVEY job (free, no LLM): exhaustive two-section analog survey. Stores plain dicts.
    Failure-safe: any error becomes {"error": ...} in the result (never a raise) so the job lands
    status="done" with an honest result the view can render, instead of status="error"/result=None
    (fail-quiet — the view had nothing to show and rendered a silent blank page)."""
    handle.set_progress(0, 1)
    try:
        handle.set_result(discovery_to_dict(survey_analogs(target, max_analogues=max_analogues)))
    except Exception as e:
        handle.set_result({"error": f"survey failed ({type(e).__name__}): {e}"})
    handle.set_progress(1, 1)


def msa_worker(handle, seed: str, members: list) -> None:
    """Build one Clustal-Omega MSA of seed + family members, and resolve the seed's
    grounded pocket residues (for the focused popover + volume anchoring). FASTA uses
    safe ids s0..sK to dodge Clustal name truncation, remapped back to accessions.
    Every failure lands in result['err'] with status 'done' (never raised) — an errored
    job would be re-submitted by start_job on every rerun."""
    empty = {"alignment": {}, "order": [], "organisms": {}, "pocket_residues": [],
             "raw": "", "provenance": None, "err": None}
    try:
        accs = [seed] + [m["accession"] for m in members]
        organisms = {seed: "(seed)", **{m["accession"]: m.get("organism") for m in members}}
        ids = {f"s{i}": a for i, a in enumerate(accs)}                 # id -> accession
        fasta = "".join(f">s{i}\n{blast.seq_from_accession(a)}\n" for i, a in enumerate(accs))

        job = clustalo.submit_msa(fasta)
        started = time.time()
        while True:
            status = _poll_status(clustalo.msa_status, job)
            if status == "FINISHED":
                break
            if status in ("ERROR", "FAILURE", "NOT_FOUND"):
                handle.set_result({**empty, "err": f"Clustal-Omega {status}"})
                handle.set_progress(1, 1); return
            if time.time() - started > clustalo._MAX_WAIT:
                handle.set_result({**empty, "err": f"Clustal-Omega timed out after "
                                                   f"{int(clustalo._MAX_WAIT)}s (last: {status})"})
                handle.set_progress(1, 1); return
            time.sleep(clustalo._POLL_INTERVAL)

        raw = clustalo.fetch_alignment(job)
        by_id = clustalo.parse_clustal(raw)
        alignment = {ids[i]: seq for i, seq in by_id.items() if i in ids}

        pocket = resolve_pocket(seed)
        pocket_residues = [{"position": r.position, "amino_acid": r.amino_acid, "role": r.role}
                           for r in pocket.residues]

        handle.set_result({"alignment": alignment, "order": accs, "organisms": organisms,
                           "pocket_residues": pocket_residues, "raw": raw,
                           "provenance": clustalo.job_provenance(job).to_dict(), "err": None})
        handle.set_progress(1, 1)
    except Exception as e:
        handle.set_result({**empty, "err": f"MSA error: {type(e).__name__}: {str(e)[:200]}"})
        handle.set_progress(1, 1)


def _descriptors_for(accession, positions):
    """Fetch the AlphaFold PDB for `accession` and measure the anchored pocket, or an
    honest skip. `positions` are this accession's residue numbers (seed = grounded,
    member = MSA-transferred). Attaches the AlphaFold model id + entry URL for UI
    provenance on the success path. The try/except also means a raising fetch_structure /
    anchored_descriptors degrades to THIS member's skip instead of sinking the batch."""
    try:
        pred = fetch_prediction(accession)
        if "error" in pred:
            return {"skipped": f"no AlphaFold model ({pred['error']})"}
        pdb = fetch_structure(pred["pdb_url"])
        desc = anchored_descriptors(pdb, positions, accession=accession)
        if "skipped" not in desc:
            model = pred.get("structure")
            desc = {**desc,
                    "model": (model.value if model else None),
                    "model_url": (model.provenance.url if model and model.provenance else None)}
        return desc
    except Exception as e:
        return {"skipped": f"measurement error: {type(e).__name__}: {str(e)[:120]}"}


def volume_batch_worker(handle, seed: str, members: list, msa: dict) -> None:
    """Measure the pocket of each family member at the seed's binding site transferred
    through the shared MSA. Streams rows as they finish. Whole-batch failure -> err;
    a single member's failure -> that row's skip reason. Never raises."""
    try:
        seed_positions = [r["position"] for r in msa.get("pocket_residues", [])]
        if not seed_positions:
            handle.set_result({"seed_row": None, "rows": [],
                               "err": "seed pocket not grounded — cannot anchor volumes"})
            handle.set_progress(1, 1); return

        alignment = msa.get("alignment", {})
        organisms = msa.get("organisms", {})
        total = 1 + len(members)
        handle.set_progress(0, total)

        seed_row = {"accession": seed, "organism": organisms.get(seed, "(seed)"),
                    "descriptors": _descriptors_for(seed, seed_positions)}
        rows: list = []
        handle.set_result({"seed_row": seed_row, "rows": list(rows), "err": None})
        handle.set_progress(1, total)

        seed_aligned = alignment.get(seed, "")
        cols = columns_for_positions(seed_aligned, seed_positions)   # {pos: col}
        for i, m in enumerate(members, start=1):
            acc = m["accession"]
            member_aligned = alignment.get(acc, "")
            mapped = residues_at_columns(member_aligned, list(cols.values()))
            transferred = [pos for (pos, _aa) in mapped.values() if pos]
            rows.append({"accession": acc, "organism": organisms.get(acc, m.get("organism")),
                         "descriptors": _descriptors_for(acc, transferred)})
            handle.set_result({"seed_row": seed_row, "rows": list(rows), "err": None})
            handle.set_progress(1 + i, total)
    except Exception as e:
        handle.set_result({"seed_row": None, "rows": [],
                           "err": f"volume batch error: {type(e).__name__}: {str(e)[:200]}"})
        handle.set_progress(1, 1)


def _norm_eq(s: str) -> str:
    return " ".join((s or "").lower().split())


def _drift(rxns: list[dict], seed_rhea: set, seed_eqs: set) -> str:
    if not rxns:
        return "no annotated reaction"
    h_rhea = {r["rhea_id"] for r in rxns if r.get("rhea_id")}
    h_eqs = {_norm_eq(r["equation"]) for r in rxns if r.get("equation")}
    if (h_rhea & seed_rhea) or (h_eqs & seed_eqs):
        return "same reaction"
    return "differs"


def substrate_scope_worker(handle, members: list[dict], seed_accession: str) -> None:
    """Per-homologue annotated reactions + drift-vs-seed flag. Worker-failure contract: any top-level
    failure -> {"rows":[], "err":...} with status 'done'. A single member's fetch failure is caught,
    recorded in 'skipped', and skipped — never sinks the batch."""
    try:
        seed_rxns = uniprot.catalytic_reactions(seed_accession)
        seed_rhea = {r["rhea_id"] for r in seed_rxns if r.get("rhea_id")}
        seed_eqs = {_norm_eq(r["equation"]) for r in seed_rxns if r.get("equation")}
        rows, skipped, seen = [], [], set()
        for m in members:
            acc = m.get("accession")
            if not acc or acc in seen:
                continue
            seen.add(acc)
            try:
                rxns = uniprot.catalytic_reactions(acc)
            except Exception as e:
                skipped.append(f"{acc}: {e}")
                continue
            is_seed = acc == seed_accession
            rows.append({"accession": acc, "organism": m.get("organism"),
                         "protein_name": m.get("protein_name"), "reactions": rxns,
                         "drift": "seed" if is_seed else _drift(rxns, seed_rhea, seed_eqs),
                         "is_seed": is_seed})
        if seed_accession not in seen:   # seed absent from the hits -> prepend it explicitly
            rows.insert(0, {"accession": seed_accession, "organism": None, "protein_name": None,
                            "reactions": seed_rxns, "drift": "seed", "is_seed": True})
        rows.sort(key=lambda r: not r.get("is_seed"))   # seed first, stable otherwise
        handle.set_result({"rows": rows, "seed_rhea": sorted(seed_rhea),
                           "skipped": skipped, "err": None})
        handle.set_progress(1, 1)
    except Exception as e:
        handle.set_result({"rows": [], "seed_rhea": [], "skipped": [], "err": str(e)})
        handle.set_progress(1, 1)


def literature_search_worker(handle, term, *, narrow: str = "", patents: bool = False,
                             cursor: str = "*") -> None:
    """Europe PMC literature/patent search (worker-failure contract: failure -> result['err'])."""
    try:
        payload = europepmc.search(term, narrow=narrow, patents=patents, cursor=cursor)
        handle.set_result({"payload": payload, "err": None})
        handle.set_progress(1, 1)
    except Exception as e:
        handle.set_result({"payload": None, "err": str(e)})
        handle.set_progress(1, 1)


def pathway_worker(handle, *, accession: str | None = None, name: str | None = None,
                   smiles: str | None = None) -> None:
    """Mode 3 (Rhea path): resolve the ordered pathway backbone for an enzyme or molecule
    seed. Headless -- no st.*. Worker-failure contract: any top-level (programming) failure
    becomes {"error": ...}, never raised; resolve_pathway itself already reports grounding
    failures (no pathway annotation, no Rhea-grounded reactions, ...) as an honest
    contract["error"] rather than raising, so this try/except is a last-resort safety net."""
    handle.set_progress(0, 1)
    try:
        handle.set_result(pathway_engine.resolve_pathway(
            seed_accession=accession, name=name, smiles=smiles))
    except Exception as e:
        handle.set_result({"error": f"pathway resolution error: {type(e).__name__}: {str(e)[:200]}"})
    handle.set_progress(1, 1)


def _domain_prov(res: dict) -> dict | None:
    prov = res.get("provenance")
    return prov.to_dict() if prov is not None else None


def domains_worker(handle, seed: str, members: list) -> None:
    """Fetch Pfam domain architecture for the seed + members and compute each member's
    comparability vs the seed (deterministic, no model). Worker-failure contract: any
    top-level failure -> {"seed_row": None, "rows": [], "err": ...} with status 'done'. A
    single member's fetch failure lands in that row (verdict 'retrieval_failed'), never sinks
    the batch. Streams rows as they resolve. Headless — no st.*."""
    try:
        total = 1 + len(members)
        handle.set_progress(0, total)
        seed_res = interpro.domains_for_accession(seed)
        seed_domains = seed_res.get("domains") or []
        seed_row = {"accession": seed, "organism": "(seed)", "is_seed": True,
                    "domains": seed_domains, "length": seed_res.get("length"),
                    "provenance": _domain_prov(seed_res),
                    "error": seed_res.get("error"), "verdict": "seed",
                    "missing": [], "extra": []}
        rows: list = []
        handle.set_result({"seed_row": seed_row, "rows": list(rows), "err": None})
        handle.set_progress(1, total)

        seen = {seed}
        for i, m in enumerate(members, start=1):
            acc = m.get("accession")
            if not acc or acc in seen:
                handle.set_progress(1 + i, total)
                continue
            seen.add(acc)
            res = interpro.domains_for_accession(acc)
            domains = res.get("domains") or []
            if res.get("error"):
                cmp = {"verdict": "retrieval_failed", "missing": [], "extra": []}
            elif not seed_domains:
                # Seed has no Pfam annotation — there is no baseline to compare against, so don't
                # blame the member for lacking domains the seed itself never had.
                cmp = {"verdict": "no_seed_baseline", "missing": [], "extra": []}
            else:
                cmp = compare_to_seed(seed_domains, domains)
            rows.append({"accession": acc, "organism": m.get("organism"), "is_seed": False,
                         "domains": domains, "length": res.get("length"),
                         "provenance": _domain_prov(res), "error": res.get("error"), **cmp})
            handle.set_result({"seed_row": seed_row, "rows": list(rows), "err": None})
            handle.set_progress(1 + i, total)
    except Exception as e:
        handle.set_result({"seed_row": None, "rows": [],
                           "err": f"domain fetch error: {type(e).__name__}: {str(e)[:200]}"})
        handle.set_progress(1, 1)
