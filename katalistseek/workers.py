"""Headless job workers: bridge existing clients/core logic to a JobHandle. Run inside
ui_jobs daemon threads — they must NOT call st.*. Each writes incremental results via the
handle so the UI can poll and render progressively."""
from __future__ import annotations
import dataclasses
import time
from .clients import blast, clustalo
from .core.analogues import fetch_analogues, classify_analogues
from .core.discovery import (discover_routes, run_one_route, classify_and_reason, reaction_compatibility,
                              survey_analogs, assess_pocket_fit_one)
from .core.pocket import resolve_representative_pockets, resolve_pocket
from .core.pocket_summary import summarize_pocket_family
from .core.relevance import rank_candidates
from .core.msa import columns_for_positions, residues_at_columns
from .core.pocket_volume import anchored_descriptors
from .clients.alphafold import fetch_prediction, fetch_structure
from .model import make_llm, AnthropicLLM
from .serialize import pocket_to_dict, ranked_to_dict, discovery_to_dict

_BRANCH_DB = "uniprotkb_swissprot"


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
            status = blast.blast_status(job)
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


def discovery_second_opinion_worker(handle, substrate_smiles, analog_smiles, target_smiles) -> None:
    """On-demand cloud second opinion for ONE class. Advisory only — it never touches the gate
    or any stored verdict; it just returns a fresh cloud reading for the UI to display. Wrapped so
    a missing/invalid ANTHROPIC_API_KEY is a friendly message, not a daemon-thread crash."""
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


def discovery_run_one_worker(handle, target, backend, entry) -> None:
    """On-demand: fetch + reason ONE grid candidate and sort it into a processed bucket
    (product_homologue / substrate_homologue), or leave it in the grid if the analog is
    ungroundable or has neither role. `entry` is a serialized grid entry; its
    chebi_ids (empty -> None) drive run_one_route's local-first / live-fallback resolution.
    Fails loud into the handle; never calls st.*."""
    handle.set_progress(0, 2)
    empty = {"product_homologue": [], "substrate_homologue": []}
    try:
        llm = make_llm(backend=backend)
        route = run_one_route(entry, target, chebi_ids=(entry.get("chebi_ids") or None))
        if route is None:                                   # ungroundable — stays in the grid
            handle.set_result(discovery_to_dict({**empty, "grid": [entry],
                                                 "reasoning_error": None, "message": "ungroundable — no reaction found"}))
            handle.set_progress(2, 2)
            return
        handle.set_progress(1, 2)
        routes = [route] if route.get("producing") else []
        substrate_only = [] if route.get("producing") else [route]
        r = classify_and_reason(routes, substrate_only, [], target, llm=llm)
        handle.set_result(discovery_to_dict({**r, "reasoning_error": None}))
        handle.set_progress(2, 2)
    except Exception as e:
        handle.set_result(discovery_to_dict({**empty, "grid": [entry],
                                             "reasoning_error": str(e), "message": "run failed — retry"}))
        handle.set_progress(2, 2)


def discovery_fetch_worker(handle, target, max_analogues) -> None:
    """FETCH job (free): analog bridge, no reasoning. Stores serialized routes."""
    handle.set_progress(0, 1)
    fetched = discover_routes(target, max_analogues=max_analogues)
    handle.set_result(discovery_to_dict(fetched))
    handle.set_progress(1, 1)


def discovery_survey_worker(handle, target, max_analogues) -> None:
    """Phase-1 SURVEY job (free, no LLM): exhaustive two-section analog survey. Stores plain dicts."""
    handle.set_progress(0, 1)
    handle.set_result(discovery_to_dict(survey_analogs(target, max_analogues=max_analogues)))
    handle.set_progress(1, 1)


def discovery_reason_worker(handle, target, backend, max_analogues) -> None:
    """REASON job (gated): re-derive raw routes (no Claim objects cross session_state), then
    deterministically route ALL auto analogs into product_homologue (Route A, relevance-ranked
    + structural transfer) / substrate_homologue (Route B, deferred), routing analogs with
    neither role into the grid. Fails loud into reasoning_error; never raises out of the thread."""
    handle.set_progress(0, 2)
    fetched, base = None, None
    empty = {"product_homologue": [], "substrate_homologue": []}
    try:
        llm = make_llm(backend=backend)
        fetched = discover_routes(target, max_analogues=max_analogues)
        base = {"target": target, "refused": fetched.get("refused", False),
                "message": fetched.get("message", "")}
        if fetched.get("refused"):
            handle.set_result(discovery_to_dict({**base, **empty, "grid": fetched.get("grid", []),
                                                 "reasoning_error": None, "relevance_error": None}))
        else:
            handle.set_progress(1, 2)
            def _emit(partial):   # stream: publish partial results as each analogue is reasoned
                handle.set_result(discovery_to_dict({**base, **partial, "reasoning_error": None}))
            r = classify_and_reason(fetched.get("routes", []), fetched.get("substrate_only", []),
                                    fetched.get("grid", []), target, llm=llm, on_progress=_emit)
            handle.set_result(discovery_to_dict({**base, **r, "reasoning_error": None}))
        handle.set_progress(2, 2)
    except Exception as e:
        f = fetched or {}
        base = base or {"target": target, "refused": False, "message": ""}
        grid = list(f.get("grid", [])) + list(f.get("routes", [])) + list(f.get("substrate_only", []))
        handle.set_result(discovery_to_dict({**base, **empty, "grid": grid, "reasoning_error": str(e)}))
        handle.set_progress(2, 2)
        handle.set_progress(3, 3)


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
            status = clustalo.msa_status(job)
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
