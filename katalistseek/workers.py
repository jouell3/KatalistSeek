"""Headless job workers: bridge existing clients/core logic to a JobHandle. Run inside
ui_jobs daemon threads — they must NOT call st.*. Each writes incremental results via the
handle so the UI can poll and render progressively."""
from __future__ import annotations
import dataclasses
import time
from .clients import blast
from .core.analogues import fetch_analogues, classify_analogues
from .core.discovery import discover_routes, triage_routes, transfer_feasibility, rank_route_reactions, split_route_by_relevance
from .core.pocket import resolve_representative_pockets
from .core.relevance import rank_candidates
from .model import make_llm
from .serialize import pocket_to_dict, ranked_to_dict, discovery_to_dict

_PHASES = [("Swiss-Prot", "uniprotkb_swissprot"), ("UniProtKB (incl. TrEMBL)", "uniprotkb")]


def blast_worker(handle, seed: str) -> None:
    seq = blast.seq_from_accession(seed)
    ph = [{"label": lbl, "job": blast.submit_blast(seq, db), "res": None, "err": None}
          for lbl, db in _PHASES]
    started = time.time()
    while any(p["res"] is None and p["err"] is None for p in ph):
        for p in ph:
            if p["res"] is not None or p["err"] is not None:
                continue
            status = blast.blast_status(p["job"])
            if status == "FINISHED":
                p["res"] = blast.fetch_homologues(p["job"], max_hits=50, seed_accession=seed)
            elif status in ("ERROR", "FAILURE", "NOT_FOUND"):
                p["err"] = f"{p['label']} search {status}"
            elif time.time() - started > blast._MAX_WAIT:
                p["err"] = f"{p['label']} timed out after {int(blast._MAX_WAIT)}s (last: {status})"
        sp = ph[0]["res"] or []
        full = ph[1]["res"] or []
        merged = blast.merge_homologues(sp, full) if sp else full
        handle.set_result({"hits": merged, "sp_err": ph[0]["err"], "full_err": ph[1]["err"]})
        handle.set_progress(sum(1 for p in ph if p["res"] is not None or p["err"] is not None), len(ph))
        if any(p["res"] is None and p["err"] is None for p in ph):
            time.sleep(3)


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


def discovery_fetch_worker(handle, target, max_analogues) -> None:
    """FETCH job (free): analog bridge, no reasoning. Stores serialized routes."""
    handle.set_progress(0, 1)
    fetched = discover_routes(target, max_analogues=max_analogues)
    handle.set_result(discovery_to_dict(fetched))
    handle.set_progress(1, 1)


def discovery_reason_worker(handle, target, backend, max_analogues) -> None:
    """REASON job (gated): re-derive raw routes (no Claim objects cross session_state), then
    Stage-1 triage and Stage-2 transfer on survivors. Progressive. Fails loud into
    reasoning_error; never raises out of the thread."""
    handle.set_progress(0, 3)
    routes = []
    base = None
    try:
        llm = make_llm(backend=backend)
        fetched = discover_routes(target, max_analogues=max_analogues)
        routes = fetched.get("routes", [])
        base = {"target": target, "substrate_only": fetched.get("substrate_only", []),
                "grid": fetched.get("grid", []),
                "refused": fetched.get("refused", False), "message": fetched.get("message", "")}
        triaged = triage_routes(routes, target, llm=llm)
        survivors = [r for r in triaged if r.get("survivor")]
        implausible = [r for r in triaged if not r.get("survivor")]
        handle.set_result(discovery_to_dict({**base, "survivors": survivors,
                                             "implausible": implausible, "reasoning_error": None}))
        handle.set_progress(1, 3)
        survivors = rank_route_reactions(survivors, target, llm=llm)
        for r in survivors:
            split_route_by_relevance(r)
        handle.set_progress(2, 3)
        survivors = transfer_feasibility(survivors, target, llm=llm)
        relevance_error = next((r.get("relevance_error") for r in survivors if r.get("relevance_error")), None)
        handle.set_result(discovery_to_dict({**base, "survivors": survivors, "implausible": implausible,
                                             "reasoning_error": None, "relevance_error": relevance_error}))
        handle.set_progress(3, 3)
    except Exception as e:
        if base is None:
            base = {"target": target, "substrate_only": [], "grid": [], "refused": False, "message": ""}
        handle.set_result(discovery_to_dict({**base, "survivors": routes, "implausible": [],
                                             "reasoning_error": str(e)}))
        handle.set_progress(3, 3)
