"""Headless job workers: bridge existing clients/core logic to a JobHandle. Run inside
ui_jobs daemon threads — they must NOT call st.*. Each writes incremental results via the
handle so the UI can poll and render progressively."""
from __future__ import annotations
import dataclasses
import time
from .clients import blast
from .core.analogues import fetch_analogues, classify_analogues
from .core.pocket import resolve_representative_pockets
from .core.relevance import rank_candidates
from .model import make_llm
from .serialize import pocket_to_dict, ranked_to_dict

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
