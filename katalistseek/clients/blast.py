"""EBI BLASTp homologue expansion. Submit a seed sequence to the EBI Job
Dispatcher (compute runs on EBI); poll; parse hits into provenance-wrapped
candidates labeled `inferred` (a homology hypothesis, never a confirmed fact).
Reaches TrEMBL fold-homologues that EC-keyed lookup can never surface."""
from __future__ import annotations
import hashlib
import os
import time
import httpx
from ..http import get_json, get_text, post_form
from ..provenance import Provenance, Claim, now_iso

_BASE = "https://www.ebi.ac.uk/Tools/services/rest/ncbiblast"
_UNIPROT_FASTA = "https://rest.uniprot.org/uniprotkb/{acc}.fasta"
_ENTRY = "https://www.uniprot.org/uniprotkb/{acc}/entry"
_EMAIL = os.environ.get("KATALISTSEEK_EMAIL", "katalistseek@example.com")
_DB = os.environ.get("KATALISTSEEK_BLAST_DB", "uniprotkb_swissprot")
_MAX_WAIT = float(os.environ.get("KATALISTSEEK_BLAST_MAXWAIT", "600"))
_POLL_INTERVAL = float(os.environ.get("KATALISTSEEK_BLAST_INTERVAL", "5"))
_cache: dict = {}  # (seq_sha1, db) -> parsed hit list


def seq_from_accession(accession: str, *, client: httpx.Client | None = None) -> str:
    fasta = get_text(_UNIPROT_FASTA.format(acc=accession.strip()), client=client)
    return "".join(ln for ln in fasta.splitlines() if ln and not ln.startswith(">"))


def submit_blast(sequence: str, database: str, *, client: httpx.Client | None = None) -> str:
    data = {"email": _EMAIL, "program": "blastp", "stype": "protein",
            "database": database, "sequence": sequence}
    return post_form(_BASE + "/run", data, client=client).strip()


def blast_status(job_id: str, *, client: httpx.Client | None = None) -> str:
    return get_text(_BASE + f"/status/{job_id}", client=client).strip()


def _parse_blast_json(raw: dict, max_hits: int, seed_accession: str | None) -> list[dict]:
    """Pure: EBI ncbiblast JSON -> provenance-wrapped homologue candidates.
    Accession is grounded (a live UniProt record); the candidate is labeled
    `inferred` because shared fold is not shared activity."""
    out = []
    for h in (raw.get("hits") or [])[:max_hits]:
        acc = h.get("hit_acc")
        if not acc:
            continue
        hsps = h.get("hit_hsps") or []
        hsp = hsps[0] if hsps else {}
        prov = Provenance("EBI BLASTp vs UniProtKB", acc, _ENTRY.format(acc=acc), now_iso())
        out.append({
            "accession": Claim(acc, "grounded", prov),
            "protein_name": h.get("hit_desc"),
            "organism": h.get("hit_os"),
            "reviewed": h.get("hit_db") == "SP",
            "identity": hsp.get("hsp_identity"),
            "evalue": hsp.get("hsp_expect"),
            "alignment": {
                "query_aligned": hsp.get("hsp_qseq", ""),
                "subject_aligned": hsp.get("hsp_hseq", ""),
                "query_start": hsp.get("hsp_query_from", 1),
                "subject_start": hsp.get("hsp_hit_from", 1),
            },
            "grounding": "homology",
            "label": "inferred",
            "seed_accession": seed_accession,
        })
    return out


def fetch_homologues(job_id: str, *, max_hits: int = 50, seed_accession: str | None = None,
                     client: httpx.Client | None = None) -> list[dict]:
    raw = get_json(_BASE + f"/result/{job_id}/json", client=client)
    return _parse_blast_json(raw, max_hits, seed_accession)


def find_homologues(accession: str = "", sequence: str = "", *, database: str = "",
                    max_hits: int = 50, client: httpx.Client | None = None) -> dict:
    """Synchronous submit+poll+fetch. Never raises into the caller: returns {"error": ...}."""
    try:
        db = database or _DB
        seq = (sequence or "").strip()
        if not seq:
            if not (accession or "").strip():
                return {"error": "provide either an accession or a sequence"}
            seq = seq_from_accession(accession, client=client)
        if not seq:
            return {"error": f"could not obtain a sequence for '{accession}'"}
        key = (hashlib.sha1(seq.encode()).hexdigest(), db)
        if key not in _cache:
            job = submit_blast(seq, db, client=client)
            waited = 0.0
            while waited < _MAX_WAIT:
                try:
                    status = blast_status(job, client=client)
                except Exception:
                    # A failed status read is a MISSED READING, not a result: EBI returns a
                    # transient 500 on /status while the job itself runs fine. Keep polling;
                    # _MAX_WAIT still bounds the wait.
                    status = ""
                if status == "FINISHED":
                    break
                if status in ("ERROR", "FAILURE", "NOT_FOUND"):
                    return {"error": f"BLAST job {job} status={status}"}
                time.sleep(_POLL_INTERVAL)
                waited += _POLL_INTERVAL
            else:
                return {"error": f"BLAST job {job} did not finish within {_MAX_WAIT}s"}
            _cache[key] = fetch_homologues(job, max_hits=10_000,
                                           seed_accession=accession or None, client=client)
        hits = _cache[key][:max_hits]
        return {"seed_accession": accession or None, "database": db,
                "n_hits": len(hits), "hits": hits}
    except Exception as e:
        return {"error": f"BLAST failed: {e}"}


def merge_homologues(primary: list[dict], extra: list[dict]) -> list[dict]:
    """Union of two search phases, deduped by accession. `primary` (Swiss-Prot,
    reviewed) wins on collision; only accessions new in `extra` (TrEMBL) are added."""
    seen = {h["accession"].value for h in primary}
    return list(primary) + [h for h in extra if h["accession"].value not in seen]
