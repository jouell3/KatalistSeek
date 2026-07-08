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
