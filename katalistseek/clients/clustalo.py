"""EBI Clustal Omega REST client: a FASTA of family sequences -> a column-aligned
map, plus a provenance handle (the Clustal-Omega job URL). Mirrors clients/blast.py:
submit -> poll msa_status -> fetch_alignment. THE ONE RULE: the alignment is computed
by EBI from the passed sequences, never recalled; parse_clustal is pure."""
from __future__ import annotations
import os
import re
import httpx
from ..http import get_text, post_form
from ..provenance import Provenance, now_iso

_BASE = "https://www.ebi.ac.uk/Tools/services/rest/clustalo"
_ENTRY = "https://www.ebi.ac.uk/Tools/services/rest/clustalo/result/{job}/aln-clustal_num"
_EMAIL = os.environ.get("KATALISTSEEK_EMAIL", "katalistseek@example.com")
_MAX_WAIT = float(os.environ.get("KATALISTSEEK_CLUSTALO_MAXWAIT", "600"))
_POLL_INTERVAL = float(os.environ.get("KATALISTSEEK_CLUSTALO_INTERVAL", "5"))

# Clustal aln-clustal_num line: "<id>   <RESIDUES>   <optional running count>".
_SEQLINE = re.compile(r"^(\S+)\s+([A-Za-z-]+)\s*\d*\s*$")


def submit_msa(fasta: str, *, client: httpx.Client | None = None) -> str:
    data = {"email": _EMAIL, "stype": "protein", "sequence": fasta}
    return post_form(_BASE + "/run", data, client=client).strip()


def msa_status(job_id: str, *, client: httpx.Client | None = None) -> str:
    return get_text(_BASE + f"/status/{job_id}", client=client).strip()


def fetch_alignment(job_id: str, *, client: httpx.Client | None = None) -> str:
    """Raw Clustal aln-clustal_num text for a finished job."""
    return get_text(_BASE + f"/result/{job_id}/aln-clustal_num", client=client)


def parse_clustal(aln_text: str) -> dict:
    """Clustal aln-clustal_num -> {seq_id: aligned_seq (gaps preserved)}. Pure."""
    seqs: dict = {}
    for line in aln_text.splitlines():
        if not line or line[0].isspace() or line.startswith("CLUSTAL"):
            continue   # blank / conservation ('   ***') / header line
        m = _SEQLINE.match(line)
        if m:
            seqs.setdefault(m.group(1), []).append(m.group(2))
    return {k: "".join(v) for k, v in seqs.items()}


def job_provenance(job_id: str) -> Provenance:
    return Provenance("EBI Clustal Omega", job_id, _ENTRY.format(job=job_id), now_iso())
