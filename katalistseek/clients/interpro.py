"""InterPro client: the ordered Pfam domain architecture of a UniProt protein. Grounded
retrieval only — every domain carries an InterPro provenance handle (THE ONE RULE). An
accession InterPro has no Pfam match for (HTTP 204) yields an empty, provenance-tagged list:
a grounded 'no Pfam domains', never an error, never a guess."""
from __future__ import annotations
import time
import httpx
from ..http import get
from ..provenance import Provenance, now_iso

_PROTEIN = "https://www.ebi.ac.uk/interpro/api/entry/pfam/protein/uniprot/{acc}/"
_PAGE = "https://www.ebi.ac.uk/interpro/protein/UniProt/{acc}/entry/pfam/"
_RETRY_SLEEP = 0.6   # brief backoff between retries — EBI briefly throttles a burst of cold requests


def _parse_domains(data: dict) -> list[dict]:
    """Flatten InterPro results into ordered domain instances. One instance per
    entry_protein_locations element; multi-fragment instances span min-start..max-end."""
    out: list[dict] = []
    for entry in (data.get("results") or []):
        meta = entry.get("metadata") or {}
        pfam_acc, name = meta.get("accession"), meta.get("name")
        if not pfam_acc:
            continue
        for prot in (entry.get("proteins") or []):
            for loc in (prot.get("entry_protein_locations") or []):
                frags = [f for f in (loc.get("fragments") or []) if f.get("start") is not None]
                if not frags:
                    continue
                out.append({"pfam_acc": pfam_acc, "name": name,
                            "start": min(f["start"] for f in frags),
                            "end": max(f.get("end", f["start"]) for f in frags)})
    out.sort(key=lambda d: (d["start"], d["end"]))
    return out


def _protein_length(data: dict) -> int | None:
    """Total residue count of the protein (same across all entries) — needed to scale a domain
    track so members align by residue position. None when InterPro doesn't report it."""
    for entry in (data.get("results") or []):
        for prot in (entry.get("proteins") or []):
            n = prot.get("protein_length")
            if isinstance(n, int) and n > 0:
                return n
    return None


def domains_for_accession(accession: str, client: httpx.Client | None = None,
                          attempts: int = 3) -> dict:
    """Fetch one protein's ordered Pfam domains. Retries transient failures (timeout / EBI throttle
    under a burst of cold requests) up to `attempts` times — a single blip must not permanently blank
    a member. A retrieval failure returns the REAL error (type + message), not a generic string, so
    the cause is visible. A 204 stays a grounded empty (never retried — it is a definitive answer)."""
    acc = (accession or "").strip()
    if not acc:
        return {"accession": acc, "domains": [], "error": "empty accession", "provenance": None}
    url = _PROTEIN.format(acc=acc)
    last = None
    for attempt in range(attempts):
        try:
            resp = get(url, client=client)
            prov = Provenance("InterPro", f"InterPro:pfam:{acc}", _PAGE.format(acc=acc), now_iso())
            if resp.status_code == 204:    # unknown accession OR real protein with no Pfam match
                return {"accession": acc, "domains": [], "length": None, "error": None, "provenance": prov}
            data = resp.json()
            return {"accession": acc, "domains": _parse_domains(data),
                    "length": _protein_length(data), "error": None, "provenance": prov}
        except Exception as e:
            last = e
            if attempt + 1 < attempts:
                time.sleep(_RETRY_SLEEP)
    return {"accession": acc, "domains": [], "provenance": None,
            "error": f"InterPro unavailable after {attempts} tries: {type(last).__name__}: {str(last)[:140]}"}
