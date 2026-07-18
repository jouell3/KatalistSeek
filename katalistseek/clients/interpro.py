"""InterPro client: the ordered Pfam domain architecture of a UniProt protein. Grounded
retrieval only — every domain carries an InterPro provenance handle (THE ONE RULE). An
accession InterPro has no Pfam match for (HTTP 204) yields an empty, provenance-tagged list:
a grounded 'no Pfam domains', never an error, never a guess."""
from __future__ import annotations
import httpx
from ..http import get
from ..provenance import Provenance, now_iso

_PROTEIN = "https://www.ebi.ac.uk/interpro/api/entry/pfam/protein/uniprot/{acc}/"
_PAGE = "https://www.ebi.ac.uk/interpro/protein/UniProt/{acc}/entry/pfam/"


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


def domains_for_accession(accession: str, client: httpx.Client | None = None) -> dict:
    acc = (accession or "").strip()
    if not acc:
        return {"accession": acc, "domains": [], "error": "empty accession", "provenance": None}
    try:
        resp = get(_PROTEIN.format(acc=acc), client=client)
    except Exception as e:
        return {"accession": acc, "domains": [], "provenance": None,
                "error": f"InterPro unavailable: {type(e).__name__}: {str(e)[:120]}"}
    prov = Provenance("InterPro", f"InterPro:pfam:{acc}", _PAGE.format(acc=acc), now_iso())
    if resp.status_code == 204:            # unknown accession OR real protein with no Pfam match
        return {"accession": acc, "domains": [], "error": None, "provenance": prov}
    return {"accession": acc, "domains": _parse_domains(resp.json()),
            "error": None, "provenance": prov}
