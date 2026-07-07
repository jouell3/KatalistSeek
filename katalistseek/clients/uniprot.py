"""UniProt client: enzyme records as grounded Claims."""
from __future__ import annotations
import httpx
from ..http import get_json
from ..provenance import Provenance, Claim, now_iso

_SEARCH = "https://rest.uniprot.org/uniprotkb/search"
_ENTRY = "https://www.uniprot.org/uniprotkb/{acc}/entry"


def _parse_enzymes(results: list) -> list[dict]:
    out = []
    for e in results or []:
        acc = e.get("primaryAccession")
        if not acc:
            continue
        rn = (e.get("proteinDescription") or {}).get("recommendedName") or {}
        ecs = rn.get("ecNumbers") or []
        ec_val = ecs[0].get("value") if ecs else None
        prov = Provenance("UniProt", acc, _ENTRY.format(acc=acc), now_iso())
        out.append({
            "accession": Claim(acc, "grounded", prov),
            "protein_name": (rn.get("fullName") or {}).get("value"),
            "ec": Claim(ec_val, "grounded", prov) if ec_val else None,
            "organism": (e.get("organism") or {}).get("scientificName"),
            "reviewed": str(e.get("entryType", "")).startswith("UniProtKB reviewed"),
        })
    return out


def enzymes_by_ec(ec: str, client: httpx.Client | None = None, size: int = 10) -> list[dict]:
    """Reviewed UniProt enzymes annotated with this EC number. [] on empty EC / failure."""
    ec = (ec or "").strip()
    if not ec:
        return []
    try:
        data = get_json(_SEARCH, params={
            "query": f"(ec:{ec}) AND (reviewed:true)",
            "fields": "accession,protein_name,organism_name,ec",
            "format": "json", "size": size}, client=client)
    except Exception:
        return []
    return _parse_enzymes(data.get("results", []))[:size]
