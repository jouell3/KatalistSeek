"""UniProt client: enzyme records as grounded Claims."""
from __future__ import annotations
import httpx
from ..http import get_json
from ..provenance import Provenance, Claim, now_iso

_SEARCH = "https://rest.uniprot.org/uniprotkb/search"
_ENTRY = "https://www.uniprot.org/uniprotkb/{acc}/entry"
_ENTRY_JSON = "https://rest.uniprot.org/uniprotkb/{acc}"
_FEATURE_ROLE = {"Binding site": "binding", "Active site": "catalytic", "Site": "site"}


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
    """Reviewed UniProt enzymes annotated with this EC number.
    Returns [] on empty EC or a genuine empty result; propagates transport/HTTP errors."""
    ec = (ec or "").strip()
    if not ec:
        return []
    data = get_json(_SEARCH, params={
        "query": f"(ec:{ec}) AND (reviewed:true)",
        "fields": "accession,protein_name,organism_name,ec",
        "format": "json", "size": size}, client=client)
    return _parse_enzymes(data.get("results", []))


def binding_residues(accession: str, client: httpx.Client | None = None) -> list[dict]:
    """Annotated binding/active-site residues for one accession, as grounded Claims.

    Tier-1 source for pocket resolution. Each feature location is expanded to
    individual residue positions. Returns [] when the entry carries no such
    features (a genuine empty result, not an error)."""
    accession = (accession or "").strip()
    if not accession:
        return []
    data = get_json(_ENTRY_JSON.format(acc=accession), params={
        "fields": "ft_binding,ft_act_site,ft_site", "format": "json"}, client=client)
    prov = Provenance("UniProt", accession, _ENTRY.format(acc=accession), now_iso())
    out: list[dict] = []
    for ft in data.get("features", []):
        role = _FEATURE_ROLE.get(ft.get("type"))
        if not role:
            continue
        loc = ft.get("location") or {}
        start = (loc.get("start") or {}).get("value")
        end = (loc.get("end") or {}).get("value")
        if start is None or end is None:
            continue
        ligand = (ft.get("ligand") or {}).get("name")
        for pos in range(int(start), int(end) + 1):
            out.append({"position": pos, "role": role, "ligand": ligand,
                        "residue": Claim(pos, "grounded", prov)})
    return out
