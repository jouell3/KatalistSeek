"""ChEBI client: resolve a ChEBI id to ChEBI's own SMILES (via OLS4). For drawing
structures. None when ChEBI has no SMILES for the id (e.g. a macromolecule) or on error."""
from __future__ import annotations
from urllib.parse import quote
import httpx
from ..http import get_json

_OLS_TERM = "https://www.ebi.ac.uk/ols4/api/ontologies/chebi/terms/{iri}"


def _iri(num: str) -> str:
    return quote(quote(f"http://purl.obolibrary.org/obo/CHEBI_{num}", safe=""), safe="")


def chebi_smiles(chebi_id: str, client: httpx.Client | None = None) -> str | None:
    num = str(chebi_id or "").strip().split(":")[-1]
    if not num:
        return None
    try:
        data = get_json(_OLS_TERM.format(iri=_iri(num)), client=client)
        smi = (data.get("annotation") or {}).get("smiles_string")
    except Exception:
        return None
    if isinstance(smi, list):
        smi = smi[0] if smi else None
    return smi or None


def chebi_name(chebi_id: str, client: httpx.Client | None = None) -> str | None:
    """ChEBI's own preferred label (OLS4 term ``label``) for the id, e.g. "starch" for
    CHEBI:28017. None when ChEBI has no term for the id or on error."""
    num = str(chebi_id or "").strip().split(":")[-1]
    if not num:
        return None
    try:
        data = get_json(_OLS_TERM.format(iri=_iri(num)), client=client)
        label = data.get("label")
    except Exception:
        return None
    return label or None
