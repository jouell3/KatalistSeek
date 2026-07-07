"""COCONUT client: is a molecule a known natural product? Returns a labeled SIGNAL,
never a gate. natural=false is NEUTRAL (COCONUT is not exhaustive: sub-detection,
transient intermediates, activated cofactor species, or simply never deposited)."""
from __future__ import annotations
import httpx
from rdkit import Chem
from ..http import post_json, get_json
from ..provenance import Provenance, now_iso

_SEARCH = "https://coconut.naturalproducts.net/api/search"
_RECORD = "https://coconut.naturalproducts.net/api/schemas/bioschemas/{cid}"
_RECORD_URL = "https://coconut.naturalproducts.net/compounds/{cid}"
ORG_CAP = 15


def _connectivity_block(smiles: str):
    mol = Chem.MolFromSmiles((smiles or "").strip())
    if mol is None:
        return None
    try:
        return Chem.MolToInchiKey(mol).split("-")[0]  # stereo/charge-insensitive
    except Exception:
        return None


def is_natural_product(smiles: str, client: httpx.Client | None = None) -> dict:
    block = _connectivity_block(smiles)
    if block is None:
        return {"error": f"could not parse molecule: {smiles!r}"}
    try:
        resp = post_json(_SEARCH, {"query": block, "type": "inchikey", "limit": 1}, client=client)
        hits = ((resp.get("data") or {}).get("data")) or []
    except Exception as e:
        return {"error": f"COCONUT unavailable: {e}"}
    if not hits:
        return {"natural": False, "label": "not-natural", "query_inchikey": block, "provenance": None}
    cid = hits[0].get("identifier")
    if not cid:
        return {"error": "COCONUT hit missing identifier — cannot ground provenance"}
    prov = Provenance("COCONUT", f"COCONUT:{cid}", _RECORD_URL.format(cid=cid), now_iso())
    out = {"natural": True, "label": "natural", "query_inchikey": block,
           "coconut_id": cid, "name": hits[0].get("name"), "organisms": [], "provenance": prov}
    try:
        rec = get_json(_RECORD.format(cid=cid), client=client)
        about = rec.get("about") or {}
        out["name"] = rec.get("name") or out["name"]
        out["organisms"] = [o for o in (about.get("taxonomicRange") or []) if o][:ORG_CAP]
    except Exception:
        pass  # a search hit still stands even if the detail fetch fails
    return out
