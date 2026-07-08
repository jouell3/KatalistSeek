"""COCONUT client: is a molecule a known natural product? Returns a labeled SIGNAL,
never a gate. natural=false is NEUTRAL (COCONUT is not exhaustive: sub-detection,
transient intermediates, activated cofactor species, or simply never deposited)."""
from __future__ import annotations
import httpx
from rdkit import Chem
from ..http import post_json, get_json
from ..provenance import Provenance, Claim, now_iso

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


def similar_molecules(smiles: str, *, page_limit: int = 100, max_analogues: int | None = None,
                      client: httpx.Client | None = None) -> dict:
    """COCONUT Tanimoto-similar natural products, deduped by connectivity (drops the target's
    own stereoisomers/salts). COCONUT caps limit at 100/page and returns no score; results are
    most-similar-first. Fetches producing organisms per surviving analogue."""
    tblock = _connectivity_block(smiles)
    if tblock is None:
        return {"error": f"could not parse target molecule: {smiles!r}"}
    try:
        resp = post_json(_SEARCH, {"query": smiles, "type": "similarity", "limit": page_limit}, client=client)
    except Exception as e:
        return {"error": f"COCONUT similarity unavailable: {e}"}
    data = resp.get("data") or {}
    hits = data.get("data") or []
    out, seen = [], {tblock}
    for h in hits:
        block = _connectivity_block(h.get("canonical_smiles"))
        cid = h.get("identifier")
        if block is None or block in seen or not cid:
            continue
        seen.add(block)
        prov = Provenance("COCONUT", f"COCONUT:{cid}", _RECORD_URL.format(cid=cid), now_iso())
        out.append({"analogue": Claim(cid, "grounded", prov), "smiles": h.get("canonical_smiles"),
                    "name": h.get("name"), "organisms": [], "block": block})
        if max_analogues and len(out) >= max_analogues:
            break
    for a in out:  # producing organisms per analogue (a search hit stands even if this fails)
        try:
            rec = get_json(_RECORD.format(cid=a["analogue"].value), client=client)
            a["organisms"] = [o for o in ((rec.get("about") or {}).get("taxonomicRange") or []) if o][:ORG_CAP]
        except Exception:
            pass
    return {"analogues": out, "total": data.get("total"), "shown": len(out)}
