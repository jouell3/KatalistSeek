"""PubChem client: resolve a chemical name to a grounded SMILES Claim."""
from __future__ import annotations
from urllib.parse import quote
import httpx
from ..http import get_json
from ..provenance import Provenance, Claim, now_iso

_PROP_FIELDS = ("IsomericSMILES,SMILES,CanonicalSMILES,ConnectivitySMILES,"
                "IUPACName,MolecularFormula,MolecularWeight,InChIKey")
_PROP_URL = ("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{q}/property/"
             + _PROP_FIELDS + "/JSON")
_COMPOUND_URL = "https://pubchem.ncbi.nlm.nih.gov/compound/{cid}"


def _fallback(query: str, client, pubchem_err: str) -> dict:
    """PubChem failed — try the CACTUS resolver (PubChem throttles datacenter IPs, so this is the
    live path once deployed). If CACTUS also fails, surface BOTH errors honestly (never guess)."""
    from . import cactus
    res = cactus.name_to_smiles(query, client=client)
    if "error" not in res:
        return res
    return {"error": f"{pubchem_err}; CACTUS fallback also failed: {res['error']}"}


def name_to_smiles(query: str, client: httpx.Client | None = None) -> dict:
    try:
        data = get_json(_PROP_URL.format(q=quote(query.strip())), client=client)
    except Exception as e:
        return _fallback(query, client, f"PubChem lookup failed for '{query}': {e}")
    props = data.get("PropertyTable", {}).get("Properties", [])
    if not props:
        return _fallback(query, client, f"'{query}' did not resolve in PubChem")
    p = props[0]
    cid = p.get("CID")
    smiles = p.get("IsomericSMILES") or p.get("SMILES") or p.get("CanonicalSMILES")
    if not smiles or cid is None:
        return _fallback(query, client, f"PubChem returned no SMILES/CID for '{query}'")
    prov = Provenance("PubChem", f"CID:{cid}", _COMPOUND_URL.format(cid=cid), now_iso())
    mw = p.get("MolecularWeight")
    return {
        "query": query,
        "cid": cid,
        "smiles": Claim(value=smiles, label="grounded", provenance=prov),
        "canonical_smiles": p.get("CanonicalSMILES") or p.get("ConnectivitySMILES") or smiles,
        "iupac_name": p.get("IUPACName"),
        "molecular_formula": p.get("MolecularFormula"),
        "molecular_weight": float(mw) if mw not in (None, "") else None,
        "inchikey": p.get("InChIKey"),
    }
