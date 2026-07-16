"""NCI CACTUS resolver — a PubChem FALLBACK for name -> SMILES.

PubChem's PUG REST throttles datacenter IPs (it 503s every request from Cloud Run), which breaks the
Mode-1 entry point once deployed. CACTUS (cactus.nci.nih.gov) is a long-standing NIH name resolver
that answers from cloud egress. THE ONE RULE holds: the SMILES comes from this live call, so it is
grounded (provenance = the CACTUS URL); the formula / InChIKey / MW are RDKit derivations of that
grounded structure (deterministic, not recall), mirroring how depiction derives from a grounded SMILES.

Returns the SAME shape as `pubchem.name_to_smiles` (so callers are unchanged), or {"error": ...}."""
from __future__ import annotations
from urllib.parse import quote
import httpx
from ..http import get_text
from ..provenance import Provenance, Claim, now_iso

_URL = "https://cactus.nci.nih.gov/chemical/structure/{q}/smiles"


def name_to_smiles(query: str, client: httpx.Client | None = None) -> dict:
    from rdkit import Chem
    from rdkit.Chem import Descriptors, rdMolDescriptors
    q = quote(query.strip())
    try:
        text = get_text(_URL.format(q=q), client=client, timeout=15.0)
    except Exception as e:
        return {"error": f"CACTUS lookup failed for '{query}': {e}"}
    # CACTUS returns the SMILES as plain text (occasionally several lines); take the first token.
    smiles = ""
    for line in (text or "").splitlines():
        if line.strip():
            smiles = line.strip()
            break
    mol = Chem.MolFromSmiles(smiles) if smiles else None
    if mol is None:
        return {"error": f"CACTUS returned no usable SMILES for '{query}'"}
    prov = Provenance("NCI CACTUS", f"name:{query.strip()}", _URL.format(q=q), now_iso())
    return {
        "query": query,
        "cid": None,
        "smiles": Claim(value=smiles, label="grounded", provenance=prov),
        "canonical_smiles": Chem.MolToSmiles(mol),
        "iupac_name": None,
        "molecular_formula": rdMolDescriptors.CalcMolFormula(mol),
        "molecular_weight": round(Descriptors.MolWt(mol), 2),
        "inchikey": Chem.MolToInchiKey(mol),
    }
