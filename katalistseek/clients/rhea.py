"""Rhea client: molecule (SMILES) -> curated reactions that produce/consume it ->
EC + reviewed UniProt enzymes, each grounded. This task adds ChEBI resolution only;
query_rhea() is added in the next task."""
from __future__ import annotations
import httpx
from rdkit import Chem
from ..http import post_json

_UNICHEM_CONN_URL = "https://www.ebi.ac.uk/unichem/api/v1/connectivity"
_UNICHEM_TRIES = 3
_TIMEOUT = 45.0


def chebi_variants(smiles: str, client: httpx.Client | None = None) -> list[str]:
    """All ChEBI ids sharing this molecule's InChIKey connectivity (neutral + charged
    forms). Rhea writes reactions with charged forms, so keeping the whole set lets us
    recognise the molecule on either side. [] if unparseable or no ChEBI match."""
    mol = Chem.MolFromSmiles((smiles or "").strip())
    if mol is None:
        return []
    inchikey = Chem.MolToInchiKey(mol)
    last_exc = None
    for _ in range(_UNICHEM_TRIES):  # UniChem is slow/flaky; retry a few times
        try:
            data = post_json(_UNICHEM_CONN_URL, {"type": "inchikey", "compound": inchikey},
                             timeout=_TIMEOUT, client=client)
            if not isinstance(data, dict):
                return []
            seen, variants = set(), []
            for src in data.get("sources", []):
                cid = src.get("compoundId")
                if str(src.get("shortName", "")).lower() == "chebi" and cid and cid not in seen:
                    seen.add(cid)
                    variants.append(f"CHEBI:{cid}")
            return variants  # [] if no ChEBI form (unresolvable, not an error)
        except Exception as e:
            last_exc = e
    raise last_exc  # UniChem unreachable after retries -> let query_rhea surface it
