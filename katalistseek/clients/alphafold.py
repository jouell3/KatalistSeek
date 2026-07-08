"""AlphaFold DB client: predicted structure + model handle as grounded provenance."""
from __future__ import annotations
import httpx
from ..http import get_text
from ..provenance import Provenance, Claim, now_iso

_PREDICTION = "https://alphafold.ebi.ac.uk/api/prediction/{acc}"
_ENTRY = "https://alphafold.ebi.ac.uk/entry/{acc}"


def fetch_prediction(accession: str, client: httpx.Client | None = None) -> dict:
    """AlphaFold model metadata for one UniProt accession.

    Success -> {structure: Claim, cif_url, pdb_url, sequence, mean_plddt, version}.
    No model (404 or empty) -> {"error": ...}: an honest 'no structure', never a
    fabricated one. Non-404 transport/HTTP errors propagate to the caller."""
    accession = (accession or "").strip()
    if not accession:
        return {"error": "empty accession"}
    owns = client is None
    client = client or httpx.Client(timeout=30.0, follow_redirects=True)
    try:
        resp = client.get(_PREDICTION.format(acc=accession))
        if resp.status_code == 404:
            return {"error": f"no AlphaFold model for {accession} (404)"}
        resp.raise_for_status()
        data = resp.json()
    finally:
        if owns:
            client.close()
    if not data:
        return {"error": f"no AlphaFold model for {accession} (empty response)"}
    m = data[0]
    prov = Provenance("AlphaFold", accession, _ENTRY.format(acc=accession), now_iso())
    return {
        "structure": Claim(m.get("entryId"), "grounded", prov),
        "cif_url": m.get("cifUrl"),
        "pdb_url": m.get("pdbUrl"),
        "sequence": m.get("uniprotSequence"),
        "mean_plddt": m.get("globalMetricValue"),
        "version": m.get("latestVersion"),
    }


def fetch_structure(cif_url: str, client: httpx.Client | None = None) -> str:
    """Download the model CIF text for one AlphaFold entry."""
    return get_text(cif_url, client=client)
