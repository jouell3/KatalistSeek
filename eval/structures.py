# eval/structures.py
"""Path A: map each dataset sequence to its exact UniProt accession (BLAST top hit at
>=99% identity — reuses the shipped BLAST client) then fetch its AlphaFold PDB text. This
is the SAME structure source the tool ships. Enzymes that don't map, or have no AlphaFold
model, resolve to None (skipped, counted) — path C (folding) is deferred."""
from __future__ import annotations
from katalistseek.clients import blast
from katalistseek.clients import alphafold


def resolve_accession_for_sequence(sequence, *, min_identity=99.0, client=None) -> str | None:
    result = blast.find_homologues(sequence=sequence, client=client)
    hits = result.get("hits") or []
    if result.get("error") or not hits:
        return None
    top = hits[0]
    ident = top.get("identity")
    if ident is None or float(ident) < min_identity:
        return None
    acc = top.get("accession")
    return acc.value if hasattr(acc, "value") else acc   # hit accession is a Claim


def resolve_structures(dataset, *, client=None) -> dict:
    out = {}
    for eid, seq in dataset.enzymes.items():
        try:
            acc = resolve_accession_for_sequence(seq, client=client)
            if not acc:
                out[eid] = None
                continue
            pred = alphafold.fetch_prediction(acc, client=client)
            url = pred.get("pdb_url") if not pred.get("error") else None
            if not url:
                out[eid] = None
                continue
            out[eid] = {"accession": acc, "pdb_text": alphafold.fetch_structure(url, client=client)}
        except Exception:
            out[eid] = None                       # never let one enzyme abort the batch
    return out
