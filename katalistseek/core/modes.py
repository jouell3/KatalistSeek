"""Mode 1: 'How do I make [target]?' -> grounded candidate enzymes that produce it.
Tier A only (Rhea-first). Refuses to invent when nothing grounds -- the honesty control."""
from __future__ import annotations
import httpx
from ..clients.pubchem import name_to_smiles
from ..clients.coconut import is_natural_product
from ..clients.rhea import query_rhea
from ..clients.uniprot import enzymes_by_ec


def run_mode1(name: str, client: httpx.Client | None = None,
              gate_on_natural: bool = False) -> dict:
    out = {"target": name, "smiles": None, "natural_signal": None,
           "candidates": [], "grounded": False, "message": ""}

    resolved = name_to_smiles(name, client=client)
    if "error" in resolved:
        out["message"] = f"Could not resolve '{name}' to a structure: {resolved['error']}"
        return out
    out["smiles"] = resolved["smiles"]
    smiles = resolved["smiles"].value

    signal = is_natural_product(smiles, client=client)
    out["natural_signal"] = signal
    if "error" in signal:
        if gate_on_natural:
            out["message"] = (
                f"Natural-product gate cannot be evaluated: COCONUT signal unavailable "
                f"({signal['error']}). Refusing to proceed on an unverified target."
            )
            return out
        # Gate off: record the unavailability and continue to Rhea.
        out["np_note"] = f"natural-product signal unavailable: {signal['error']}"
    elif gate_on_natural and signal.get("label") == "not-natural":
        out["message"] = (f"'{name}' is not in COCONUT (natural-product gate is ON): "
                          "stopping. Turn the gate off to proceed on non-natural targets.")
        return out

    rhea = query_rhea(smiles, client=client)
    if "error" in rhea:
        out["message"] = f"Rhea retrieval failed: {rhea['error']}"
        return out
    producing = [m for m in rhea.get("matches", []) if m["direction"] == "produces"]
    if not producing:
        out["message"] = (f"Could not ground a curated reaction that PRODUCES '{name}' in Rhea. "
                          "Refusing to invent a precursor or enzyme.")
        return out

    seen: set[str] = set()
    for m in producing:
        for e in m["enzymes"]:
            acc = e["accession"].value
            if acc in seen:
                continue
            seen.add(acc)
            out["candidates"].append({
                "accession": e["accession"], "protein_name": e.get("protein_name"),
                "ec": e.get("ec"), "organism": e.get("organism"), "reviewed": e.get("reviewed"),
                "rhea_id": m["rhea_id"], "rhea_url": m["rhea_url"], "reaction_ec": m["ec"],
                "grounding": "rhea-reaction",
            })
        # EC bridge: enzymes that catalyze this reaction's EC but aren't annotated to the reaction.
        ec_claim = m.get("ec")
        if ec_claim:
            for e in enzymes_by_ec(ec_claim.value, client=client):
                acc = e["accession"].value
                if acc in seen:
                    continue
                seen.add(acc)
                out["candidates"].append({
                    "accession": e["accession"], "protein_name": e.get("protein_name"),
                    "ec": e.get("ec"), "organism": e.get("organism"), "reviewed": e.get("reviewed"),
                    "rhea_id": m["rhea_id"], "rhea_url": m["rhea_url"], "reaction_ec": ec_claim,
                    "grounding": "ec",
                })
    out["grounded"] = True
    out["message"] = (f"Grounded {len(out['candidates'])} candidate enzyme(s) that produce '{name}' "
                     f"across {len(producing)} curated Rhea reaction(s).")
    return out
