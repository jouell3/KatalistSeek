"""Drive the discovery pipeline over the pinned analogues → actual rows. Deterministic band uses
NO llm; LLM band (added in Task 4) calls the real classify_and_reason on exactly the pinned set."""
from __future__ import annotations
from ..core.discovery import (discover_routes, run_one_route, classify_analog_role,
                              classify_and_reason)
from ..clients.rhea_index import load_index


def _bucket(entry: dict, role: dict) -> str:
    """Deterministic pre-Route-B bucket (see plan Global Constraints)."""
    if role["is_product_sibling"] and entry.get("producing"):
        return "product_homologue"
    if role["is_substrate_eligible"]:
        return "substrate_homologue"
    return "grid"


def deterministic_cells(entry: dict) -> dict:
    role = classify_analog_role(entry["delta"], appears_as_product=entry.get("appears_as_product", False),
                                appears_as_substrate=entry.get("appears_as_substrate", False))
    return {"oligomer_drop": bool((entry.get("oligomer") or {}).get("drop")),
            "grounded": bool(entry.get("grounded")),
            "appears_as_product": bool(entry.get("appears_as_product")),
            "appears_as_substrate": bool(entry.get("appears_as_substrate")),
            "role": role["role"], "bucket": _bucket(entry, role)}


def _entry_id(e) -> str:
    a = e.get("analog")
    return a["value"] if isinstance(a, dict) else getattr(a, "value", None)


def resolve_entries(molecule, *, client, index=None) -> dict:
    """Fetch all analogues for the target (cassette client), then for each pinned analogue return an
    entry that has been through run_one_route (side flags + producing present). Pinned analogues that
    landed in the grid (not auto-processed) are pulled through run_one_route on demand."""
    if index is None:
        index = load_index() or {}
    fetched = discover_routes(molecule.smiles, client=client, index=index, max_analogues=None)
    by_id = {}
    for e in fetched.get("routes", []) + fetched.get("substrate_only", []):
        by_id[_entry_id(e)] = e                          # already through run_one_route
    grid_by_id = {_entry_id(e): e for e in fetched.get("grid", [])}
    out = {}
    for a in molecule.analogues:
        aid = a["id"]
        if aid in by_id:
            out[aid] = by_id[aid]
        elif aid in grid_by_id:
            e = grid_by_id[aid]
            route = run_one_route(e, molecule.smiles, chebi_ids=(e.get("chebi_ids") or None), client=client)
            out[aid] = route if route is not None else e
        # else: pinned id not found in fetch -> omitted; the scorecard flags it as missing (Task 5)
    return out
