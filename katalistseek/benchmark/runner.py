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
        # run_one_route drops the entry's `grounded`/`oligomer` fields; discover_routes only
        # auto-processes grounded, non-oligomer analogues, so restore that invariant here — else
        # deterministic_cells reads a missing `grounded` as False for every auto-processed analogue.
        e.setdefault("grounded", True)
        e.setdefault("oligomer", {"drop": False})
        by_id[_entry_id(e)] = e
    grid_by_id = {_entry_id(e): e for e in fetched.get("grid", [])}
    out = {}
    for a in molecule.analogues:
        aid = a["id"]
        if aid in by_id:
            out[aid] = by_id[aid]
        elif aid in grid_by_id:
            e = grid_by_id[aid]
            route = run_one_route(e, molecule.smiles, chebi_ids=(e.get("chebi_ids") or None), client=client)
            if route is not None:
                route.setdefault("grounded", e.get("grounded"))   # run_one_route drops these;
                route.setdefault("oligomer", e.get("oligomer"))   # carry them from the grid entry
                out[aid] = route
            else:
                out[aid] = e
        # else: pinned id not found in fetch -> omitted; the scorecard flags it as missing (Task 5)
    return out


def _top_relevance_tier(route) -> str:
    rel = route.get("reaction_relevance") or {}
    tiers = [rr.tier for rr in rel.values() if rr is not None]
    # prefer an on-pathway/peripheral tier if present, else the first known tier
    for pref in ("on_pathway_biosynthesis", "peripheral_modification"):
        if pref in tiers:
            return pref
    return tiers[0] if tiers else ""


def _best_transfer(route) -> str:
    order = {"plausible": 0, "uncertain": 1, "unlikely": 2}
    verdicts = [c["verdict"].feasible for c in route.get("classes", []) if c.get("verdict")]
    return min(verdicts, key=lambda f: order.get(f, 3)) if verdicts else ""


def llm_cells(entries, molecule, *, llm, client=None, index=None) -> dict:
    """Run the REAL classify_and_reason on exactly the pinned routes, then read each analogue's
    LLM-band cells from the result. Product routes -> relevance_tier + transfer_feasible;
    substrate routes -> routeB_one_step."""
    routes = [e for e in entries.values() if e.get("producing")]
    substrate_only = [e for e in entries.values() if not e.get("producing")]
    result = classify_and_reason(routes, substrate_only, [], molecule.smiles,
                                 llm=llm, client=client, index=index)
    by_id = {}
    for r in result.get("product_homologue", []):
        by_id[_entry_id(r)] = {"relevance_tier": _top_relevance_tier(r),
                               "transfer_feasible": _best_transfer(r), "routeB_one_step": ""}
    for r in result.get("substrate_homologue", []):
        t = r.get("transformation") or {}
        by_id[_entry_id(r)] = {"relevance_tier": "", "transfer_feasible": "",
                               "routeB_one_step": bool(t.get("one_step"))}
    return by_id


def actual_rows(molecule, *, client, llm=None, index=None) -> list:
    entries = resolve_entries(molecule, client=client, index=index)
    llm_by_id = llm_cells(entries, molecule, llm=llm, client=client, index=index) if llm else {}
    rows = []
    for a in molecule.analogues:
        aid = a["id"]
        e = entries.get(aid)
        row = {"analogue_id": aid, "analogue_smiles": a.get("smiles", ""), "analogue_name": a.get("name", "")}
        if e is None:
            row["notes"] = "MISSING: analogue not found in fetch"
            rows.append(row)
            continue
        row.update(deterministic_cells(e))
        row.update(llm_by_id.get(aid, {"relevance_tier": "", "transfer_feasible": "", "routeB_one_step": ""}))
        rows.append(row)
    return rows
