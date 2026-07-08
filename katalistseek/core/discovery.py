"""Novel-molecule discovery: when a target isn't grounded in Rhea, bridge to the closest
grounded structural analog, run the producing-reaction spine ON THE ANALOG for grounded
surrogate enzymes, then reason (cheap chemistry triage -> structural pocket transfer, for
true candidates only) about non-native substrate acceptance. Outputs cited, confidence-graded
HYPOTHESES. THE ONE RULE: identifiers come only from live analog lookups; verdicts are inferred."""
from __future__ import annotations
from dataclasses import dataclass
from ..clients.coconut import similar_molecules
from ..clients.rhea import query_rhea
from ..chem import structural_delta
from ..core.modes import build_candidates
from ..core.pocket import resolve_representative_pockets
from ..model import make_llm, CLASSIFY_TOOL, TRANSFER_TOOL
from ..provenance import Claim, now_iso

_REFUSAL = ("No curated analog within similarity ≥ {tau:.0%} (shared-core fraction of the "
            "target skeleton) — genuinely novel chemistry with no documented neighbor to reason from.")


def discover_routes(target_smiles, *, client=None, max_analogues=None, tau=0.5) -> dict:
    """FETCH phase (free): COCONUT analogs -> τ gate (MCS core fraction) -> Rhea-membership
    filter (producing = route; consumed-only = substrate_only aside) -> surrogate enzymes."""
    sim = similar_molecules(target_smiles, max_analogues=max_analogues, client=client)
    if "error" in sim:
        return sim
    routes, substrate_only = [], []
    for a in sim.get("analogues", []):
        try:
            delta = structural_delta(target_smiles, a["smiles"])
        except Exception:
            continue                                    # unparseable analog — skip, never guess
        if delta.get("core_fraction", 0.0) < tau:
            continue                                    # τ gate BEFORE the network call
        rhea = query_rhea(a["smiles"], client=client)
        if "error" in rhea:
            continue                                    # this analog's lookup failed — skip it
        matches = rhea.get("matches", [])
        if not matches:
            continue                                    # not a grounded analog
        producing = [m for m in matches if m["direction"] == "produces"]
        base = {"analog": a["analogue"], "analog_smiles": a["smiles"], "analog_name": a.get("name"),
                "core_fraction": delta["core_fraction"], "delta": delta}
        if producing:
            candidates, errors = build_candidates(producing, client=client)
            routes.append({**base, "producing": producing, "candidates": candidates,
                           "retrieval_errors": errors})
        else:
            substrate_only.append(base)                 # grounded but only consumed — not a route to make T
    routes.sort(key=lambda r: r["core_fraction"], reverse=True)   # closest analog first
    refused = not routes and not substrate_only
    msg = _REFUSAL.format(tau=tau) if refused else (
        f"{len(routes)} grounded producing-analog route(s); {len(substrate_only)} substrate-only aside(s).")
    return {"target": target_smiles, "routes": routes, "substrate_only": substrate_only,
            "refused": refused, "message": msg}
