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


_TRIAGE_SYSTEM = (
    "You are an enzymology-aware organic chemist. For each analogue, classify the single most likely "
    "ONE-STEP biochemical transformation that would convert it into the target molecule (target is the "
    "PRODUCT). Give direction, a short reaction_class, a one-line rationale, and whether it is plausibly a "
    "single enzymatic step. Do NOT name any enzyme, EC number, gene, accession, or organism. "
    "Call classify_transformations exactly once.")
_CLASSIFY_MAX_ATTEMPTS = 4


def _triage_prompt(target_smiles, routes):
    lines = [f"Target (product): {target_smiles}", "", "Analogues:"]
    for i, r in enumerate(routes):
        lines.append(f"[{i}] {r['analog_smiles']} — {r['delta'].get('summary', '')}")
    return "\n".join(lines)


def _valid_class(r):
    return (isinstance(r, dict) and isinstance(r.get("index"), int)
            and isinstance(r.get("reaction_class"), str))


def triage_routes(routes, target_smiles, *, llm):
    """Stage 1 — cheap chemistry triage over all routes (NO pockets). Annotates each route
    with `transformation` + `survivor` (one_step plausible). Retries on empty/malformed."""
    if not routes:
        return []
    for r in routes:
        r["transformation"], r["survivor"] = None, False
    for _ in range(_CLASSIFY_MAX_ATTEMPTS):
        resp = llm.respond(_TRIAGE_SYSTEM, [{"role": "user", "content": _triage_prompt(target_smiles, routes)}],
                           [CLASSIFY_TOOL], max_tokens=min(150 * len(routes) + 1024, 8000))
        calls = [b for b in resp["content"] if b.get("type") == "tool_use"]
        if calls:
            raw = (calls[0].get("input") or {}).get("results")
            valid = [r for r in raw if _valid_class(r)] if isinstance(raw, list) else []
            if valid:
                for item in valid:
                    i = item["index"]
                    if 0 <= i < len(routes):
                        routes[i]["transformation"] = {
                            "reaction_class": item["reaction_class"], "direction": item.get("direction", "either"),
                            "rationale": item.get("rationale", ""), "one_step": bool(item.get("one_step"))}
                        routes[i]["survivor"] = bool(item.get("one_step"))
                return routes
    raise ValueError(f"chemistry triage returned no usable classification after {_CLASSIFY_MAX_ATTEMPTS} attempts")
