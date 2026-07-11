"""Derive per-reaction BLAST branches from a ranked Mode-1 result. Pure — no I/O.
One branch per producing Rhea reaction, seeded by its first reviewed candidate. THE ONE
RULE: every seed accession is a grounded UniProt id already present in the ranked result."""
from __future__ import annotations

_RELEVANT_TIERS = ("on_pathway_biosynthesis", "peripheral_modification")


def branches_from_rank(rank_result: dict, *, all_tiers: bool = False) -> list[dict]:
    """[{rhea_id, ec, seed_accession, protein_name, tier}] in the ranked result's order
    (already tier-sorted). Default keeps tiers 1+2; all_tiers keeps every tier. Members are
    pre-sorted reviewed-first by rank_candidates, so members[0] is the seed. A reaction with
    no members yields seed_accession=None (surfaced by the view, never silently dropped)."""
    branches = []
    for r in (rank_result or {}).get("reactions") or []:
        rel = r.get("relevance")
        tier = rel.get("tier") if rel else "unclear"
        if not all_tiers and tier not in _RELEVANT_TIERS:
            continue
        members = r.get("members") or []
        seed = members[0] if members else None
        branches.append({
            "rhea_id": r.get("rhea_id"),
            "ec": r.get("ec"),
            "seed_accession": ((seed or {}).get("accession") or {}).get("value"),
            "protein_name": (seed or {}).get("protein_name"),
            "tier": tier,
        })
    return branches
