"""Reaction-relevance reasoning (money-shot layer 1). Collapse grounded Mode-1
candidates by producing-reaction, reason ONCE per reaction (chemistry only, never
identifiers — RANK_TOOL has no identifier field), propagate the verdict to every
candidate under that reaction, and re-order by relevance tier. Fails loud: on any
reasoning failure the raw grounded order is returned and NO candidate is dropped."""
from __future__ import annotations
from collections import OrderedDict
from dataclasses import dataclass
from ..model import make_llm, RANK_TOOL
from ..provenance import Claim, now_iso

TIER_ORDER = ["on_pathway_biosynthesis", "peripheral_modification",
              "incidental_release", "unclear"]
TIERS = set(TIER_ORDER)


def reactions_from_result(result: dict) -> list:
    """Collapse candidates by rhea_id into indexed reactions. Pure — no LLM."""
    matches_by_id = {m.get("rhea_id"): m for m in (result.get("rhea_matches") or [])}
    reactions: "OrderedDict[str, dict]" = OrderedDict()
    for c in result.get("candidates") or []:
        rid = c.get("rhea_id")
        if rid not in reactions:
            rec_ec = c.get("reaction_ec")
            reactions[rid] = {
                "index": len(reactions), "rhea_id": rid, "rhea_url": c.get("rhea_url"),
                "ec": rec_ec.value if rec_ec is not None else None,
                "equation": c.get("reaction_equation"),
                "direction": matches_by_id.get(rid, {}).get("direction", "produces"),
                "members": [],
            }
        reactions[rid]["members"].append(c)
    return list(reactions.values())
