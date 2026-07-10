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


_SYSTEM = (
    "You are an enzymology-aware organic chemist. For each numbered reaction that can PRODUCE "
    "the target molecule, judge how relevant it is to BIOSYNTHESISING the target de novo. Is it "
    "the committed step that builds the target's core scaffold (on_pathway_biosynthesis), a "
    "peripheral tailoring of an already-complex relative (peripheral_modification), or merely the "
    "release of the target from a conjugate — deglycosylation, ester/amide hydrolysis "
    "(incidental_release)? Use 'unclear' only when the chemistry is genuinely insufficient. Give a "
    "short reaction role and a one-line rationale grounded in the reaction chemistry. Do NOT name "
    "any enzyme, EC number, gene, accession, or organism in your output. Reason from the reaction "
    "chemistry alone. Call rank_reactions exactly once, one entry per reaction index."
)

_RANK_MAX_ATTEMPTS = 4


def _prompt(target_name: str, target_smiles: str, reactions: list) -> str:
    lines = [f"Target molecule: {target_name}", f"Target SMILES: {target_smiles}", "",
             "Reactions that produce the target (each may be catalysed by several enzymes):"]
    for r in reactions:
        lines.append(f"[{r['index']}] EC {r['ec'] or '?'} · {r['equation']}")
    return "\n".join(lines)


def _valid_verdict(r) -> bool:
    return (isinstance(r, dict) and isinstance(r.get("index"), int)
            and isinstance(r.get("tier"), str) and r.get("tier") in TIERS)


def _rank_reactions(llm, target_name, target_smiles, reactions) -> dict:
    """One batched call, retrying on empty/no-tool-call/all-malformed. Returns
    {index: verdict-dict}. Raises after _RANK_MAX_ATTEMPTS exhausted."""
    for _ in range(_RANK_MAX_ATTEMPTS):
        result = llm.respond(_SYSTEM,
                             [{"role": "user", "content": _prompt(target_name, target_smiles, reactions)}],
                             [RANK_TOOL], max_tokens=min(1500 * len(reactions) + 2048, 16000),
                             tool_choice=RANK_TOOL["name"])
        calls = [b for b in result["content"] if b.get("type") == "tool_use"]
        if calls:
            raw = (calls[0].get("input") or {}).get("results")
            valid = {r["index"]: r for r in raw if _valid_verdict(r)} if isinstance(raw, list) else {}
            if valid:
                return valid
    raise ValueError(f"model did not return a usable rank_reactions call after {_RANK_MAX_ATTEMPTS} attempts")


@dataclass(frozen=True)
class ReactionRelevance:
    tier: str
    role: str
    rationale: str
    on_pathway: bool
    claim: Claim            # value=tier, label="inferred", provenance=None
    reasoning: dict         # {backend, model, at}


def _tier_key(reaction: dict) -> int:
    rel = reaction.get("relevance")
    return TIER_ORDER.index(rel.tier) if rel else len(TIER_ORDER)   # unranked sinks last


def rank_candidates(result: dict, *, llm=None) -> dict:
    """Reason per reaction, propagate the verdict to candidates, order by tier.
    Fails loud: returns raw order + ranking_error on any failure, dropping nothing."""
    reactions = reactions_from_result(result)
    if not reactions:
        return {"reactions": [], "ranking_error": None}
    for r in reactions:                                             # reviewed-first then organism
        r["members"].sort(key=lambda c: (not c.get("reviewed"), c.get("organism") or ""))
    llm = llm or make_llm()
    smi = result.get("smiles")
    target_smiles = smi.value if hasattr(smi, "value") else (smi or "")
    try:
        verdicts = _rank_reactions(llm, result.get("target", ""), target_smiles, reactions)
    except Exception as e:
        for r in reactions:
            r["relevance"] = None
        return {"reactions": reactions, "ranking_error": str(e)}
    stamp = {"backend": llm.backend, "model": llm.model, "at": now_iso()}
    for r in reactions:
        v = verdicts.get(r["index"])
        r["relevance"] = None if v is None else ReactionRelevance(
            tier=v["tier"], role=v.get("role", ""), rationale=v.get("rationale", ""),
            on_pathway=bool(v.get("on_pathway")),
            claim=Claim(v["tier"], "inferred", None), reasoning=dict(stamp))
    reactions.sort(key=_tier_key)
    return {"reactions": reactions, "ranking_error": None}
