"""Analogue-transformation orchestrator: COCONUT similar NPs -> RDKit deltas -> ONE batched
LLM classification (chemistry only, never identifiers) -> organism overlap -> ordered dossier.
Rhea grounding is layered in a later step; here every transformation is inferred."""
from __future__ import annotations
import dataclasses
from dataclasses import dataclass
from ..clients.coconut import similar_molecules, _connectivity_block
from ..clients.chebi import chebi_smiles
from ..chem import structural_delta
from ..model import make_llm, CLASSIFY_TOOL
from ..provenance import Claim, now_iso

_SYSTEM = (
    "You are an enzymology-aware organic chemist. For each analogue, classify the single most "
    "likely ONE-STEP biochemical transformation that would inter-convert it with the target "
    "molecule. Report the direction (is the target the substrate or the product, or 'either'), a "
    "short reaction_class (oxidation, reduction, hydroxylation, deamination, methylation, "
    "glycosylation, hydrolysis, isomerization, ...), a one-line rationale, and whether it is "
    "plausibly a single enzymatic step. Direction is a LABEL, not a second reaction (oxidation one "
    "way is reduction the other) — give ONE classification per analogue. Do NOT name any enzyme, "
    "EC number, gene, accession, or organism. Call classify_transformations exactly once."
)


@dataclass(frozen=True)
class Transformation:
    direction: str
    reaction_class: str
    rationale: str
    one_step: bool
    claim: Claim            # value=reaction_class, label="inferred", provenance=None
    reasoning: dict         # {backend, model, at, delta_summary}


@dataclass(frozen=True)
class AnalogueTransformation:
    analogue: Claim
    smiles: str
    name: str | None
    similarity: float | None
    organisms: list
    organism_overlap: list
    delta: dict
    transformation: Transformation | None
    rhea: dict | None
    label: str


def _rhea_partner_blocks(target_rhea_matches, client=None) -> dict:
    """Connectivity blocks of the target's curated one-step partners (opposite reaction side),
    each mapped to its Rhea reaction. Bounded by participants across the target's reactions."""
    partners = {}
    for m in target_rhea_matches or []:
        d = m.get("direction")
        if d == "produces":
            opposite = m.get("left_chebis") or set()
        elif d == "consumes":
            opposite = m.get("right_chebis") or set()
        else:
            opposite = (m.get("left_chebis") or set()) | (m.get("right_chebis") or set())
        for chebi in opposite:
            try:
                block = _connectivity_block(chebi_smiles(chebi, client=client))
            except Exception:
                block = None
            if block and block not in partners:
                partners[block] = {"rhea_id": m["rhea_id"], "rhea_url": m["rhea_url"],
                                   "equation": m.get("equation"), "direction": d}
    return partners


def _prompt(target_smiles: str, deltas: list) -> str:
    lines = [f"Target: {target_smiles}", "", "Analogues:"]
    for d in deltas:
        lines.append(f"[{d['index']}] {d['analogue_smiles']} — {d['delta_summary']}")
    return "\n".join(lines)


def fetch_analogues(target_smiles, *, target_organisms=None, target_rhea_matches=None,
                    max_analogues=None, client=None) -> dict:
    """Free phase: COCONUT similar -> dedupe -> organisms -> RDKit delta -> Rhea grounding.
    Returns cards with transformation=None, grounded-first."""
    sim = similar_molecules(target_smiles, max_analogues=max_analogues, client=client)
    if "error" in sim:
        return sim
    analogue_list = sim["analogues"]
    for a in analogue_list:
        try:
            a["delta"] = structural_delta(target_smiles, a["smiles"])
        except Exception as e:
            a["delta"] = {"summary": f"delta unavailable: {e}"}
    partners = _rhea_partner_blocks(target_rhea_matches, client=client)
    tset = set(target_organisms or [])
    items = []
    for a in analogue_list:
        rhea = partners.get(a["block"])
        items.append(AnalogueTransformation(
            analogue=a["analogue"], smiles=a["smiles"], name=a.get("name"), similarity=None,
            organisms=a.get("organisms", []),
            organism_overlap=sorted(set(a.get("organisms", [])) & tset),
            delta=a["delta"], transformation=None, rhea=rhea,
            label="grounded" if rhea else "inferred"))
    items.sort(key=lambda it: it.rhea is None)   # stable: grounded first
    return {"target": target_smiles, "analogues": items,
            "total": sim.get("total"), "shown": sim.get("shown", len(items))}


# Local models (Ollama/qwen) are stochastically unreliable at forced tool calls: an
# identical request intermittently returns an EMPTY completion (no tool_use/text) OR a
# tool call whose `results` payload is malformed (garbage strings instead of the expected
# {index, ...} dicts). Retry the batch a few times before failing — both failure modes are
# fast and independent, so a handful of attempts recovers the vast majority; and skip any
# individual malformed item so a partly-good response is still used.
_CLASSIFY_MAX_ATTEMPTS = 4


def _valid_result(r) -> bool:
    return (isinstance(r, dict) and isinstance(r.get("index"), int)
            and isinstance(r.get("reaction_class"), str) and isinstance(r.get("direction"), str))


def _classify_batch_results(llm, target_smiles, deltas):
    """Call the model for one batch, retrying on an empty / no-tool-call / all-malformed
    response. Returns the well-formed result items only, or raises after exhausting attempts."""
    for _ in range(_CLASSIFY_MAX_ATTEMPTS):
        result = llm.respond(_SYSTEM, [{"role": "user", "content": _prompt(target_smiles, deltas)}],
                             [CLASSIFY_TOOL], max_tokens=min(1500 * len(deltas) + 2048, 16000),
                             tool_choice=CLASSIFY_TOOL["name"])
        calls = [b for b in result["content"] if b.get("type") == "tool_use"]
        if calls:
            raw = (calls[0].get("input") or {}).get("results")
            valid = [r for r in raw if _valid_result(r)] if isinstance(raw, list) else []
            if valid:
                return valid
        # empty, no tool call, or no usable results -> retry
    raise ValueError(
        f"model did not return a usable classify_transformations call after {_CLASSIFY_MAX_ATTEMPTS} attempts")


def classify_analogues(records, target_smiles, *, llm=None, batch_size=15):
    """Paid phase: classify transformations in batches. Yields (index, Transformation)
    for each record as its batch completes. Raises on backend failure."""
    llm = llm or make_llm()
    for start in range(0, len(records), batch_size):
        batch = list(range(start, min(start + batch_size, len(records))))
        deltas = [{"index": i, "analogue_smiles": records[i].smiles,
                   "delta_summary": records[i].delta.get("summary", "")} for i in batch]
        results = _classify_batch_results(llm, target_smiles, deltas)
        stamp = {"backend": llm.backend, "model": llm.model, "at": now_iso()}
        for r in results:
            i = r["index"]
            if i in batch:
                yield i, Transformation(
                    direction=r["direction"], reaction_class=r["reaction_class"],
                    rationale=r.get("rationale", ""), one_step=bool(r.get("one_step")),
                    claim=Claim(r["reaction_class"], "inferred", None),
                    reasoning={**stamp, "delta_summary": records[i].delta.get("summary", "")})


def analogue_transformations(target_smiles, *, target_organisms=None, target_rhea_matches=None,
                             max_analogues=None, llm=None, client=None) -> dict:
    """Convenience composition (non-UI/back-compat): fetch then classify all."""
    fetched = fetch_analogues(target_smiles, target_organisms=target_organisms,
                              target_rhea_matches=target_rhea_matches,
                              max_analogues=max_analogues, client=client)
    if "error" in fetched:
        return fetched
    records = list(fetched["analogues"])
    reasoning_error = None
    if records:
        try:
            for i, t in classify_analogues(records, target_smiles, llm=llm):
                records[i] = dataclasses.replace(records[i], transformation=t)
        except Exception as e:
            reasoning_error = str(e)
    return {**fetched, "analogues": records, "reasoning_error": reasoning_error}
