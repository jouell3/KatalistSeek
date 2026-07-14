"""Mode-2 family pocket-fit ranking (the moat): resolve each family member's measured pocket
geometry, then reason comparatively about which member's pocket is most likely to accept a
candidate analogue. Grounded descriptors + one indexed LLM call; the model emits no identifiers."""
from __future__ import annotations
from .pocket import resolve_pocket, resolve_pocket_geometry
from ..clients.alphafold import fetch_prediction, fetch_structure
from ..model import POCKET_RANK_TOOL


def resolve_family_pocket_descriptors(members, *, client=None) -> list[dict]:
    """For each member {accession, protein_name, organism, is_seed}, resolve its OWN grounded pocket
    and measured fpocket geometry. Returns one row per member with descriptors (PocketGeometry.to_dict)
    or None + an honest note when nothing grounds. `index` is assigned here and is how the model's
    scores map back to a member (the model never emits an accession). No network beyond the cached
    AlphaFold fetches; never raises for a single member."""
    rows = []
    for i, m in enumerate(members):
        acc = m["accession"]
        base = {"index": i, "accession": acc, "protein_name": m.get("protein_name"),
                "organism": m.get("organism"), "is_seed": bool(m.get("is_seed")),
                "descriptors": None, "note": None}
        try:
            pk = resolve_pocket(acc, client=client)
            if not getattr(pk, "residues", None):
                base["note"] = (getattr(pk, "note", None) or "no grounded pocket residues")
                rows.append(base); continue
            pred = fetch_prediction(acc, client=client)
            pdb_url = pred.get("pdb_url") if not pred.get("error") else None
            if not pdb_url:
                base["note"] = "no AlphaFold structure"
                rows.append(base); continue
            geom = resolve_pocket_geometry(pk, fetch_structure(pdb_url, client=client))
            if getattr(geom, "geometry", None) is not None:
                base["descriptors"] = geom.geometry.to_dict()
            else:
                base["note"] = (getattr(geom, "note", None) or "no measurable cavity at the pocket")
        except Exception as e:
            base["note"] = f"pocket resolution failed ({type(e).__name__})"
        rows.append(base)
    return rows


_POCKET_RANK_SYSTEM = (
    "You are an enzymology-aware structural chemist. You are given a candidate substrate and several "
    "enzyme binding pockets, each described ONLY by its MEASURED fpocket geometry (volume in cubic "
    "angstrom, hydrophobicity, polarity, polar/apolar SASA, druggability) and referred to by an index. "
    "For each indexed pocket, judge how likely it is to accept the candidate substrate, reasoning "
    "STRICTLY from the measured numbers versus the substrate's size and physicochemistry: is the "
    "substrate too large for the pocket volume, too polar for a hydrophobic surface, and so on. "
    "Do NOT argue from residue identity or that residues are 'flexible' — you are given geometry, not "
    "residues; flexibility is not evidence. Score each pocket 1 to 5 (1 = the measured geometry clearly "
    "excludes the substrate; 5 = it comfortably accommodates it) with a one-line rationale citing a "
    "measured descriptor. Refer to pockets only by index; never name an enzyme, EC, accession, residue, "
    "or organism. The native substrate is given only as context for what these pockets normally bind. "
    "Call rank_pocket_fit exactly once.")
_POCKET_RANK_MAX_ATTEMPTS = 3


def _pocket_rank_prompt(analog_smiles, native_substrate_smiles, scorable):
    lines = [f"Candidate substrate to test: {analog_smiles}",
             f"Native substrate these pockets normally bind (context only): {native_substrate_smiles}",
             "", "Pockets (measured geometry):"]
    for r in scorable:
        d = r["descriptors"]
        lines.append(
            f"[{r['index']}] volume={d['volume']:.0f}A^3 hydrophobicity={d['hydrophobicity']:.0f} "
            f"polarity={d['polarity']:.0f} druggability={d['druggability']:.2f} "
            f"polar_SASA={d['polar_sasa']:.0f} apolar_SASA={d['apolar_sasa']:.0f}")
    return "\n".join(lines)


def rank_family_pocket_fit(analog_smiles, native_substrate_smiles, member_rows, *, llm,
                           max_tokens=2048) -> dict:
    """One comparative POCKET_RANK_TOOL call: score how likely each SCORABLE member's measured pocket
    accepts the analogue (1-5), merged by index onto the members and sorted by score desc. Members
    with descriptors=None are never sent to the model and are returned under 'skipped'. THE ONE RULE:
    the model returns only index/score/rationale; identifiers stay ours. Honest {"ok": False} on
    failure or when the model returns nothing usable.

    max_tokens caps the tool-call output; the default 2048 fits the shipped ~10-member family, but
    a larger batch (e.g. a validation run over dozens of pockets) must raise it or the rankings JSON
    is silently truncated at the ceiling."""
    scorable = [r for r in member_rows if r.get("descriptors")]
    skipped = [r for r in member_rows if not r.get("descriptors")]
    if not scorable:
        return {"ok": False, "message": "no member has a measurable pocket to score"}
    try:
        by_index, reasoning = {}, None
        for _ in range(_POCKET_RANK_MAX_ATTEMPTS):
            resp = llm.respond(_POCKET_RANK_SYSTEM,
                               [{"role": "user", "content": _pocket_rank_prompt(
                                   analog_smiles, native_substrate_smiles, scorable)}],
                               [POCKET_RANK_TOOL], max_tokens=max_tokens, tool_choice=POCKET_RANK_TOOL["name"])
            calls = [b for b in resp["content"] if b.get("type") == "tool_use"]
            if calls:
                inp = calls[0].get("input") or {}
                reasoning = inp.get("reasoning") or reasoning
                for r in inp.get("rankings") or []:
                    if isinstance(r.get("index"), int) and isinstance(r.get("score"), int):
                        by_index[r["index"]] = {"score": max(1, min(5, r["score"])),
                                                "rationale": r.get("rationale") or ""}
                if by_index:
                    break
    except Exception as e:
        return {"ok": False, "message": f"pocket-fit ranking unavailable ({type(e).__name__}): {e}"}
    if not by_index:
        return {"ok": False, "message": "the model returned no usable ranking"}
    scored = [{**r, **by_index[r["index"]]} for r in scorable if r["index"] in by_index]
    scored.sort(key=lambda r: r["score"], reverse=True)
    model = getattr(llm, "model", None) or "model"
    return {"ok": True, "rows": scored, "skipped": skipped, "model": model, "reasoning": reasoning}
