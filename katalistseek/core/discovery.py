"""Novel-molecule discovery: when a target isn't grounded in Rhea, bridge to the closest
grounded structural analog, run the producing-reaction spine ON THE ANALOG for grounded
surrogate enzymes, then reason (deterministic role routing -> structural pocket transfer, for
product-siblings only) about non-native substrate acceptance. Outputs cited, confidence-graded
HYPOTHESES. THE ONE RULE: identifiers come only from live analog lookups; verdicts are inferred."""
from __future__ import annotations
import dataclasses
from dataclasses import dataclass
from rdkit import Chem
from ..clients.coconut import similar_molecules, is_natural_product, _connectivity_block
from ..clients.rhea import chebi_variants, rhea_reactions_for_chebis
from ..chem import structural_delta, oligomer_verdict, tanimoto, net_atom_change
from ..clients.rhea_index import load_index, resolve_local, smiles_for_chebi
from ..core.modes import build_candidates
from ..chem import reaction_centre_overlap, delta_direction_peak, heteroatom_swap
from ..core.pocket import resolve_representative_pockets, group_candidates_by_ec
from .pocket import resolve_pocket_geometry
from ..clients.alphafold import fetch_prediction, fetch_structure
from ..core.relevance import rank_candidates
from ..model import make_llm, TRANSFER_TOOL, REACTION_COMPAT_TOOL, REACTION_COMPAT_TOOL_LEAN, NATIVE_FIT_TOOL, PRECURSOR_TOOL
from ..provenance import Claim, Provenance, now_iso

_REFUSAL = ("No curated analog within similarity ≥ {tau:.0%} (shared-core fraction of the "
            "target skeleton) — genuinely novel chemistry with no documented neighbor to reason from.")

AUTO_N = 10   # auto-process the grounded, non-oligomer top-N analogs by MCS similarity


def run_one_route(entry, target_smiles, *, chebi_ids=None, client=None) -> dict | None:
    """Retrieve ONE analog's producing reactions from Rhea and build surrogate-enzyme
    candidates. chebi_ids = local index ids (grounded analog) -> NO UniChem. If None (an
    index-miss), fall back to the live chebi_variants (UniChem) path for THIS analog only.
    Returns a route dict (producing possibly [] -> substrate-only aside); None only if the
    analog is ungroundable (no local ids and live fallback yields none)."""
    ids = chebi_ids if chebi_ids is not None else chebi_variants(entry["analog_smiles"], client=client)
    if not ids:
        return None
    res = rhea_reactions_for_chebis(ids, client=client)
    matches = res["matches"]
    producing = [m for m in matches if m["direction"] == "produces"]
    appears_as_product = any(m["direction"] in ("produces", "both") for m in matches)
    appears_as_substrate = any(m["direction"] in ("consumes", "both") for m in matches)
    base = {"analog": entry["analog"], "analog_smiles": entry["analog_smiles"],
            "analog_name": entry.get("analog_name"), "core_fraction": entry["core_fraction"],
            "delta": entry["delta"], "chebi_ids": ids,
            "appears_as_product": appears_as_product, "appears_as_substrate": appears_as_substrate}
    if producing:
        candidates, errors = build_candidates(producing, client=client)
        return {**base, "producing": producing, "candidates": candidates, "retrieval_errors": errors}
    return {**base, "producing": [], "candidates": [], "retrieval_errors": []}


def survey_one_analog(entry, target_smiles, *, index, client=None) -> dict:
    """Retrieve ONE grounded analog's Rhea reactions and split them by side (NO LLM). Product-side
    reactions (the analog is the reaction's product — Route A) get the native substrate resolved and
    a deterministic reaction-compatibility verdict. Substrate-side reactions (analog consumed — Route
    B) are surfaced inert (no verdict this iteration). Reviewed enzymes come with the Rhea fetch, so
    there is no separate enzyme retrieval. Returns `entry` augmented with product_reactions +
    substrate_reactions; THE ONE RULE holds (all ids from the live Rhea fetch)."""
    res = rhea_reactions_for_chebis(entry["chebi_ids"], client=client)
    target_block = _connectivity_block(target_smiles)
    product_reactions, substrate_reactions = [], []
    for m in res["matches"]:
        base = {"rhea_id": m["rhea_id"], "rhea_url": m["rhea_url"], "equation": m.get("equation"),
                "direction": m["direction"], "ec": m.get("ec"), "enzymes": m.get("enzymes") or []}
        if m["direction"] == "produces" or m["direction"] == "both":
            sub = resolve_native_substrate(m, entry["analog_smiles"], index)
            sv, signals = (_signals_for(sub["smiles"], entry["analog_smiles"], target_smiles)
                           if sub else ("uncertain", {}))
            # When the reaction's native substrate IS the target (same molecule by connectivity), this
            # reaction CONSUMES the target to make the analog — the target's downstream / metabolic fate,
            # not a route to make it. Flag it so the UI labels it "consumes the target" rather than the
            # misleading "reaction-incompatible".
            substrate_is_target = bool(sub and target_block
                                       and _connectivity_block(sub["smiles"]) == target_block)
            product_reactions.append({**base,
                "substrate_smiles": sub["smiles"] if sub else None,
                "substrate_provenance": sub["provenance"] if sub else None,
                "signal_verdict": sv, "signals": signals, "substrate_is_target": substrate_is_target,
                "note": _signal_demotion_note(signals) if sv == "incompatible" else None})
        if m["direction"] == "consumes" or m["direction"] == "both":
            prod = resolve_main_product(m, entry["analog_smiles"], index)
            substrate_reactions.append({**base,
                "product_smiles": prod["smiles"] if prod else None,
                "product_provenance": prod["provenance"] if prod else None})
    return {**entry, "product_reactions": product_reactions, "substrate_reactions": substrate_reactions}


def survey_analogs(target_smiles, *, client=None, max_analogues=None, index=None) -> dict:
    """FETCH (free, no LLM): survey EVERY analog. Instant local split (grounded vs not), then for
    each grounded analog retrieve its Rhea reactions (survey_one_analog). Section 1 = grounded analogs
    that have >=1 reaction; Section 2 = everyone else (grounded-but-no-reaction, or natural-but-not-a-
    Rhea-participant) — display-only. Drop-nothing. Refused only when both sections are empty."""
    sim = similar_molecules(target_smiles, max_analogues=max_analogues, client=client)
    if "error" in sim:
        return sim
    if index is None:
        index = load_index() or {}
    section1, section2 = [], []
    for a in sim.get("analogues", []):
        try:
            delta = structural_delta(target_smiles, a["smiles"])
        except Exception:
            continue                                    # unparseable analog — skip, never guess
        res = resolve_local(a["smiles"], index)
        entry = {"analog": a["analogue"], "analog_smiles": a["smiles"], "analog_name": a.get("name"),
                 "core_fraction": delta["core_fraction"], "delta": delta,
                 "oligomer": oligomer_verdict(target_smiles, a["smiles"]),
                 "grounded": res["grounded"], "chebi_ids": res["chebi_ids"]}
        if not res["grounded"]:
            section2.append(entry); continue
        try:
            surveyed = survey_one_analog(entry, target_smiles, index=index, client=client)
        except Exception:
            section2.append(entry); continue            # transient Rhea failure -> show as no-reaction
        if surveyed["product_reactions"] or surveyed["substrate_reactions"]:
            section1.append(surveyed)
        else:
            section2.append(entry)
    section1.sort(key=lambda c: c["core_fraction"], reverse=True)
    section2.sort(key=lambda c: c["core_fraction"], reverse=True)
    refused = not section1 and not section2
    msg = (_REFUSAL.format(tau=0.5) if refused
           else f"{len(section1)} analog(s) with Rhea reactions; {len(section2)} natural without a documented reaction.")
    return {"target": target_smiles, "section1": section1, "section2": section2,
            "refused": refused, "message": msg}


def discover_routes(target_smiles, *, client=None, max_analogues=None, tau=0.5, index=None) -> dict:
    """FETCH: list ALL COCONUT analogs instantly (structural_delta + oligomer_verdict +
    local resolve_local — no per-analog network), auto-process the grounded, non-oligomer
    top-AUTO_N by MCS similarity through run_one_route (producing reactions -> surrogate
    enzymes), and leave everyone else in `grid` (runnable on demand). Drop-nothing: ungrounded
    / oligomer / beyond-top-N analogs are KEPT in the grid, never excluded; a missing index
    degrades to all-ungrounded (all grid). tau is retained as the AUTO ranking is by
    core_fraction; refused only when routes+substrate_only+grid are all empty."""
    sim = similar_molecules(target_smiles, max_analogues=max_analogues, client=client)
    if "error" in sim:
        return sim
    if index is None:
        index = load_index() or {}
    entries = []
    for a in sim.get("analogues", []):
        try:
            delta = structural_delta(target_smiles, a["smiles"])
        except Exception:
            continue                                    # unparseable analog — skip, never guess
        res = resolve_local(a["smiles"], index)
        entries.append({"analog": a["analogue"], "analog_smiles": a["smiles"],
                        "analog_name": a.get("name"), "core_fraction": delta["core_fraction"],
                        "delta": delta, "oligomer": oligomer_verdict(target_smiles, a["smiles"]),
                        "grounded": res["grounded"], "chebi_ids": res["chebi_ids"]})
    ranked = sorted(range(len(entries)), key=lambda i: entries[i]["core_fraction"], reverse=True)
    auto_idx = [i for i in ranked
                if entries[i]["grounded"] and not entries[i]["oligomer"]["drop"]][:AUTO_N]
    auto_set = set(auto_idx)
    routes, substrate_only, spilled = [], [], []
    for i in auto_idx:
        e = entries[i]
        try:
            route = run_one_route(e, target_smiles, chebi_ids=e["chebi_ids"], client=client)
        except Exception:
            route = None                                # transient retrieval failure
        if route is None:
            spilled.append(e)                           # couldn't process -> keep runnable in grid
        elif route["producing"]:
            routes.append(route)
        else:
            substrate_only.append(route)
    grid = [entries[i] for i in range(len(entries)) if i not in auto_set] + spilled
    routes.sort(key=lambda r: r["core_fraction"], reverse=True)   # closest analog first
    for r in routes:
        r["gate"] = gate_route(r, target_smiles, index)   # deterministic verdict now, at fetch time (free)
    refused = not routes and not substrate_only and not grid
    msg = _REFUSAL.format(tau=tau) if refused else (
        f"{len(routes)} auto route(s); {len(substrate_only)} substrate-only; {len(grid)} in grid.")
    return {"target": target_smiles, "routes": routes, "substrate_only": substrate_only,
            "grid": grid, "refused": refused, "message": msg}


_TAU_SCAFFOLD = 0.6   # shared-core fraction of the target at/above which the analogue is a scaffold sibling


def classify_analog_role(delta, *, appears_as_product, appears_as_substrate) -> dict:
    """Deterministic role classifier (NO LLM, NO network). Decides whether an analogue is a
    PRODUCT-sibling of the target (Route A) or a plausible SUBSTRATE for building it (Route B,
    deferred). Signals: (1) documented Rhea side (appears_as_product / appears_as_substrate);
    (2) scaffold relationship from `delta` (shared-core fraction >= tau, and whether the
    analogue is a substructure of the target); (3) Δ sign (target larger than analogue -> a
    build-up, weak substrate lean). Returns {"role", "is_product_sibling",
    "is_substrate_eligible", "rationale"}; role in {product_sibling, substrate, both, neither}.
    THE ONE RULE: inputs are grounded (RDKit delta, Rhea reaction sides); no identifiers emitted."""
    core = delta.get("core_fraction", 0.0)
    analogue_only = delta.get("analogue_only") or []
    target_only = delta.get("target_only") or []
    shares_scaffold = core >= _TAU_SCAFFOLD
    analogue_is_substructure = not analogue_only            # analogue fully inside the shared core -> target = analogue + Δ
    target_bigger = len(target_only) > len(analogue_only)   # positive Δ (build simpler -> more complex)
    is_product_sibling = bool(appears_as_product and shares_scaffold)
    is_substrate_eligible = bool(target_bigger or analogue_is_substructure)
    if is_product_sibling and is_substrate_eligible:
        role = "both"
    elif is_product_sibling:
        role = "product_sibling"
    elif is_substrate_eligible:
        role = "substrate"
    else:
        role = "neither"
    rationale = (f"shared core {core:.0%} ({'≥' if shares_scaffold else '<'} scaffold τ); "
                 f"analogue {'is a substructure of' if analogue_is_substructure else 'differs from'} the target; "
                 f"Δ {'positive (build-up)' if target_bigger else 'non-positive'}; "
                 f"documented as {'product' if appears_as_product else 'non-product'}"
                 f"{' and substrate' if appears_as_substrate else ''}")
    return {"role": role, "is_product_sibling": is_product_sibling,
            "is_substrate_eligible": is_substrate_eligible, "rationale": rationale}


def resolve_native_substrate(producing_match, analog_smiles, index) -> dict | None:
    """Pick the enzyme's native SUBSTRATE from a producing Rhea reaction: the LEFT-side
    (reactant) participant whose structure is most similar to the analogue (the reaction's
    product side). Co-substrates/cofactors (NAD(P)H, O2, SAM, H2O, H+, ...) fall away by low
    similarity -- no blocklist to maintain (which would also brush THE ONE RULE). Returns
    {"smiles", "chebi", "provenance": Provenance} grounded in the cached Rhea file, or None
    when no left participant resolves to a concrete SMILES (the rare generic-ChEBI-class
    edge). No product-space fallback. ChEBI ids are iterated sorted for determinism."""
    left = (producing_match or {}).get("left_chebis") or []
    best, best_sim = None, -1.0
    for chebi in sorted(left):
        smi = smiles_for_chebi(chebi, index)
        if not smi:
            continue
        sim = tanimoto(smi, analog_smiles)
        if sim > best_sim:
            best, best_sim = (chebi, smi), sim
    if best is None:
        return None
    chebi, smi = best
    return {"smiles": smi, "chebi": chebi, "provenance": Provenance(**index["provenance"])}


def resolve_main_product(consuming_match, analog_smiles, index) -> dict | None:
    """Pick the principal PRODUCT of a substrate-side (analog-consumed) Rhea reaction: the
    RIGHT-side participant with the most heavy atoms whose SMILES resolves and differs from the
    analogue. Small co-products (CO2, H2O, AMP, diphosphate, H+, ...) fall away by size -- no
    blocklist to maintain (which would also brush THE ONE RULE); the analogue itself, present on
    the right in a bidirectional 'both' reaction, is excluded by connectivity. Returns
    {"smiles", "chebi", "provenance": Provenance} grounded in the cached Rhea file, or None when
    no concrete right participant resolves (generic-ChEBI-class edge). Used only to DRAW the
    reaction for the eye; never a claim. ChEBI ids iterated sorted for determinism."""
    right = (consuming_match or {}).get("right_chebis") or []
    analog_block = _connectivity_block(analog_smiles)
    best, best_heavy = None, -1
    for chebi in sorted(right):
        smi = smiles_for_chebi(chebi, index)
        if not smi or _connectivity_block(smi) == analog_block:
            continue
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        heavy = mol.GetNumHeavyAtoms()
        if heavy > best_heavy:
            best, best_heavy = (chebi, smi), heavy
    if best is None:
        return None
    chebi, smi = best
    return {"smiles": smi, "chebi": chebi, "provenance": Provenance(**index["provenance"])}


def _match_for_class(route, cls) -> dict | None:
    """The producing Rhea match backing an EC class's representative accession, or None.
    Maps rep accession -> its candidate's rhea_id -> the route's producing entry."""
    rep = cls.get("representative")
    cands = route.get("candidates_for_transfer") or route.get("candidates") or []
    cand = next((c for c in cands if c["accession"].value == rep), None)
    if cand is None:
        return None
    rid = cand.get("rhea_id")
    return next((m for m in route.get("producing") or [] if m.get("rhea_id") == rid), None)


_REACTION_COMPAT_SYSTEM = (
    "You are an enzymology-aware organic chemist. An enzyme performs ONE fixed reaction: it converts a "
    "native substrate S into its product A. That single transformation is the only chemistry it does. "
    "You are NOT asking whether the enzyme can turn A into T — it cannot, and it never does; treating "
    "the difference between A and T as a step the enzyme performs is WRONG. "
    "The real question: the desired product T differs from A by a small structural feature. Picture that "
    "same feature placed on the substrate S instead, giving a modified substrate. If the enzyme runs its "
    "ONE fixed S-to-A reaction on that modified substrate, does it yield T? YES if the differing feature "
    "sits AWAY from the part of the molecule the reaction chemically acts on (the reaction proceeds "
    "unchanged and simply carries the feature through). NO if the feature sits ON the part the reaction "
    "acts on (the enzyme's chemistry is disrupted and cannot yield T). "
    "You are given the three structures and two neutral net-atom-change facts (what the S-to-A reaction "
    "changes, and how T differs from A; a rearrangement with no atoms added or removed is reported as "
    "such). Work out for yourself which part of the molecule the reaction acts on, and where T's "
    "difference sits relative to it; nothing here tells you. Then assign a compatibility verdict "
    "(compatible, not compatible, or uncertain) and confidence (high|medium|low) with a one-line "
    "structural rationale. Do NOT name any enzyme, EC, gene, accession, or organism. Call "
    "assess_reaction_compatibility exactly once.")
_REACTION_COMPAT_MAX_ATTEMPTS = 4
# Single-verdict call, but headroom for verbose reasoners (Sonnet/Opus write longer rationales
# than haiku/qwen and would otherwise truncate at stop_reason=max_tokens on large molecules).
_REACTION_COMPAT_MAX_TOKENS = 8192
# Native thinking level for the LOCAL (un-forced) compat call — qwen must reason to stay calibrated,
# but in its thinking channel (bounded, hidden) rather than the tool's reasoning field. Tune up to
# "medium"/"high" if a case regresses. Ignored by Anthropic (uses the forced reasoning-field schema).
_OLLAMA_COMPAT_THINK = "low"  # "medium" "high"


def reaction_compatibility(llm, substrate_smiles, analog_smiles, target_smiles):
    """One-class-at-a-time reaction-outcome check (its own prompt/tool, distinct from Route B and the
    pocket reasoner). Feeds the model ONLY raw structural facts — the three SMILES plus two honest
    net_atom_change facts (S->A, the enzyme's reaction; A->T, the target modification) — never a
    signal's boolean verdict or description/conclusion. net_atom_change (no MCS) reads isomerisations
    (e.g. chalcone -> flavanone ring closure) correctly as a same-formula rearrangement, unlike
    structural_delta's MCS summary which falsely reports a large shared-core mismatch for them. The
    model must locate the reaction site itself from the structures. Returns
    {"compatible","confidence","rationale"}."""
    reaction_delta = net_atom_change(substrate_smiles, analog_smiles)
    target_delta = net_atom_change(analog_smiles, target_smiles)
    user = (f"Native substrate S: {substrate_smiles}\nProduct A (what the enzyme makes from S): {analog_smiles}\n"
            f"Desired product T: {target_smiles}\n\n"
            f"What the enzyme's fixed reaction does (S to A): {reaction_delta}\n"
            f"How T differs from A: {target_delta}  (picture this same difference placed on the substrate S; "
            f"the enzyme does NOT perform it)\n\n"
            f"Does that difference sit away from the part of the molecule the reaction acts on, so the "
            f"enzyme's one fixed reaction still yields T?")
    # Force the tool (and give it a reasoning scratchpad) ONLY on backends where forcing means no
    # prose preamble — Anthropic. Un-forced local backends reason freely anyway, so they use the
    # LEAN schema (no reasoning field) and are not forced: this keeps them from emitting a long
    # reasoning essay per call (the reasoning field otherwise made qwen ~10x slower for no gain).
    force = getattr(llm, "backend", None) == "anthropic"
    tool = REACTION_COMPAT_TOOL #if force else REACTION_COMPAT_TOOL_LEAN
    # Un-forced local backends: reason in the model's native thinking channel (bounded by the level)
    # instead of the tool's reasoning field. This keeps qwen calibrated (it must reason to get these
    # right) while emitting a SHORT, stable tool call — the lean schema alone made qwen either revert
    # to bias or ramble in free text and never call the tool. Tune _OLLAMA_COMPAT_THINK up if a case
    # regresses. `None` here leaves the instance's own think setting untouched (Anthropic ignores it).
    think = None if force else _OLLAMA_COMPAT_THINK
    for _ in range(_REACTION_COMPAT_MAX_ATTEMPTS):
        resp = llm.respond(_REACTION_COMPAT_SYSTEM, [{"role": "user", "content": user}],
                           [tool], max_tokens=_REACTION_COMPAT_MAX_TOKENS,
                           tool_choice=(tool["name"] if force else None), think=think)
        calls = [b for b in resp["content"] if b.get("type") == "tool_use"]
        if calls:
            inp = calls[0].get("input") or {}
            if inp.get("compatible") in ("compatible", "incompatible", "uncertain") and inp.get("rationale"):
                # stamp which model actually produced this read so the UI labels it honestly
                # (local vs cloud) instead of assuming a local primary + cloud second opinion.
                return {"compatible": inp["compatible"], "confidence": inp.get("confidence", "low"),
                        "rationale": inp["rationale"], "reasoning": inp.get("reasoning", ""),
                        "backend": getattr(llm, "backend", None), "model": getattr(llm, "model", None)}
    raise ValueError(f"reaction-compatibility returned no usable call after {_REACTION_COMPAT_MAX_ATTEMPTS} attempts")


_PRECURSOR_SYSTEM = (
    "You are an enzymology-aware organic chemist. An enzyme performs ONE fixed reaction: it converts a "
    "native substrate S into product A. You are given S, A, and a desired target product T that differs "
    "from A by a small structural feature. Propose the substrate S' that this SAME reaction would convert "
    "into T instead of A — S' relates to T exactly as S relates to A (take S and place on it the same "
    "feature by which T differs from A). S' is ONE reaction step UPSTREAM of T: it MUST be a DIFFERENT "
    "molecule from T (and from S and A) — never return T itself, or S, or A. If no sensible one-step "
    "precursor exists, still return your best distinct S'. Return S' as a valid SMILES. Do NOT name any "
    "enzyme, EC, gene, accession, or organism. Call propose_precursor exactly once.")
_PRECURSOR_MAX_ATTEMPTS = 4


def derive_and_ground_precursor(substrate_smiles, analog_smiles, target_smiles, *, llm, client=None,
                                grounder=None) -> dict:
    """Grounded retro step for ONE product-side reaction: the model proposes the precursor S' that the
    enzyme's documented reaction (S=substrate_smiles -> A=analog_smiles) would convert into the target
    T=target_smiles; then GROUND whether S' is a documented natural product (COCONUT, exact match). A
    deterministic guard checks S'->T is the SAME net atom change as S->A (else low-confidence, not an
    error). The model proposes only a STRUCTURE (SMILES, inferred); every identifier in the verdict
    comes from the live COCONUT call (THE ONE RULE). Returns {"ok": True, "s_prime","rationale",
    "consistent","existence","model"} or {"ok": False, "message"}. grounder injectable for tests."""
    ground = grounder or is_natural_product
    force = getattr(llm, "backend", None) == "anthropic"
    user = (f"Native substrate S: {substrate_smiles}\n"
            f"Product A (what the enzyme makes from S): {analog_smiles}\n"
            f"Desired target product T: {target_smiles}\n\n"
            f"Propose the substrate S' that the same reaction converts into T.")
    # S' identical (by connectivity) to any input is the model punting (e.g. it returned the target
    # itself, delta 0) — not a real one-step-upstream precursor. Reject + retry; if it can only ever
    # return one of these, the loop ends in an honest "couldn't propose a required precursor".
    inputs = {b for b in (_connectivity_block(substrate_smiles), _connectivity_block(analog_smiles),
                          _connectivity_block(target_smiles)) if b}
    for _ in range(_PRECURSOR_MAX_ATTEMPTS):
        resp = llm.respond(_PRECURSOR_SYSTEM, [{"role": "user", "content": user}], [PRECURSOR_TOOL],
                           max_tokens=1024, tool_choice=(PRECURSOR_TOOL["name"] if force else None))
        calls = [b for b in resp["content"] if b.get("type") == "tool_use"]
        if not calls:
            continue
        inp = calls[0].get("input") or {}
        raw = (inp.get("s_prime") or "").strip()
        mol = Chem.MolFromSmiles(raw) if raw else None
        if mol is None or not inp.get("rationale"):
            continue
        s_prime = Chem.MolToSmiles(mol)          # canonical
        if _connectivity_block(s_prime) in inputs:   # degenerate (S'==S/A/T) -> retry, don't ground/show
            continue
        existence = ground(s_prime, client=client)
        if "error" in existence:
            return {"ok": False, "message": f"existence check unavailable ({existence['error'][:120]})"}
        # Guard: S'->T must be the SAME net atom change as the documented S->A. net_atom_change
        # returns the sentinel "structure unparseable" when a side won't parse — two unparseable
        # sides would compare EQUAL and falsely read "consistent", overstating confidence, so treat
        # any unparseable side as not-consistent (never overclaim; this feature exists to be honest).
        nac_ref = net_atom_change(substrate_smiles, analog_smiles)
        consistent = nac_ref == net_atom_change(s_prime, target_smiles) and "unparseable" not in nac_ref
        return {"ok": True, "s_prime": s_prime, "rationale": inp["rationale"],
                "consistent": consistent, "existence": existence, "model": getattr(llm, "model", None)}
    return {"ok": False, "message": "couldn't propose a required precursor"}


_TRANSFER_SYSTEM = (
    "You are an enzymology-aware structural biologist. Each enzyme class is characterized binding its "
    "NATIVE SUBSTRATE S (the reactant of its documented reaction). Judge whether the same pocket could "
    "also accept a NEW substrate (the PRECURSOR) that differs from S by the given delta — this precursor, "
    "NOT the final product, is what the enzyme must dock. Reason from the MEASURED pocket descriptors "
    "provided (volume, hydrophobicity, polarity, SASA, druggability) and the grounded residues; treat "
    "these measured values as ground truth. For EACH conclusion, CITE the specific descriptor that drives "
    "it (e.g. 'unlikely — cavity volume 210 Å³ leaves no room for the added prenyl'). Do NOT assert pocket "
    "properties that are not in the data: if a property (size, hydrophobicity, channel shape) was not "
    "measured, say so rather than inferring it from residue identity. Assign feasible "
    "(plausible|unlikely|uncertain) and confidence (high|medium|low), and ALWAYS give a rationale and the "
    "pocket_features (the cited descriptors/residues) that drive the call. Do NOT name any enzyme, EC, "
    "gene, accession, or organism. Call assess_transfer exactly once.")
_TRANSFER_MAX_ATTEMPTS = 4


@dataclass(frozen=True)
class TransferVerdict:
    feasible: str
    confidence: str
    rationale: str
    pocket_features: str
    substrate_smiles: str   # the native substrate S the pocket was reasoned against
    substrate: Claim        # value=substrate_smiles, label="grounded", Rhea/ChEBI provenance
    claim: Claim            # value=feasible, label="inferred", provenance=None
    reasoning: dict         # {backend, model, at}
    positive_control: "dict | None" = None   # {"fits": bool, "rationale": str} or None


def _pocket_residue_summary(pocket):
    """Compact, identifier-free description of a serialized-or-object pocket for the prompt."""
    tier = getattr(pocket, "tier", None) if pocket is not None else None
    residues = getattr(pocket, "residues", None) or []
    parts = [f"tier={tier}"]
    for r in residues[:12]:
        aa = getattr(r, "amino_acid", "?"); pos = getattr(r, "position", "?"); role = getattr(r, "role", "?")
        parts.append(f"{aa}{pos}:{role}")
    return "; ".join(parts)


def _pocket_geometry_summary(pocket):
    """Measured fpocket descriptors for the prompt; '' when geometry is absent."""
    geom = getattr(pocket, "geometry", None) if pocket is not None else None
    if geom is None:
        return ""
    return (f"MEASURED pocket: volume={geom.volume:.0f}Å³, hydrophobicity={geom.hydrophobicity:.0f}, "
            f"polarity={geom.polarity:.0f}, polar_SASA={geom.polar_sasa:.0f}Å², "
            f"apolar_SASA={geom.apolar_sasa:.0f}Å², druggability={geom.druggability:.2f} "
            f"(anchored on {geom.residue_overlap} grounded residues)")


_POSITIVE_CONTROL_SYSTEM = (
    "You are an enzymology-aware structural biologist. You are given an enzyme's NATIVE substrate and the "
    "MEASURED descriptors of its own binding pocket (volume, hydrophobicity, polarity, SASA, druggability) "
    "plus grounded residues. The native substrate is known to bind here — this is a control. Judge, purely "
    "from the measured descriptors, whether the native substrate plausibly fits, citing the descriptor that "
    "drives your call. Do NOT name any enzyme, EC, gene, accession, or organism. Call assess_native_fit once.")
_POSITIVE_CONTROL_MAX_ATTEMPTS = 3


def _positive_control_prompt(substrate_smiles, pocket):
    geom = _pocket_geometry_summary(pocket)
    line = f"Native substrate: {substrate_smiles} ; pocket: {_pocket_residue_summary(pocket)}"
    if geom:
        line += f" ; {geom}"
    return line


def _positive_control_one(llm, substrate_smiles, pocket):
    """Independent per-class control: does the native substrate fit its own measured pocket?
    Returns {"fits": bool, "rationale": str} or None on failure (never raises)."""
    try:
        for _ in range(_POSITIVE_CONTROL_MAX_ATTEMPTS):
            resp = llm.respond(_POSITIVE_CONTROL_SYSTEM,
                               [{"role": "user", "content": _positive_control_prompt(substrate_smiles, pocket)}],
                               [NATIVE_FIT_TOOL], max_tokens=1024, tool_choice=NATIVE_FIT_TOOL["name"])
            calls = [b for b in resp["content"] if b.get("type") == "tool_use"]
            if calls:
                inp = calls[0].get("input") or {}
                if isinstance(inp.get("fits"), bool) and inp.get("rationale"):
                    return {"fits": inp["fits"], "rationale": inp["rationale"]}
    except Exception:
        return None
    return None


def _apply_positive_control(verdict, control):
    """Attach the control result; if the control FAILED (native substrate does not fit), cap the
    verdict confidence to 'low' with an honest note. Reason-don't-refuse: the verdict still stands."""
    if control is None:
        return dataclasses.replace(verdict, positive_control=None)
    if control.get("fits") is False:
        note = (verdict.pocket_features
                + " — positive control failed: the model could not fit the native substrate, so this fit is not solid.")
        return dataclasses.replace(verdict, confidence="low", pocket_features=note, positive_control=control)
    return dataclasses.replace(verdict, positive_control=control)


def _transfer_prompt(delta_summary, classes):
    lines = [f"Delta (native substrate S → new substrate): {delta_summary}", "",
             "Enzyme classes (each characterized binding its native substrate S):"]
    for i, c in enumerate(classes):
        sub = (c.get("substrate") or {}).get("smiles", "?")
        geom = _pocket_geometry_summary(c["pocket"])
        line = f"[{i}] native substrate S: {sub} ; pocket: {_pocket_residue_summary(c['pocket'])}"
        if geom:
            line += f" ; {geom}"
        lines.append(line)
    return "\n".join(lines)


def _valid_transfer(r):
    return (isinstance(r, dict) and isinstance(r.get("index"), int)
            and r.get("feasible") in ("plausible", "unlikely", "uncertain"))


def _transfer_classes(llm, delta_summary, classes):
    for _ in range(_TRANSFER_MAX_ATTEMPTS):
        resp = llm.respond(_TRANSFER_SYSTEM,
                           [{"role": "user", "content": _transfer_prompt(delta_summary, classes)}],
                           [TRANSFER_TOOL], max_tokens=min(1500 * len(classes) + 2048, 16000),
                           tool_choice=TRANSFER_TOOL["name"])
        calls = [b for b in resp["content"] if b.get("type") == "tool_use"]
        if calls:
            raw = (calls[0].get("input") or {}).get("results")
            valid = {r["index"]: r for r in raw if _valid_transfer(r)} if isinstance(raw, list) else {}
            if valid:
                return valid
    raise ValueError(f"transfer reasoning returned no usable call after {_TRANSFER_MAX_ATTEMPTS} attempts")


def _signals_for(substrate_smiles, analog_smiles, target_smiles):
    """Deterministic reaction-compatibility signals for one (substrate, analog, target) — RDKit only,
    NO network/LLM. Returns (signal_verdict, signals); 'uncertain' when the signals can't be computed."""
    try:
        sA = reaction_centre_overlap(substrate_smiles, analog_smiles, target_smiles)["overlap"]
        sB = delta_direction_peak(substrate_smiles, analog_smiles, target_smiles)["peak"]
        sC = heteroatom_swap(analog_smiles, target_smiles)
    except Exception:
        sA = sB = sC = None
    signals = {"reaction_centre_overlap": sA, "delta_direction_peak": sB, "heteroatom_swap": sC}
    # The free signals can reliably CATCH an incompatibility (a red flag), but they cannot CONFIRM
    # compatibility — too many incompatibilities a positional check misses (e.g. a heteroatom change
    # away from the reaction centre). So the gate only ever DEMOTES to 'incompatible' or stays
    # 'uncertain' ('possible — needs confirmation'); a strong 'compatible' requires a model opinion.
    signal_verdict = "uncertain" if sA is None else ("incompatible" if (sA or sB or sC) else "uncertain")
    return signal_verdict, signals


def _compat_for_class(substrate_smiles, analog_smiles, target_smiles, *, compat, llm):
    """Deterministic signals + LLM reaction-compat verdict for ONE class, fully isolated. A failed
    LLM call (truncation / no-usable-call / network) falls back to the free deterministic signals
    for THIS class only — marked with reasoning_error so the failure stays visible and is never
    mistaken for a real model verdict — rather than sinking every other class's reasoning."""
    signal_verdict, signals = _signals_for(substrate_smiles, analog_smiles, target_smiles)
    try:
        verdict = compat(llm, substrate_smiles, analog_smiles, target_smiles)
    except Exception as e:
        if signal_verdict == "uncertain":   # signals also unavailable -> stay honest, do not guess
            verdict = {"compatible": "uncertain", "confidence": "low",
                       "rationale": f"compatibility check unavailable ({type(e).__name__}); "
                                    "deterministic signals also failed.",
                       "reasoning_error": str(e)[:200]}
        else:
            verdict = {"compatible": signal_verdict, "confidence": "low",
                       "rationale": f"LLM compatibility check unavailable ({type(e).__name__}); "
                                    "deterministic signals only.",
                       "reasoning_error": str(e)[:200]}
    llm_v = verdict.get("compatible")
    disagrees = (
        not verdict.get("reasoning_error")
        and signal_verdict in ("compatible", "incompatible")
        and llm_v in ("compatible", "incompatible", "uncertain")
        and llm_v != signal_verdict
    )
    return {**verdict, "signals": signals, "signal_verdict": signal_verdict, "disagrees": disagrees}


def _signal_demotion_note(signals):
    """Deterministic, human-readable reason the signals gate demoted a class (the LLM does not
    drive this — its verdict is advisory)."""
    reasons = []
    if signals.get("reaction_centre_overlap"):
        reasons.append("the target's difference lies on the part of the molecule the reaction acts on")
    if signals.get("delta_direction_peak"):
        reasons.append("substrate→analog and analog→target both add mass (size-direction conflict)")
    if signals.get("heteroatom_swap"):
        reasons.append("the target swaps a heteroatom for a different element — a transmutation the "
                       "enzyme's fixed reaction cannot perform")
    why = "; ".join(reasons) or "the deterministic reaction-compatibility signals fired"
    return f"reaction-incompatible (deterministic): {why}"


def gate_route(route, target_smiles, index):
    """Fast, deterministic reaction-compatibility gate for ALL of a route's candidate EC classes —
    local index + RDKit only, NO pockets, LLM, or network. Returns per-EC entries
    {ec, protein_name, reaction_equation, substrate_smiles, signal_verdict, signals, note} (plain
    JSON-able dicts) so the UI can show the gate conclusion — same expander/popover layout as the
    reasoned card, including the drawn core reaction — at FETCH time; the LLM advisory + pocket
    reasoning stay in the (slow) reason job. Runs on raw (unserialized) candidates, pre-serialize."""
    out = []
    for g in group_candidates_by_ec(route.get("candidates") or []):
        rep = g["representative"]
        rep_cand = next((m for m in g["members"] if m["accession"].value == rep), g["members"][0])
        match = _match_for_class(route, {"representative": rep})
        sub = resolve_native_substrate(match, route["analog_smiles"], index) if match else None
        base = {"ec": g["ec"] if g["ec"] != "(no EC)" else None,
                "protein_name": rep_cand.get("protein_name"),
                "reaction_equation": rep_cand.get("reaction_equation"),
                "substrate_smiles": sub["smiles"] if sub else None}
        if not sub:
            out.append({**base, "signal_verdict": "uncertain", "signals": {}, "note": None})
            continue
        sv, signals = _signals_for(sub["smiles"], route["analog_smiles"], target_smiles)
        out.append({**base, "signal_verdict": sv, "signals": signals,
                    "note": _signal_demotion_note(signals) if sv == "incompatible" else None})
    return out


def transfer_feasibility(survivors, target_smiles, *, llm, client=None, resolver=None, index=None,
                          compat_resolver=None, on_progress=None):
    """Stage 2 — resolve a representative pocket per class for SURVIVORS ONLY, resolve each
    class's native SUBSTRATE from its producing Rhea reaction, run a reaction-compatibility check
    (does the SAME reaction, on a modified substrate, plausibly reach the target?) per class, then
    reason in substrate space (would the pocket accept S + delta) for compatible/uncertain classes
    only. Confidence capped 'low' when a class has no pocket (tier 'none'); a class whose native
    substrate can't be resolved to a concrete structure is skipped with an honest note (no guessed
    verdict); a class whose reaction is judged incompatible is demoted with a structural note and
    never reaches the pocket LLM. `target_smiles` frames both the compat check and the delta."""
    resolve = resolver or resolve_representative_pockets
    compat = compat_resolver or reaction_compatibility
    if index is None:
        index = load_index() or {}
    for r in survivors:
        try:
            _reason_one_survivor(r, target_smiles, llm=llm, client=client, index=index,
                                 resolve=resolve, compat=compat)
        except Exception as e:
            # Last-resort per-survivor guard: pocket/substrate resolution or an unforeseen error
            # must not sink the other survivors (or the whole molecule). Record it, keep going.
            r.setdefault("classes", [])
            r["transfer_error"] = f"{type(e).__name__}: {str(e)[:200]}"
        if on_progress:
            on_progress()   # stream: this analogue is reasoned — let the UI show it now
    return survivors


def _reason_one_survivor(r, target_smiles, *, llm, client, index, resolve, compat):
    classes = resolve(r.get("candidates_for_transfer", r["candidates"]), client=client)
    for c in classes:
        match = _match_for_class(r, c)
        c["substrate"] = resolve_native_substrate(match, r["analog_smiles"], index) if match else None
    # --- geometry pass (per class, lazy: only classes with a grounded pocket + structure) ---
    # NB: pk.structure's provenance url is the AlphaFold ENTRY PAGE (human-viewable), not a
    # downloadable structure file — so re-resolve the prediction by accession to get the PDB
    # url. We use the PDB (not the CIF) because fpocket names its per-pocket atom files by the
    # input extension and the lining parser reads fixed-column PDB.
    for c in classes:
        pk = c.get("pocket")
        if pk is not None and getattr(pk, "residues", None) and getattr(pk, "structure", None):
            try:
                pred = fetch_prediction(pk.accession, client=client)
                pdb_url = pred.get("pdb_url") if not pred.get("error") else None
                if pdb_url:
                    pdb_text = fetch_structure(pdb_url, client=client)
                    c["pocket"] = resolve_pocket_geometry(pk, pdb_text)
            except Exception:
                pass   # geometry is best-effort; a fetch/fpocket failure must not sink the fit
    # --- reaction-compatibility pass (per class, one LLM call each; each call isolated) ---
    for c in classes:
        sub = c.get("substrate")
        if not sub:
            continue   # invariant: substrate-unresolvable => no reaction_compat => falls to the honest-note elif below
        c["reaction_compat"] = _compat_for_class(sub["smiles"], r["analog_smiles"], target_smiles, compat=compat, llm=llm)
    reasoned = [c for c in classes if c.get("substrate")
                and (c.get("reaction_compat") or {}).get("signal_verdict") != "incompatible"]
    stamp = {"backend": llm.backend, "model": llm.model, "at": now_iso()}
    # Lead the delta with an EXPLICIT, directional net-atom-change so the model cannot invert the
    # sign: structural_delta's summary lists both formulae ("target C8 vs analogue C10 ... analogue-
    # only [C,C,O]") and left the model to infer direction — it read "removes 2 C" as "adds 2 C".
    # The new substrate differs from the native substrate S the same way the target differs from the
    # documented product (analogue): away from the reaction centre, so analogue->target carries over.
    delta_dir = net_atom_change(r["analog_smiles"], target_smiles)
    delta_desc = (f"Relative to the native substrate S, the new substrate {delta_dir}. "
                  f"Details: {r['delta'].get('summary', '')}")
    # De-batched: ONE reaction/class per LLM call (a local model reasons better focused on one; token
    # cost is irrelevant locally). Each call is isolated — one class's failure -> its verdict None,
    # never the others'.
    for c in reasoned:
        try:
            verdicts = _transfer_classes(llm, delta_desc, [c])
            v = verdicts.get(0)
        except Exception as e:
            v = None
            r["transfer_error"] = f"{type(e).__name__}: {str(e)[:200]}"
        if v is None:
            c["verdict"] = None
            continue
        sub = c["substrate"]
        confidence, features = v["confidence"], v.get("pocket_features", "")
        if getattr(c.get("pocket"), "tier", None) == "none":
            confidence = "low"
            features = (features + " — structural reasoning unavailable (no pocket resolved).").strip()
        c["verdict"] = TransferVerdict(
            feasible=v["feasible"], confidence=confidence, rationale=v.get("rationale", ""),
            pocket_features=features, substrate_smiles=sub["smiles"],
            substrate=Claim(sub["smiles"], "grounded", sub["provenance"]),
            claim=Claim(v["feasible"], "inferred", None), reasoning=dict(stamp))
        control = _positive_control_one(llm, sub["smiles"], c.get("pocket"))
        c["verdict"] = _apply_positive_control(c["verdict"], control)
    for c in classes:
        rc = c.get("reaction_compat") or {}
        if c.get("substrate") and rc.get("signal_verdict") == "incompatible":
            c["verdict"] = None
            c["note"] = _signal_demotion_note(rc.get("signals") or {})
        elif not c.get("substrate"):
            c["verdict"] = None
            c["note"] = ("substrate-space fit check unavailable "
                         "(native substrate not resolvable to a concrete structure)")
    r["classes"] = classes


def _rehydrate_claim(x):
    """Reconstruct a Claim from its serialized {"value","label","provenance"} form (the survey job
    serializes Claims to dicts via discovery_to_dict before the pocket worker gets the reaction).
    Pass through an actual Claim or None unchanged, so the engine's direct callers still work."""
    if x is None or isinstance(x, Claim):
        return x
    if isinstance(x, dict) and "value" in x and "label" in x:
        prov = x.get("provenance")
        return Claim(x["value"], x["label"], Provenance(**prov) if isinstance(prov, dict) else prov)
    return x


def assess_pocket_fit_one(analog_smiles, target_smiles, reaction, *, llm, client=None, index=None,
                          resolver=None) -> dict:
    """Phase-3: scoped pocket-fit for ONE product-side reaction. Build the reaction's candidates,
    resolve the representative EC-class pocket + measured geometry, resolve the native substrate, and
    reason (transfer verdict + native-substrate positive control) in substrate space. Reuses the same
    helpers as the retired auto pass, scoped to a single reaction. Honest {"ok": False} when no
    candidate/pocket/substrate resolves — never a guessed verdict. THE ONE RULE: ids from the reaction.

    `reaction` may carry Claim-typed fields either as real Claim objects (engine callers) or as
    serialized {"value","label","provenance"} dicts (the production path: discovery_survey_worker
    serializes the reaction via discovery_to_dict before discovery_pocket_fit_worker calls in). Both
    shapes are rehydrated to real Claims here so build_candidates() (which needs .value) works either way."""
    if index is None:
        index = load_index() or {}
    enzymes = [{**e, "accession": _rehydrate_claim(e.get("accession")), "ec": _rehydrate_claim(e.get("ec"))}
               for e in (reaction.get("enzymes") or [])]
    producing = [{"rhea_id": reaction["rhea_id"], "rhea_url": reaction["rhea_url"],
                  "equation": reaction.get("equation"), "ec": _rehydrate_claim(reaction.get("ec")),
                  "enzymes": enzymes, "direction": "produces"}]
    candidates, _ = build_candidates(producing, client=client)
    if not candidates:
        return {"ok": False, "message": "no grounded enzyme resolved for this reaction"}
    classes = (resolver or resolve_representative_pockets)(candidates, client=client)
    cls = next((c for c in classes if getattr(c.get("pocket"), "tier", None) not in (None, "none")), None) or (classes[0] if classes else None)
    if cls is None:
        return {"ok": False, "message": "no pocket resolved for this reaction"}
    sub_smiles = reaction.get("substrate_smiles")
    if not sub_smiles:
        return {"ok": False, "message": "native substrate not resolvable to a concrete structure"}
    # geometry pass (best-effort): re-resolve the PDB by accession and attach fpocket descriptors
    pk = cls.get("pocket")
    if pk is not None and getattr(pk, "residues", None) and getattr(pk, "structure", None):
        try:
            pred = fetch_prediction(pk.accession, client=client)
            pdb_url = pred.get("pdb_url") if not pred.get("error") else None
            if pdb_url:
                cls["pocket"] = resolve_pocket_geometry(pk, fetch_structure(pdb_url, client=client))
        except Exception:
            pass
    delta_dir = net_atom_change(analog_smiles, target_smiles)
    delta_desc = f"Relative to the native substrate S, the new substrate {delta_dir}."
    verdicts = _transfer_classes(llm, delta_desc, [cls])
    v = verdicts.get(0)
    if v is None:
        return {"ok": False, "message": "transfer reasoning returned no usable verdict"}
    confidence, features = v["confidence"], v.get("pocket_features", "")
    if getattr(cls.get("pocket"), "tier", None) == "none":
        confidence = "low"
        features = (features + " — structural reasoning unavailable (no pocket resolved).").strip()
    control = _positive_control_one(llm, sub_smiles, cls.get("pocket"))
    if control is not None and control.get("fits") is False:
        confidence = "low"
        features += " — positive control failed: the native substrate could not be fit, so this fit is not solid."
    geom = getattr(cls.get("pocket"), "geometry", None)
    return {"ok": True, "feasible": v["feasible"], "confidence": confidence,
            "rationale": v.get("rationale", ""), "pocket_features": features,
            "substrate_smiles": sub_smiles, "positive_control": control,
            "geometry": geom.to_dict() if geom is not None and hasattr(geom, "to_dict") else None,
            "members": cls.get("members") or [], "protein_name": cls.get("protein_name"),
            "model": getattr(llm, "model", None)}


_FEASIBLE_RANK = {"plausible": 0, "uncertain": 1, "unlikely": 2}


def _best_feasible_rank(route):
    verdicts = [c.get("verdict") for c in route.get("classes", []) if c.get("verdict")]
    if not verdicts:
        return 3
    return min(_FEASIBLE_RANK.get(v.feasible, 3) for v in verdicts)


def rank_route_reactions(routes, target_name, *, llm):
    """Tier each route's producing reactions via the existing rank_candidates (reused
    unchanged), with the ANALOG as the relevance target. Attaches
    route['reaction_relevance'] = {rhea_id: ReactionRelevance|None} and
    route['relevance_error'] = str|None. No pockets."""
    for r in routes:
        view = {"target": r.get("analog_name") or r["analog_smiles"],
                "smiles": r["analog_smiles"], "candidates": r["candidates"],
                "rhea_matches": r.get("producing", [])}
        try:
            ranked = rank_candidates(view, llm=llm)
        except Exception as e:                       # belt-and-suspenders; rank_candidates fails loud itself
            r["reaction_relevance"], r["relevance_error"] = {}, str(e)
            continue
        r["relevance_error"] = ranked.get("ranking_error")
        r["reaction_relevance"] = {rx["rhea_id"]: rx.get("relevance") for rx in ranked["reactions"]}
    return routes


_RELEVANT_TIERS = ("on_pathway_biosynthesis", "peripheral_modification")


def _demoted_note(rr):
    tier = rr.tier if rr else "unranked"
    return f"reaction is {tier} — not pursued for substrate-fit"


def split_route_by_relevance(route):
    """Partition a route's candidates into relevant (on_pathway/peripheral) vs demoted
    (incidental/unclear/unranked). Relevant -> candidates_for_transfer (pocket-reasoned);
    demoted -> demoted_classes (tier-labelled, no verdict). On relevance_error/no-relevance,
    fall back to today's behaviour: transfer over ALL candidates, nothing demoted."""
    rel = route.get("reaction_relevance") or {}
    if route.get("relevance_error") or not rel:
        route["candidates_for_transfer"] = route["candidates"]
        route["demoted_classes"] = []
        return route

    def is_relevant(c):
        rr = rel.get(c.get("rhea_id"))
        return bool(rr and rr.tier in _RELEVANT_TIERS)

    route["candidates_for_transfer"] = [c for c in route["candidates"] if is_relevant(c)]
    demoted = [c for c in route["candidates"] if not is_relevant(c)]
    classes = []
    for g in group_candidates_by_ec(demoted) if demoted else []:
        rr = rel.get(g["members"][0].get("rhea_id"))
        classes.append({
            "ec": g["ec"], "representative": g["representative"],
            "members": [{"accession": m["accession"].value, "protein_name": m.get("protein_name"),
                         "reviewed": bool(m.get("reviewed"))} for m in g["members"]],
            "relevance": rr, "verdict": None, "note": _demoted_note(rr)})
    route["demoted_classes"] = classes
    return route


def classify_and_reason(routes, substrate_only, grid, target_smiles, *, llm, client=None, index=None,
                        on_progress=None) -> dict:
    """Deterministic role classification (NO triage LLM) of ALL auto analogs into two buckets:
      - product_homologue (Route A): a product-sibling (shares scaffold + documented product)
        WITH a producing reaction -> relevance ranking + substrate-space transfer reasoning.
      - substrate_homologue (Route B, DEFERRED): substrate-eligible; flagged, not processed.
    A product-sibling that is also substrate-eligible is a product_homologue tagged
    route_b_eligible. Analogs that are neither join the grid (drop-nothing)."""
    auto = list(routes) + list(substrate_only)
    for r in auto:
        r["role"] = classify_analog_role(r["delta"], appears_as_product=r.get("appears_as_product", False),
                                          appears_as_substrate=r.get("appears_as_substrate", False))
    product_homologue = [r for r in auto if r["role"]["is_product_sibling"] and r.get("producing")]
    for r in product_homologue:
        r["route_b_eligible"] = r["role"]["is_substrate_eligible"]
    claimed = {id(r) for r in product_homologue}
    substrate_homologue = [r for r in auto if id(r) not in claimed and r["role"]["is_substrate_eligible"]]
    other = [r for r in auto if id(r) not in claimed and not r["role"]["is_substrate_eligible"]]
    def _snapshot(rel_err=None):
        return {"product_homologue": product_homologue, "substrate_homologue": substrate_homologue,
                "grid": list(grid) + other, "relevance_error": rel_err}
    # Route A engine: relevance ranking (fast) then substrate-space pocket transfer (slow, per-reaction).
    product_homologue = rank_route_reactions(product_homologue, target_smiles, llm=llm)
    for r in product_homologue:
        split_route_by_relevance(r)
    if on_progress:
        on_progress(_snapshot())   # relevance done + gate previews visible, BEFORE the slow reasoning
    product_homologue = transfer_feasibility(
        product_homologue, target_smiles, llm=llm, client=client, index=index,
        on_progress=(lambda: on_progress(_snapshot())) if on_progress else None)
    product_homologue.sort(key=lambda r: (_best_feasible_rank(r), -r["core_fraction"]))
    relevance_error = next((r.get("relevance_error") for r in product_homologue if r.get("relevance_error")), None)
    return _snapshot(relevance_error)


def run_discovery(target_smiles, *, llm=None, client=None, max_analogues=None, tau=0.5) -> dict:
    """Compose FETCH -> deterministic role routing -> substrate-space transfer (Route A only).
    Fails loud into reasoning_error, dropping no analog. Non-UI/CLI/back-compat convenience."""
    index = load_index() or {}
    fetched = discover_routes(target_smiles, client=client, max_analogues=max_analogues, tau=tau, index=index)
    if "error" in fetched:
        return fetched
    base = {"target": target_smiles, "refused": fetched["refused"], "message": fetched["message"]}
    empty = {"product_homologue": [], "substrate_homologue": []}
    if fetched["refused"]:
        return {**base, **empty, "grid": fetched["grid"], "reasoning_error": None, "relevance_error": None}
    llm = llm or make_llm()
    try:
        r = classify_and_reason(fetched["routes"], fetched["substrate_only"], fetched["grid"],
                                target_smiles, llm=llm, client=client, index=index)
        return {**base, **r, "reasoning_error": None}
    except Exception as e:
        grid = list(fetched["grid"]) + list(fetched["routes"]) + list(fetched["substrate_only"])
        return {**base, **empty, "grid": grid, "reasoning_error": str(e), "relevance_error": None}
