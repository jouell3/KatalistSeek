"""Novel-molecule discovery: when a target isn't grounded in Rhea, bridge to the closest
grounded structural analog, run the producing-reaction spine ON THE ANALOG for grounded
surrogate enzymes, then reason (cheap chemistry triage -> structural pocket transfer, for
true candidates only) about non-native substrate acceptance. Outputs cited, confidence-graded
HYPOTHESES. THE ONE RULE: identifiers come only from live analog lookups; verdicts are inferred."""
from __future__ import annotations
from dataclasses import dataclass
from ..clients.coconut import similar_molecules
from ..clients.rhea import chebi_variants, rhea_reactions_for_chebis
from ..chem import structural_delta, oligomer_verdict, tanimoto
from ..clients.rhea_index import load_index, resolve_local, smiles_for_chebi
from ..core.modes import build_candidates
from ..core.pocket import resolve_representative_pockets, group_candidates_by_ec
from ..core.relevance import rank_candidates
from ..model import make_llm, CLASSIFY_TOOL, TRANSFER_TOOL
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
    refused = not routes and not substrate_only and not grid
    msg = _REFUSAL.format(tau=tau) if refused else (
        f"{len(routes)} auto route(s); {len(substrate_only)} substrate-only; {len(grid)} in grid.")
    return {"target": target_smiles, "routes": routes, "substrate_only": substrate_only,
            "grid": grid, "refused": refused, "message": msg}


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


_TRANSFER_SYSTEM = (
    "You are an enzymology-aware structural biologist. Each enzyme class is characterized binding its "
    "NATIVE SUBSTRATE S (the reactant of its documented reaction). Judge whether the same pocket could "
    "also accept a NEW substrate that differs from S by the given delta (the new substrate is en route to "
    "the target product). Reason ONLY from the pocket residues and the structural change; assume the delta "
    "sits away from the reaction center unless the residues indicate otherwise. Assign feasible "
    "(plausible|unlikely|uncertain) and confidence (high|medium|low), and ALWAYS give a rationale and the "
    "pocket_features that drive the call — even when unlikely or uncertain. Do NOT name any enzyme, EC, "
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


def _pocket_residue_summary(pocket):
    """Compact, identifier-free description of a serialized-or-object pocket for the prompt."""
    tier = getattr(pocket, "tier", None) if pocket is not None else None
    residues = getattr(pocket, "residues", None) or []
    parts = [f"tier={tier}"]
    for r in residues[:12]:
        aa = getattr(r, "amino_acid", "?"); pos = getattr(r, "position", "?"); role = getattr(r, "role", "?")
        parts.append(f"{aa}{pos}:{role}")
    return "; ".join(parts)


def _transfer_prompt(delta_summary, classes):
    lines = [f"Delta (native substrate S → new substrate): {delta_summary}", "",
             "Enzyme classes (each characterized binding its native substrate S):"]
    for i, c in enumerate(classes):
        sub = (c.get("substrate") or {}).get("smiles", "?")
        lines.append(f"[{i}] native substrate S: {sub} ; pocket: {_pocket_residue_summary(c['pocket'])}")
    return "\n".join(lines)


def _valid_transfer(r):
    return (isinstance(r, dict) and isinstance(r.get("index"), int)
            and r.get("feasible") in ("plausible", "unlikely", "uncertain"))


def _transfer_classes(llm, delta_summary, classes):
    for _ in range(_TRANSFER_MAX_ATTEMPTS):
        resp = llm.respond(_TRANSFER_SYSTEM,
                           [{"role": "user", "content": _transfer_prompt(delta_summary, classes)}],
                           [TRANSFER_TOOL], max_tokens=min(200 * len(classes) + 1024, 4000))
        calls = [b for b in resp["content"] if b.get("type") == "tool_use"]
        if calls:
            raw = (calls[0].get("input") or {}).get("results")
            valid = {r["index"]: r for r in raw if _valid_transfer(r)} if isinstance(raw, list) else {}
            if valid:
                return valid
    raise ValueError(f"transfer reasoning returned no usable call after {_TRANSFER_MAX_ATTEMPTS} attempts")


def transfer_feasibility(survivors, target_smiles, *, llm, client=None, resolver=None, index=None):
    """Stage 2 — resolve a representative pocket per class for SURVIVORS ONLY, resolve each
    class's native SUBSTRATE from its producing Rhea reaction, then reason in substrate space
    (would the pocket accept S + delta). Confidence capped 'low' when a class has no pocket
    (tier 'none'); a class whose native substrate can't be resolved to a concrete structure is
    skipped with an honest note (no guessed verdict). `target_smiles` is retained for call-site
    stability — the substrate + delta now carry the framing."""
    resolve = resolver or resolve_representative_pockets
    if index is None:
        index = load_index() or {}
    for r in survivors:
        classes = resolve(r.get("candidates_for_transfer", r["candidates"]), client=client)
        for c in classes:
            match = _match_for_class(r, c)
            c["substrate"] = resolve_native_substrate(match, r["analog_smiles"], index) if match else None
        reasoned = [c for c in classes if c.get("substrate")]
        stamp = {"backend": llm.backend, "model": llm.model, "at": now_iso()}
        verdicts = _transfer_classes(llm, r["delta"].get("summary", ""), reasoned) if reasoned else {}
        for i, c in enumerate(reasoned):
            v = verdicts.get(i)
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
        for c in classes:
            if not c.get("substrate"):
                c["verdict"] = None
                c["note"] = ("substrate-space fit check unavailable "
                             "(native substrate not resolvable to a concrete structure)")
        r["classes"] = classes
    return survivors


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


def classify_and_reason(routes, substrate_only, grid, target_smiles, *, llm, client=None, index=None) -> dict:
    """Chemistry-triage ALL auto analogs (producing routes + no-producer asides), then sort
    into three processed buckets and route the unjudged ones back to the grid:
      - survivors        (bucket 1): chemistry possible AND a producing Rhea reaction -> enzymes;
                                     these get relevance ranking + structural transfer reasoning.
      - possible_no_rhea (bucket 2): chemistry possible but NO producing reaction (no enzyme found).
      - implausible      (bucket 3): chemistry judged not a viable one-step (either group).
      - unjudged                 -> appended to `grid` (the LLM gave no verdict; retry via Run).
    An analog is 'judged' iff triage set its transformation (LLM omitted ones stay None ->
    unjudged, rather than being silently mislabelled impossible)."""
    auto = list(routes) + list(substrate_only)
    triaged = triage_routes(auto, target_smiles, llm=llm)   # annotates transformation + survivor
    judged = lambda r: r.get("transformation") is not None
    survivors        = [r for r in triaged if judged(r) and r.get("survivor") and r.get("producing")]
    possible_no_rhea = [r for r in triaged if judged(r) and r.get("survivor") and not r.get("producing")]
    implausible      = [r for r in triaged if judged(r) and not r.get("survivor")]
    unjudged         = [r for r in triaged if not judged(r)]
    # Enzyme-fit reasoning applies only to bucket 1 — the others have no producing reaction/enzyme.
    survivors = rank_route_reactions(survivors, target_smiles, llm=llm)
    for r in survivors:
        split_route_by_relevance(r)
    survivors = transfer_feasibility(survivors, target_smiles, llm=llm, client=client, index=index)
    survivors.sort(key=lambda r: (_best_feasible_rank(r), -r["core_fraction"]))
    relevance_error = next((r.get("relevance_error") for r in survivors if r.get("relevance_error")), None)
    return {"survivors": survivors, "possible_no_rhea": possible_no_rhea, "implausible": implausible,
            "grid": list(grid) + unjudged, "relevance_error": relevance_error}


def run_discovery(target_smiles, *, llm=None, client=None, max_analogues=None, tau=0.5) -> dict:
    """Compose FETCH -> triage-into-3-buckets -> structural transfer (bucket 1 only). Fails
    loud into reasoning_error, dropping no analog (a failed reason pass sends everything to
    the grid). Non-UI/CLI/back-compat convenience."""
    index = load_index() or {}
    fetched = discover_routes(target_smiles, client=client, max_analogues=max_analogues, tau=tau, index=index)
    if "error" in fetched:
        return fetched
    base = {"target": target_smiles, "refused": fetched["refused"], "message": fetched["message"]}
    empty = {"survivors": [], "possible_no_rhea": [], "implausible": []}
    if fetched["refused"]:
        return {**base, **empty, "grid": fetched["grid"], "reasoning_error": None, "relevance_error": None}
    llm = llm or make_llm()
    try:
        r = classify_and_reason(fetched["routes"], fetched["substrate_only"], fetched["grid"],
                                target_smiles, llm=llm, client=client, index=index)
        return {**base, **r, "reasoning_error": None}
    except Exception as e:
        # Degraded: no verdicts -> every auto analog joins the grid (unjudged), nothing dropped.
        grid = list(fetched["grid"]) + list(fetched["routes"]) + list(fetched["substrate_only"])
        return {**base, **empty, "grid": grid, "reasoning_error": str(e), "relevance_error": None}
