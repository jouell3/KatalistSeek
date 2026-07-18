"""Pathway engine: from a seed enzyme or molecule, build the bag of documented reactions for
its pathway and hand it to core.pathway.order_pathway. Two sources feed the SAME ordering, so
the output contract is uniform regardless of which one grounded a given result:

  * Plan A -- Reactome (``_try_reactome``): the seed's Reactome pathway mapping ->
    ``clients.reactome.ordered_reactions`` -- Reactome's own curated event ordering, already a
    ``Reaction`` bag in the shared shape. Preferred because it is cleaner-curated and (per the
    live Task-8 comparison) covers pathway segments the Rhea walk cannot connect on its own.
  * Fallback -- Rhea (the rest of this module, unchanged from Task 3/3b): the seed's UniProt
    PATHWAY-comment members -> each member's own catalytic-activity comments -> Rhea ChEBI
    lookups, assembled into the same ``Reaction`` bag by hand.

Either bag goes through ``core.pathway.order_pathway`` -- same backbone/cofactor filtering,
``link`` labelling, and step contract -- so ``source`` is the only thing that tells the two
apart. THE ONE RULE: nothing here is invented, and a step with no grounded chain is reported
as an honest error, never bridged. A Reactome miss (no mapping, no reactions, or a transport
failure) falls through to Rhea silently; a Rhea failure after a Reactome miss is the honest
``error`` of record."""
from __future__ import annotations

from ..clients import chebi, reactome, rhea, rhea_index, uniprot
from .modes import run_mode1
from .pathway import order_pathway

_ENTRY_URL = "https://www.uniprot.org/uniprotkb/{acc}/entry"


def _rhea_idx() -> dict | None:
    """The local Rhea/ChEBI index for ChEBI -> SMILES. Self-heal: build it once if the
    on-disk cache is missing (fresh checkout). Falls back to None on build failure -- callers
    then rely on the live ChEBI fallback for SMILES."""
    idx = rhea_index.load_index()
    if idx is None:
        try:
            idx = rhea_index.build_index()
        except Exception:
            idx = None
    return idx


def _participant(chebi_id: str, index: dict | None) -> dict:
    """{"chebi", "name", "smiles"} for one ChEBI id -- the Reaction-participant shape
    core.pathway consumes. SMILES: the local Rhea bulk index first (fast, offline), the live
    ChEBI OLS4 lookup as fallback. Name: ChEBI's own live label. Never fabricated -- a
    ChEBI id with no resolvable SMILES/name keeps that field None/the id itself."""
    smiles = rhea_index.smiles_for_chebi(chebi_id, index) if index else None
    if not smiles:
        try:
            smiles = chebi.chebi_smiles(chebi_id)
        except Exception:
            smiles = None
    try:
        name = chebi.chebi_name(chebi_id)
    except Exception:
        name = None
    return {"chebi": chebi_id, "name": name or chebi_id, "smiles": smiles}


def _member_label(member: dict) -> str | None:
    return member.get("protein_name") or member.get("gene")


def _concrete_smiles(chebi_id: str, index: dict | None) -> str | None:
    """SMILES for a ChEBI id, or None when unresolvable OR when it is a generic ChEBI CLASS
    (a wildcard '*' SMILES, e.g. the "a chalcone" placeholder) -- never treat a class as a
    concrete backbone participant."""
    smi = rhea_index.smiles_for_chebi(chebi_id, index) if index else None
    if not smi:
        try:
            smi = chebi.chebi_smiles(chebi_id)
        except Exception:
            smi = None
    return smi if (smi and "*" not in smi) else None


def _ec_bridge_rhea_id(ec: str, index: dict | None, cache: dict[str, str | None]) -> str | None:
    """When an enzyme's OWN catalytic-activity comment carries no Rhea xref (a generic
    ChEBI-class equation like chalcone isomerase's "a chalcone = a flavanone"), fall back to
    its EC number -> the first Rhea reaction annotated with that EC whose substrate AND
    product sides are BOTH concrete (non-wildcard) structures. Mirrors the existing
    core/mode2_discovery.py EC-bridge convention (same THE ONE RULE grounding: a live/local
    Rhea lookup, never invented). Cached per-EC since paralogs share an EC."""
    if ec in cache:
        return cache[ec]
    result = None
    for rid in rhea.reactions_for_ec(ec):
        left, right = rhea.reaction_chebis(rid)
        if left and right and all(_concrete_smiles(c, index) for c in left + right):
            result = rid
            break
    cache[ec] = result
    return result


def _collect_reaction_bag(members: list[dict]) -> tuple[list[dict], list[str]]:
    """For each pathway member, pull its own annotated reactions (UniProt catalytic-activity
    comments) and resolve each Rhea id's substrate/product ChEBIs into a Reaction. A comment
    with no Rhea xref (a generic ChEBI-class equation) is bridged via its EC number to a
    concrete Rhea reaction (see ``_ec_bridge_rhea_id``) rather than dropped. Reactions sharing
    a Rhea id (multiple enzymes catalysing the same documented step) are merged into ONE bag
    entry with all their enzymes -- so order_pathway sees one edge per reaction, not one per
    enzyme. Per-member/per-reaction failures are recorded and skipped, never raised."""
    index = _rhea_idx()
    by_rhea: dict[str, dict] = {}
    errors: list[str] = []
    participant_cache: dict[str, dict] = {}
    ec_bridge_cache: dict[str, str | None] = {}

    def _get_participant(cid: str) -> dict:
        if cid not in participant_cache:
            participant_cache[cid] = _participant(cid, index)
        return participant_cache[cid]

    for member in members:
        acc = member.get("accession")
        if not acc:
            continue
        try:
            rxns = uniprot.catalytic_reactions(acc)
        except Exception as e:
            errors.append(f"{acc}: catalytic_reactions failed ({type(e).__name__}: {e})")
            continue
        for r in rxns:
            rhea_id = r.get("rhea_id")
            if not rhea_id:
                ec = r.get("ec")
                if not ec:
                    continue
                try:
                    rhea_id = _ec_bridge_rhea_id(ec, index, ec_bridge_cache)
                except Exception as e:
                    errors.append(f"{acc}: EC-bridge for {ec} failed ({type(e).__name__}: {e})")
                    continue
                if not rhea_id:
                    continue   # no concrete Rhea reaction for this EC either -- honestly skip
            entry = by_rhea.get(rhea_id)
            if entry is None:
                try:
                    left, right = rhea.reaction_chebis(rhea_id)
                except Exception as e:
                    errors.append(f"{rhea_id}: reaction_chebis failed ({type(e).__name__}: {e})")
                    continue
                if not left or not right:
                    continue   # no grounded ChEBI on one side -- cannot place this reaction
                entry = {"rhea_id": rhea_id, "enzymes": [],
                         "substrates": [_get_participant(c) for c in left],
                         "products": [_get_participant(c) for c in right]}
                by_rhea[rhea_id] = entry
            if not any(e["accession"] == acc for e in entry["enzymes"]):
                entry["enzymes"].append({"accession": acc, "name": _member_label(member),
                                         "ec": member.get("ec") or r.get("ec")})
    return list(by_rhea.values()), errors


def _normalize_enzyme(e: dict) -> dict:
    acc = e.get("accession")
    return {"accession": acc, "name": e.get("name"), "ec": e.get("ec"),
            "url": _ENTRY_URL.format(acc=acc) if acc else None}


def _normalize_step(step: dict) -> dict:
    return {"substrate": step.get("substrate"), "product": step.get("product"),
            "enzymes": [_normalize_enzyme(e) for e in step.get("enzymes") or []],
            "rhea_id": step.get("rhea_id"), "link": step.get("link", "exact")}


def _acc_value(cand: dict):
    acc = cand.get("accession")
    return getattr(acc, "value", acc)


def _seed_from_molecule(name: str | None, smiles: str | None) -> str | None:
    """Molecule seed -> Mode-1 -> the first grounded candidate that itself carries a
    documented pathway annotation. Never invents a seed: a molecule whose producing enzymes
    all lack a pathway annotation yields None (an honest error upstream)."""
    result = run_mode1(name or "", smiles=smiles, label=name)
    for cand in result.get("candidates") or []:
        acc = _acc_value(cand)
        if not acc:
            continue
        try:
            ann = uniprot.pathway_annotation(acc)
        except Exception:
            continue
        if ann.get("pathways"):
            return acc
    return None


def _pick_reactome_pathway(pathways: list[dict], preferred_name: str | None) -> dict | None:
    """Which Reactome pathway to use when the seed's UniProt accession maps to several
    (e.g. a disease-variant pathway alongside the real metabolic one). Deterministic choice:
    prefer one whose Reactome display name matches (either direction, case-insensitive
    substring) the seed's own UniProt PATHWAY-comment leaf term -- a reasonable signal that
    it's the SAME pathway UniProt already documents for this enzyme, not an unrelated mapping.
    Falls back to the first entry (Reactome's own relevance ordering) when there is no
    UniProt pathway name to match against, or none matches. None only for an empty list."""
    if not pathways:
        return None
    if preferred_name:
        needle = preferred_name.strip().lower()
        if needle:
            for p in pathways:
                name = (p.get("name") or "").strip().lower()
                if name and (needle in name or name in needle):
                    return p
    return pathways[0]


def _try_reactome(seed: str, ann: dict | None) -> dict | None:
    """Plan A: build the pathway from Reactome's curated ordering for this seed accession.
    ``ann`` is the caller's already-fetched ``uniprot.pathway_annotation(seed)`` result (or
    None if that lookup failed) -- reused here only as a HINT (organism/taxon for the species
    filter, the UniProt pathway name for ``_pick_reactome_pathway``), never re-fetched, so a
    seed with no Reactome mapping costs the Rhea fallback exactly one UniProt call, not two.
    Returns the contract-override fields ({"source": "reactome", "pathway", "organism",
    "steps", "branches", "notes", "error": None}) on success, or None to fall through to the
    Rhea path. Never raises -- a missing Reactome mapping, an empty/errored reaction fetch, a
    non-empty reaction bag that order_pathway still reduces to ZERO backbone steps (no clean
    edge among them), or a transport failure on any leg all just mean "no Reactome pathway for
    this seed", the honest signal to try Rhea next."""
    ann = ann or {}
    taxon_id = ann.get("taxon_id")
    organism = ann.get("organism")
    preferred_name = (ann.get("pathways") or [None])[0]

    try:
        pathways = reactome.pathways_for_uniprot(seed, species=taxon_id)
    except Exception:
        return None
    picked = _pick_reactome_pathway(pathways, preferred_name)
    if not picked or not picked.get("stId"):
        return None

    try:
        reactions = reactome.ordered_reactions(picked["stId"])
    except Exception:
        return None
    if not reactions:
        return None

    ordered = order_pathway(reactions)
    if not ordered["steps"]:
        return None
    return {
        "source": "reactome",
        "pathway": picked.get("name"),
        "organism": organism,
        "steps": [_normalize_step(s) for s in ordered["steps"]],
        "branches": [_normalize_step(s) for s in ordered.get("branches") or []],
        "notes": ordered.get("notes") or "",
        "error": None,
    }


def resolve_pathway(seed_accession: str | None = None, name: str | None = None,
                    smiles: str | None = None) -> dict:
    """Enzyme or molecule seed -> the documented-reaction bag for its pathway, ordered into a
    backbone chain. Returns the fixed step contract:
    {"source": "reactome" | "rhea", "pathway", "organism", "seed_accession", "steps": [...],
     "branches": [...], "notes", "error"}. ``source`` is "reactome" when Plan A (the seed's
     Reactome curated ordering) grounds a non-empty backbone chain, else "rhea" (the fallback
     path below, including the default when Reactome has no usable mapping for this seed).
     ``steps`` is the main ordered chain; ``branches`` are
     the same step-shape entries for real edges that fall off the main chain (branch points,
     disconnected pieces, set-aside multi-substrate reactions) so the UI can show side-edges.
     Any failure to ground a step (no seed, no pathway annotation, no taxon, no Rhea-grounded
     reactions) is an honest ``error`` with empty ``steps`` -- nothing invented."""
    contract = {"source": "rhea", "pathway": None, "organism": None,
                "seed_accession": None, "steps": [], "branches": [], "notes": "", "error": None}

    seed = (seed_accession or "").strip() or None
    if not seed:
        if not (name or smiles):
            contract["error"] = "resolve_pathway requires seed_accession, name, or smiles."
            return contract
        seed = _seed_from_molecule(name, smiles)
        if not seed:
            contract["error"] = (
                f"Could not resolve a pathway-annotated enzyme candidate for "
                f"'{name or smiles}' -- nothing invented.")
            return contract
    contract["seed_accession"] = seed

    try:
        ann = uniprot.pathway_annotation(seed)
        ann_error = None
    except Exception as e:
        ann = None
        ann_error = f"Pathway annotation lookup failed for {seed}: {type(e).__name__}: {e}"

    reactome_result = _try_reactome(seed, ann)
    if reactome_result is not None:
        contract.update(reactome_result)
        return contract

    if ann is None:
        contract["error"] = ann_error
        return contract
    if not ann.get("pathways"):
        contract["error"] = f"No documented pathway annotation for {seed} -- nothing invented."
        return contract
    pathway = ann["pathways"][0]
    contract["pathway"] = pathway
    contract["organism"] = ann.get("organism")

    if not ann.get("taxon_id"):
        contract["error"] = f"No organism/taxon recorded for {seed} -- cannot resolve pathway members."
        return contract

    try:
        members = uniprot.enzymes_in_pathway(pathway, ann["taxon_id"])
    except Exception as e:
        contract["error"] = f"Pathway member lookup failed for '{pathway}': {type(e).__name__}: {e}"
        return contract
    if not any(m.get("accession") == seed for m in members):
        # The seed itself is always a member of its own documented pathway even if the
        # co-annotation search didn't return it (e.g. a narrower reviewed-only query) --
        # never drop the enzyme we just grounded the pathway from.
        members = [{"accession": seed, "protein_name": None, "ec": None, "gene": None}] + list(members)

    bag, errors = _collect_reaction_bag(members)
    if not bag:
        note = f"No Rhea-grounded reactions found for pathway '{pathway}' members."
        if errors:
            note += " Errors: " + "; ".join(errors)
        contract["error"] = note
        return contract

    ordered = order_pathway(bag)
    contract["steps"] = [_normalize_step(s) for s in ordered["steps"]]
    contract["branches"] = [_normalize_step(s) for s in ordered.get("branches") or []]
    notes = ordered.get("notes") or ""
    if errors:
        notes = (notes + " " if notes else "") + "Some members failed retrieval: " + "; ".join(errors)
    contract["notes"] = notes
    return contract
