"""Mode 2 discovery (Step 1): from an enzyme's native substrate, propose structurally-similar
COCONUT naturals as candidate promiscuous substrates, each cross-checked against Rhea. Pure
retrieval + RDKit similarity — NO LLM. Every candidate is a live COCONUT record; the list is a
set of HYPOTHESES (structural similarity is not evidence of activity)."""
from __future__ import annotations
from ..clients import rhea, chebi, coconut, rhea_index, uniprot
from ..chem import structural_delta

# Curated currency-metabolite ChEBI ids dropped from the substrate side (domain-general, not an
# enzyme-specific claim). NADP+/NADPH/H+ verified live this session; the rest are common cofactors.
_COFACTOR_CHEBIS = frozenset({
    "CHEBI:15377",  # H2O
    "CHEBI:15378",  # H+
    "CHEBI:15379",  # O2
    "CHEBI:16526",  # CO2
    "CHEBI:57783", "CHEBI:58349",  # NADPH, NADP+
    "CHEBI:57945", "CHEBI:57540",  # NADH, NAD+
    "CHEBI:30616", "CHEBI:456216", "CHEBI:456215",  # ATP, ADP, AMP
    "CHEBI:33019", "CHEBI:43474",  # diphosphate, hydrogenphosphate
    "CHEBI:57287",  # CoA
    "CHEBI:57692", "CHEBI:58307",  # FAD, FADH2
    "CHEBI:28938",  # NH4+
})


def _delta(native_smiles: str, analogue_smiles: str) -> dict:
    try:
        return structural_delta(native_smiles, analogue_smiles)
    except Exception:
        return {"mcs_smarts": "", "core_fraction": 0.0}


def native_substrate_smiles(rhea_id: str, *, client=None) -> list[dict]:
    """Substrate-side organic participants (cofactors dropped) as [{chebi, smiles}]. If dropping
    cofactors empties the side, fall back to the unfiltered side so we never lose the substrate."""
    chebis = rhea.substrate_side_chebis(rhea_id, client=client)
    organic = [c for c in chebis if c not in _COFACTOR_CHEBIS] or chebis
    out = []
    for c in organic:
        smi = chebi.chebi_smiles(c, client=client)
        if smi and "*" not in smi:      # concrete only — skip generic ChEBI classes (wildcard SMILES)
            out.append({"chebi": c, "smiles": smi})
    return out


def _try_accession(acc: str, label: str, *, client=None):
    """First CONCRETE substrate for one enzyme: its own Rhea-annotated reactions, then — if its
    comment carries no usable Rhea xref (e.g. chalcone isomerase) — its EC -> Rhea reactions.
    Skips generic ChEBI-class substrates (wildcard SMILES). Returns (label, rhea_id, natives) or None."""
    rxns = uniprot.catalytic_reactions(acc)
    for r in rxns:                                          # 1) own reaction with a Rhea xref
        if r.get("rhea_id"):
            natives = native_substrate_smiles(r["rhea_id"], client=client)
            if natives:
                return label, r["rhea_id"], natives
    seen_ec = []                                            # 2) EC -> Rhea fallback (concrete substrate)
    for r in rxns:
        ec = r.get("ec")
        if not ec or ec in seen_ec:
            continue
        seen_ec.append(ec)
        for rid in rhea.reactions_for_ec(ec, client=client):
            natives = native_substrate_smiles(rid, client=client)
            if natives:
                return f"{label} · EC {ec}", rid, natives
    return None


def enzyme_reaction_drawable(acc: str, *, client=None) -> dict | None:
    """The enzyme's OWN reaction resolved to CONCRETE, drawable SMILES on both sides, for display
    in the dossier. Tries the reaction's own Rhea xref first; if that side is a generic ChEBI class
    (wildcard SMILES, e.g. chalcone isomerase's "a chalcone = a flavanone"), falls back to a concrete
    representative Rhea reaction for its EC. `representative` is True when the drawing comes from the
    EC fallback rather than the enzyme's literal annotation — the caller must label it as such so the
    concrete structure is never misread as THE exact annotation. None when nothing concrete resolves.

    THE ONE RULE holds: every drawn structure is a real grounded Rhea reaction, never invented."""
    acc = (acc or "").strip()
    if not acc:
        return None
    rxns = uniprot.catalytic_reactions(acc, client=client)

    def _drawable(rid):
        left, right = rhea.reaction_chebis(rid, client=client)
        ls, rs = _drawable_smiles(left, client=client), _drawable_smiles(right, client=client)
        return (ls, rs) if (ls and rs) else None

    for r in rxns:                                          # 1) own reaction with a usable Rhea xref
        rid = r.get("rhea_id")
        if rid and (sides := _drawable(rid)):
            return {"rhea_id": rid, "ec": r.get("ec"), "equation": r.get("equation"),
                    "reactant_smiles": sides[0], "product_smiles": sides[1], "representative": False}
    seen_ec = []                                            # 2) EC -> concrete representative reaction
    for r in rxns:
        ec = r.get("ec")
        if not ec or ec in seen_ec:
            continue
        seen_ec.append(ec)
        for rid in rhea.reactions_for_ec(ec, client=client):
            if sides := _drawable(rid):
                return {"rhea_id": rid, "ec": ec, "equation": r.get("equation"),
                        "reactant_smiles": sides[0], "product_smiles": sides[1], "representative": True}
    return None


def _resolve_substrate(seed_acc: str, hits, *, client=None):
    """Find the first (source, rhea_id, [natives]) with a CONCRETE substrate — the seed first
    (own reaction, then its EC -> Rhea), then each homologue the same way."""
    hit = _try_accession(seed_acc, "seed", client=client)
    if hit:
        return hit
    for h in hits:
        acc = h["accession"]["value"] if isinstance(h["accession"], dict) else h["accession"].value
        if acc == seed_acc:
            continue
        hit = _try_accession(acc, f"homologue:{acc}", client=client)
        if hit:
            return hit
    return None, None, []


def _drawable_smiles(chebis, *, client=None) -> list[str]:
    """ChEBI ids -> concrete SMILES for drawing a reaction (cofactors + generic wildcard classes dropped)."""
    out = []
    for c in chebis:
        if c in _COFACTOR_CHEBIS:
            continue
        smi = chebi.chebi_smiles(c, client=client)
        if smi and "*" not in smi:
            out.append(smi)
    return out


_FETCH_CAP = 100   # fetch a wide COCONUT neighborhood so grounded analogues (rare) aren't missed by the display cap


def candidate_substrates(seed_acc: str, hits, *, index, client=None, max_analogues: int = 24) -> dict:
    """Enzyme -> native substrate -> COCONUT analogues -> Rhea cross-check. Substrate side only,
    concrete substrate preferred; fallback walks the BLAST hits. Fetches a WIDE neighborhood and keeps
    ALL grounded analogues + the top `max_analogues` structural-only ones (grounded-first). Each grounded
    analogue carries its Rhea reactions as drawable {rhea_id, equation, reactant_smiles, product_smiles};
    `enzyme_reaction` is the seed enzyme's own reaction (for drawing at the top)."""
    result = {"native": [], "source": None, "rhea_id": None, "enzyme_reaction": None,
              "analogues": [], "err": None}
    try:
        source, rhea_id, natives = _resolve_substrate(seed_acc, hits, client=client)
        if not source:
            return result                                   # honest: no concrete substrate anywhere
        result["source"], result["rhea_id"], result["native"] = source, rhea_id, natives
        e_left, e_right = rhea.reaction_chebis(rhea_id, client=client)
        result["enzyme_reaction"] = {
            "rhea_id": rhea_id,
            "reactant_smiles": _drawable_smiles(e_left, client=client),
            "product_smiles": _drawable_smiles(e_right, client=client)}
        # Pass 1 — fetch wide, split by grounding with the cheap LOCAL resolve (no enrichment yet).
        grounded_raw, ungrounded_raw = [], []
        for nat in natives:
            sim = coconut.similar_molecules(nat["smiles"], max_analogues=_FETCH_CAP, client=client)
            for a in sim.get("analogues", []):
                res = rhea_index.resolve_local(a["smiles"], index) if index else {"chebi_ids": [], "grounded": False}
                (grounded_raw if res.get("grounded") else ungrounded_raw).append((nat, a, res))
        # Keep ALL grounded + the top `max_analogues` structural (COCONUT is most-similar-first).
        analogues = []
        for nat, a, res in grounded_raw + ungrounded_raw[:max_analogues]:
            grounded = bool(res.get("grounded"))
            rxns = []
            if grounded and res.get("chebi_ids"):                # Pass 2 — enrich only what we display
                try:
                    by = rhea.rhea_reactions_for_chebis(res["chebi_ids"], client=client)
                    for m in by.get("matches", []):
                        if not m.get("rhea_id"):
                            continue
                        rxns.append({
                            "rhea_id": m["rhea_id"], "equation": m.get("equation"),
                            "reactant_smiles": _drawable_smiles(sorted(m.get("left_chebis") or []), client=client),
                            "product_smiles": _drawable_smiles(sorted(m.get("right_chebis") or []), client=client),
                            "enzymes": [{"name": e.get("protein_name"),
                                         "accession": getattr(e.get("accession"), "value", None),
                                         "organism": e.get("organism")} for e in (m.get("enzymes") or [])]})
                except Exception:
                    rxns = []
            _prov = getattr(a["analogue"], "provenance", None)
            analogues.append({
                "name": a.get("name") or a["analogue"].value, "smiles": a["smiles"],
                "coconut_url": getattr(_prov, "url", None),
                "delta": _delta(nat["smiles"], a["smiles"]), "organisms": a.get("organisms") or [],
                "rhea_grounded": grounded, "rhea_reactions": rxns, "native_smiles": nat["smiles"]})
        # grounded-first, then by shared-core fraction (mirror Mode 1's core_fraction sim)
        analogues.sort(key=lambda x: (not x["rhea_grounded"], -(x["delta"].get("core_fraction") or 0.0)))
        result["analogues"] = analogues
        return result
    except Exception as e:
        result["err"] = str(e)
        return result
