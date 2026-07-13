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
        if smi:
            out.append({"chebi": c, "smiles": smi})
    return out


def _first_reaction(acc: str) -> dict | None:
    for r in uniprot.catalytic_reactions(acc):
        if r.get("rhea_id"):
            return r
    return None


def candidate_substrates(seed_acc: str, hits, *, index, client=None, max_analogues: int = 25) -> dict:
    """Enzyme -> native substrate -> COCONUT analogues -> Rhea cross-check. Substrate side only;
    fallback walks the BLAST hits (their substrate side too). Grounded-first ranking."""
    result = {"native": [], "source": None, "rhea_id": None, "analogues": [], "err": None}
    try:
        rxn, source = _first_reaction(seed_acc), "seed"
        if not rxn:                                         # fallback: first homologue with a reaction
            for h in hits:
                acc = h["accession"]["value"] if isinstance(h["accession"], dict) else h["accession"].value
                if acc == seed_acc:
                    continue
                rxn = _first_reaction(acc)
                if rxn:
                    source = f"homologue:{acc}"
                    break
        if not rxn:
            return result                                   # honest: no reaction anywhere
        result["source"], result["rhea_id"] = source, rxn["rhea_id"]
        natives = native_substrate_smiles(rxn["rhea_id"], client=client)
        result["native"] = natives
        analogues = []
        for nat in natives:
            sim = coconut.similar_molecules(nat["smiles"], max_analogues=max_analogues, client=client)
            for a in sim.get("analogues", []):
                res = rhea_index.resolve_local(a["smiles"], index) if index else {"chebi_ids": [], "grounded": False}
                grounded = bool(res.get("grounded"))
                rxns = []
                if grounded and res.get("chebi_ids"):
                    try:
                        by = rhea.rhea_reactions_for_chebis(res["chebi_ids"], client=client)
                        rxns = sorted({r.get("rhea_id") for v in by.values() for r in v if r.get("rhea_id")})
                    except Exception:
                        rxns = []
                analogues.append({
                    "name": a.get("name") or a["analogue"].value, "smiles": a["smiles"],
                    "coconut_url": (a["analogue"].provenance or {}).get("url") if hasattr(a["analogue"], "provenance") else None,
                    "delta": _delta(nat["smiles"], a["smiles"]), "organisms": a.get("organisms") or [],
                    "rhea_grounded": grounded, "rhea_reactions": rxns, "native_smiles": nat["smiles"]})
        # grounded-first, then by shared-core fraction (mirror Mode 1's core_fraction sim)
        analogues.sort(key=lambda x: (not x["rhea_grounded"], -(x["delta"].get("core_fraction") or 0.0)))
        result["analogues"] = analogues
        return result
    except Exception as e:
        result["err"] = str(e)
        return result
