"""Pure RDKit structural delta between two molecules (target vs analogue).
Grounds the transformation-reasoning input in a computed diff, not raw SMILES.
No identifiers, no network."""
from __future__ import annotations
from collections import Counter
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFMCS, rdMolDescriptors, rdFingerprintGenerator


def _mol(smiles: str, label: str):
    m = Chem.MolFromSmiles((smiles or "").strip())
    if m is None:
        raise ValueError(f"unparseable {label} SMILES: {smiles!r}")
    return m


def _uncovered_heavy_atoms(mol, mcs_query) -> list[str]:
    matched = set(mol.GetSubstructMatch(mcs_query)) if mcs_query is not None else set()
    return sorted(a.GetSymbol() for a in mol.GetAtoms() if a.GetIdx() not in matched)


def structural_delta(smiles_a: str, smiles_b: str) -> dict:
    """a = target, b = analogue. Returns the MCS + the heavy atoms each side keeps
    outside the common core + molecular formulae + a compact human summary."""
    a, b = _mol(smiles_a, "target"), _mol(smiles_b, "analogue")
    res = rdFMCS.FindMCS([a, b], timeout=5, matchValences=False,
                         ringMatchesRingOnly=True, completeRingsOnly=True)
    mcs_query = Chem.MolFromSmarts(res.smartsString) if res.smartsString else None
    fa, fb = rdMolDescriptors.CalcMolFormula(a), rdMolDescriptors.CalcMolFormula(b)
    target_only = _uncovered_heavy_atoms(a, mcs_query)
    analogue_only = _uncovered_heavy_atoms(b, mcs_query)
    heavy = a.GetNumHeavyAtoms()
    core_fraction = (res.numAtoms / heavy) if heavy else 0.0
    summary = (f"target {fa} vs analogue {fb}; shared core {res.numAtoms} atoms; "
               f"target-only heavy atoms {target_only or '[]'}; "
               f"analogue-only heavy atoms {analogue_only or '[]'}")
    return {"mcs_smarts": res.smartsString, "target_only": target_only,
            "analogue_only": analogue_only, "target_formula": fa,
            "analogue_formula": fb, "core_fraction": core_fraction, "summary": summary}


def _heavy(smiles: str):
    m = Chem.MolFromSmiles((smiles or "").strip())
    return m.GetNumHeavyAtoms() if m is not None else None


def delta_direction_peak(substrate_smiles: str, analog_smiles: str, target_smiles: str) -> dict:
    """Soft signal B (deterministic, never raises): is the analogue a size 'peak' relative to
    the enzyme's native substrate S and the target T? d1 = heavy(A) - heavy(S) (enzyme's net
    change), d2 = heavy(A) - heavy(T). peak = both positive => the enzyme builds up to A and the
    target strips it back off => likely reaction-incompatible. Isomerisations/ring-closures have
    d1 ~ 0 and do NOT fire. Structural counts only; no identifiers."""
    hs, ha, ht = _heavy(substrate_smiles), _heavy(analog_smiles), _heavy(target_smiles)
    if hs is None or ha is None or ht is None:
        return {"peak": False, "d1": 0, "d2": 0, "description": "unparseable structure"}
    d1, d2 = ha - hs, ha - ht
    peak = d1 > 0 and d2 > 0
    return {"peak": peak, "d1": d1, "d2": d2,
            "description": (f"analogue has {d1} more heavy atom(s) than the native substrate and "
                            f"{d2} more than the target" if peak else
                            f"d1={d1}, d2={d2} (not a size peak)")}


def net_atom_change(smiles_from: str, smiles_to: str) -> str:
    """Honest net atom-count change (by element) going from one molecule to another — NO MCS,
    so isomerisations read correctly. Returns e.g. 'removes 1 O', 'adds 1 C', 'adds 1 C, removes
    1 O', or 'same molecular formula — a rearrangement (no atoms added or removed)'. Returns
    'structure unparseable' if either SMILES is bad; never raises. Structural only, no identifiers."""
    a = Chem.MolFromSmiles((smiles_from or "").strip())
    b = Chem.MolFromSmiles((smiles_to or "").strip())
    if a is None or b is None:
        return "structure unparseable"
    ca = Counter(at.GetSymbol() for at in a.GetAtoms())
    cb = Counter(at.GetSymbol() for at in b.GetAtoms())
    elems = sorted(set(ca) | set(cb))
    added = [(el, cb[el] - ca[el]) for el in elems if cb[el] - ca[el] > 0]
    removed = [(el, ca[el] - cb[el]) for el in elems if ca[el] - cb[el] > 0]
    if not added and not removed:
        return "same molecular formula — a rearrangement (no atoms added or removed)"
    parts = []
    if added:
        parts.append("adds " + ", ".join(f"{n} {el}" for el, n in added))
    if removed:
        parts.append("removes " + ", ".join(f"{n} {el}" for el, n in removed))
    return "; ".join(parts)


def heteroatom_swap(smiles_from: str, smiles_to: str) -> bool:
    """True if going from one molecule to the other SWAPS a heteroatom for a DIFFERENT heteroatom
    element (one heteroatom element removed AND a different one added) — an element transmutation a
    single fixed enzymatic reaction cannot perform, so a HIGH-PRECISION incompatibility signal. C and
    H are ignored. A mere heteroatom loss or gain that is NOT a swap is deliberately NOT flagged (it
    can be a real promiscuity edge, so we don't over-claim incompatible). False on any parse failure
    (never raises). Structural only, no identifiers."""
    a = Chem.MolFromSmiles((smiles_from or "").strip())
    b = Chem.MolFromSmiles((smiles_to or "").strip())
    if a is None or b is None:
        return False
    ca = Counter(at.GetSymbol() for at in a.GetAtoms())
    cb = Counter(at.GetSymbol() for at in b.GetAtoms())
    hetero = (set(ca) | set(cb)) - {"C", "H"}
    removed = any(cb[e] < ca[e] for e in hetero)   # some heteroatom element decreased
    added = any(cb[e] > ca[e] for e in hetero)      # a DIFFERENT heteroatom element increased
    return removed and added


def _mcs_query(a, b):
    res = rdFMCS.FindMCS([a, b], timeout=5, matchValences=False,
                         ringMatchesRingOnly=True, completeRingsOnly=True)
    return Chem.MolFromSmarts(res.smartsString) if res.smartsString else None


def _atoms_outside_mcs(mol, other):
    """Indices of `mol` atoms NOT covered by the MCS of (mol, other), grown by one bond so the
    attachment atom of a changed group is included."""
    q = _mcs_query(mol, other)
    matched = set(mol.GetSubstructMatch(q)) if q is not None else set()
    core = {a.GetIdx() for a in mol.GetAtoms()} - matched
    grown = set(core)
    for idx in core:
        grown.update(n.GetIdx() for n in mol.GetAtomWithIdx(idx).GetNeighbors())
    return grown


def reaction_centre_overlap(substrate_smiles: str, analog_smiles: str, target_smiles: str) -> dict:
    """Soft signal A (deterministic, never raises): does the analogue->target change overlap the
    enzyme's reaction centre (the native-substrate->analogue change)? Both projected onto the
    analogue's atoms; overlap => the target lacks the feature the reaction produces => likely
    reaction-incompatible. Structural only; no identifiers. Fuzzy for isomerisations (MCS) -> soft,
    the LLM backstops."""
    A = Chem.MolFromSmiles((analog_smiles or "").strip())
    S = Chem.MolFromSmiles((substrate_smiles or "").strip())
    T = Chem.MolFromSmiles((target_smiles or "").strip())
    if A is None or S is None or T is None:
        return {"overlap": False, "description": "unparseable structure"}
    if S.GetNumHeavyAtoms() == A.GetNumHeavyAtoms():
        # Isomerisation / rearrangement (no net atom add or remove): the enzyme's "reaction
        # centre" isn't a localised set of added/changed atoms MCS can isolate — ring-closure-
        # style changes (e.g. chalcone -> flavanone) break the MCS heuristic below and falsely
        # fire. There's no well-defined atom-set to overlap against, so skip straight to False.
        return {"overlap": False,
                "description": ("the enzyme reaction is a rearrangement (no net atom change); "
                                 "reaction-centre localisation not applicable")}
    centre = _atoms_outside_mcs(A, S)     # enzyme's added/changed region on the analogue
    tchange = _atoms_outside_mcs(A, T)    # region removed/changed to reach the target
    overlap = bool(centre & tchange)
    return {"overlap": overlap,
            "description": ("the analogue->target change coincides with the enzyme's reaction site"
                            if overlap else "the analogue->target change is away from the reaction site")}


_MORGAN_GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)


def tanimoto(smiles_a: str, smiles_b: str) -> float:
    """Morgan (radius 2 / 2048-bit) Tanimoto similarity in [0, 1]. Returns 0.0 if either
    SMILES is unparseable — never raises. Used to pick the reactant most structurally
    similar to a product (native-substrate resolution); cofactors score ~0 and fall away."""
    a = Chem.MolFromSmiles((smiles_a or "").strip())
    b = Chem.MolFromSmiles((smiles_b or "").strip())
    if a is None or b is None:
        return 0.0
    return DataStructs.TanimotoSimilarity(_MORGAN_GEN.GetFingerprint(a),
                                          _MORGAN_GEN.GetFingerprint(b))


_OLIGOMER_SIZE_RATIO = 1.8   # analog/target heavy-atom ratio at/above which it's "dimer territory"
_OLIGOMER_MIN_REPEATS = 2    # >= this many whole-target copies in the analog => oligomer


def oligomer_verdict(target_smiles: str, analog_smiles: str) -> dict:
    """Cheap local screen: is `analog` a dimer/oligomer (or gross size-jump) of `target`,
    i.e. obviously NOT one enzymatic step? Two independent RDKit signals:
      - repeated-core: analog contains >= 2 distinct copies of the whole target skeleton;
      - size jump: analog/target heavy-atom ratio >= 1.8.
    Either fires => drop=True. This is a screen, not a gate: on any parse failure (or a
    target with no heavy atoms) it returns drop=False and never raises (drop-nothing). The
    caller keeps 'dropped' analogs visible/runnable — 'drop' only means 'don't auto-spend
    reasoning on it'. Single-group edits (glycosylation/prenylation/hydroxylation) sit below
    both thresholds and survive. τ can't catch dimers (a dimer contains the whole target so
    it passes τ); this looks at the analog side instead."""
    t = Chem.MolFromSmiles((target_smiles or "").strip())
    a = Chem.MolFromSmiles((analog_smiles or "").strip())
    if t is None or a is None or t.GetNumHeavyAtoms() == 0:
        return {"drop": False, "reason": None, "size_ratio": 0.0, "core_repeats": 0}
    size_ratio = a.GetNumHeavyAtoms() / t.GetNumHeavyAtoms()
    core_repeats = len(a.GetSubstructMatches(t, uniquify=True))  # distinct whole-target copies
    reasons = []
    if core_repeats >= _OLIGOMER_MIN_REPEATS:
        reasons.append(f"repeated core: analog contains {core_repeats} copies of the target skeleton")
    if size_ratio >= _OLIGOMER_SIZE_RATIO:
        reasons.append(f"gross size jump: analog/target heavy-atom ratio {size_ratio:.2f} >= {_OLIGOMER_SIZE_RATIO}")
    return {"drop": bool(reasons), "reason": "; ".join(reasons) or None,
            "size_ratio": size_ratio, "core_repeats": core_repeats}


def delta_highlight_atoms(smiles: str, mcs_smarts: str) -> list[int]:
    """Heavy-atom indices of `smiles` that fall OUTSIDE the shared MCS core — the atoms
    that changed between target and analogue. [] if smiles unparseable or mcs empty."""
    mol = Chem.MolFromSmiles((smiles or "").strip())
    if mol is None or not mcs_smarts:
        return []
    query = Chem.MolFromSmarts(mcs_smarts)
    matched = set(mol.GetSubstructMatch(query)) if query is not None else set()
    return [a.GetIdx() for a in mol.GetAtoms() if a.GetIdx() not in matched]
