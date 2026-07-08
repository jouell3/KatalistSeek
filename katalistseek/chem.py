"""Pure RDKit structural delta between two molecules (target vs analogue).
Grounds the transformation-reasoning input in a computed diff, not raw SMILES.
No identifiers, no network."""
from __future__ import annotations
from rdkit import Chem
from rdkit.Chem import rdFMCS, rdMolDescriptors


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
    summary = (f"target {fa} vs analogue {fb}; shared core {res.numAtoms} atoms; "
               f"target-only heavy atoms {target_only or '[]'}; "
               f"analogue-only heavy atoms {analogue_only or '[]'}")
    return {"mcs_smarts": res.smartsString, "target_only": target_only,
            "analogue_only": analogue_only, "target_formula": fa,
            "analogue_formula": fb, "summary": summary}
