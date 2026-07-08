import pytest
from katalistseek.chem import structural_delta


def test_hydroxylation_adds_oxygen_to_analogue_only():
    # benzene -> phenol: analogue gains an O
    d = structural_delta("c1ccccc1", "Oc1ccccc1")
    assert "O" in d["analogue_only"]
    assert d["target_formula"] != d["analogue_formula"]
    assert "C6H6" in d["summary"] and "C6H6O" in d["summary"]


def test_oxidation_shows_in_formula_when_atoms_match():
    # ethanol -> acetaldehyde: same heavy atoms, formula differs by H2 (oxidation)
    d = structural_delta("CCO", "CC=O")
    assert d["target_formula"] == "C2H6O" and d["analogue_formula"] == "C2H4O"
    assert d["mcs_smarts"]  # a common substructure exists


def test_unparseable_raises():
    with pytest.raises(ValueError):
        structural_delta("CCO", "not-a-smiles((")
