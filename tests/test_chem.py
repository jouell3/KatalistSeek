import pytest
from katalistseek.chem import structural_delta, delta_highlight_atoms


def test_structural_delta_reports_core_fraction():
    # target = phenol (C6H5OH, 7 heavy atoms); analogue = benzene (6 heavy atoms, all shared)
    d = structural_delta("Oc1ccccc1", "c1ccccc1")
    assert 0.0 < d["core_fraction"] <= 1.0
    assert abs(d["core_fraction"] - 6/7) < 0.05          # benzene ring is the shared core of phenol


def test_delta_highlight_atoms_marks_changed_atoms():
    d = structural_delta("Oc1ccccc1", "c1ccccc1")
    hi = delta_highlight_atoms("Oc1ccccc1", d["mcs_smarts"])
    assert isinstance(hi, list) and all(isinstance(i, int) for i in hi)
    assert len(hi) >= 1                                   # the O (and its position) is outside the ring core


def test_delta_highlight_atoms_empty_on_bad_input():
    assert delta_highlight_atoms("not a smiles", "c1ccccc1") == []
    assert delta_highlight_atoms("c1ccccc1", "") == []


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
