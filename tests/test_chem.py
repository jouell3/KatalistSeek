import pytest
from katalistseek.chem import structural_delta, delta_highlight_atoms, oligomer_verdict, tanimoto, delta_direction_peak, reaction_centre_overlap, net_atom_change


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


# All cases use naringenin as the target (20 heavy atoms). Ratios/repeats are the
# RDKit-measured values recorded in the plan's thresholds table.
_NARINGENIN = "O=C1CC(c2ccc(O)cc2)Oc2cc(O)cc(O)c21"


def test_oligomer_verdict_keeps_the_monomer_itself():
    v = oligomer_verdict(_NARINGENIN, _NARINGENIN)
    assert v["drop"] is False
    assert v["reason"] is None
    assert v["core_repeats"] == 1
    assert abs(v["size_ratio"] - 1.0) < 1e-6


def test_oligomer_verdict_keeps_single_group_additions():
    # Real one-step edits must survive: hydroxylation (+O), prenylation (+C5),
    # mono-glycosylation (+glucose). All sit below ratio 1.8 with repeats == 1.
    eriodictyol = "O=C1CC(c2ccc(O)c(O)c2)Oc2cc(O)cc(O)c21"          # +OH  -> ratio ~1.05
    prenyl      = "O=C1CC(c2ccc(O)cc2)Oc2cc(O)c(CC=C(C)C)c(O)c21"   # +C5  -> ratio ~1.25
    prunin      = "O=C1CC(c2ccc(O)cc2)Oc2cc(OC3OC(CO)C(O)C(O)C3O)cc(O)c21"  # +glc -> ratio ~1.55
    for smi in (eriodictyol, prenyl, prunin):
        v = oligomer_verdict(_NARINGENIN, smi)
        assert v["drop"] is False, f"single-group edit wrongly dropped: {smi} -> {v}"
        assert v["core_repeats"] == 1
        assert v["size_ratio"] < 1.8


def test_oligomer_verdict_drops_homo_dimer_on_both_signals():
    dimer = ("O=C1CC(c2ccc(O)cc2)Oc2c1c(O)cc(O)c2-c1c(O)cc(O)c2c1OC(c1ccc(O)cc1)CC2=O")
    v = oligomer_verdict(_NARINGENIN, dimer)
    assert v["drop"] is True
    assert v["core_repeats"] >= 2                 # contains the target skeleton twice
    assert v["size_ratio"] >= 1.8                 # ~2.0
    assert isinstance(v["reason"], str) and v["reason"]


def test_oligomer_verdict_drops_size_jump_even_when_core_repeats_once():
    # naringin (di-glycoside): a big non-repeating decoration. ratio ~2.05, repeats 1.
    # Proves the size signal fires INDEPENDENTLY of the repeated-core signal.
    naringin = ("O=C1CC(c2ccc(O)cc2)Oc2cc(OC3OC(CO)C(OC4OC(C)C(O)C(O)C4O)C(O)C3O)cc(O)c21")
    v = oligomer_verdict(_NARINGENIN, naringin)
    assert v["drop"] is True
    assert v["core_repeats"] == 1                 # NOT a repeated core...
    assert v["size_ratio"] >= 1.8                 # ...caught purely by the size jump
    assert "size" in v["reason"].lower() or "ratio" in v["reason"].lower()


def test_oligomer_verdict_is_drop_nothing_safe_on_unparseable():
    # Never raise, never drop, when a SMILES can't be parsed (drop-nothing).
    for tgt, ana in [("not-a-smiles!!", _NARINGENIN),
                     (_NARINGENIN, "not-a-smiles!!"),
                     ("", "")]:
        v = oligomer_verdict(tgt, ana)
        assert v["drop"] is False
        assert v["reason"] is None
        assert v["size_ratio"] == 0.0 and v["core_repeats"] == 0


def test_tanimoto_identical_is_one():
    assert tanimoto("c1ccccc1", "c1ccccc1") == 1.0


def test_tanimoto_ranks_scaffold_above_tiny_cosubstrate():
    # A flavanone product vs its ring-open substrate (the scaffold) scores far above water.
    # These are structural fixtures (chemistry), not biological identifiers — THE ONE RULE untouched.
    product   = "O=C1CC(c2ccc(O)cc2)Oc2cc(O)cc(O)c21"      # closed flavanone
    scaffold  = "O=C(C=Cc1ccc(O)cc1)c1c(O)cc(O)cc1O"       # its ring-open form
    water     = "O"
    assert tanimoto(scaffold, product) > tanimoto(water, product)
    assert tanimoto(water, product) == 0.0


def test_tanimoto_unparseable_is_zero_not_raise():
    assert tanimoto("not-a-smiles!!", "c1ccccc1") == 0.0


def test_delta_direction_peak_fires_when_analogue_is_a_size_peak():
    # substrate smaller than analogue (enzyme adds), target smaller than analogue (build stripped off)
    S, A, T = "c1ccccc1", "Cc1ccccc1O", "c1ccccc1"     # A bigger than both S and T (structural fixtures)
    out = delta_direction_peak(S, A, T)
    assert out["peak"] is True and out["d1"] > 0 and out["d2"] > 0


def test_delta_direction_peak_silent_on_isomerisation():
    # same heavy-atom count S vs A (ring-closure-like) -> d1 == 0 -> must NOT fire
    S, A, T = "O=C(C=Cc1ccccc1)c1ccccc1", "O=C1CC(c2ccccc2)Oc2ccccc21", "O=C1CC(c2ccccc2)Oc2ccccc21"
    out = delta_direction_peak(S, A, T)
    assert out["peak"] is False


def test_delta_direction_peak_unparseable_is_false_not_raise():
    assert delta_direction_peak("nope!!", "c1ccccc1", "c1ccccc1")["peak"] is False


def test_reaction_centre_overlap_fires_when_delta_is_on_the_reaction_site():
    # enzyme O-methylates a 4'-OH: S=4'-OH flavanone, A=4'-OMe flavanone; target has NO 4' substituent.
    # (structural fixtures for the isosakuranetin/naringenin/pinocembrin shape)
    S = "Oc1ccc(C2CC(=O)c3c(O)cc(O)cc3O2)cc1"          # 4'-OH flavanone (naringenin-like)
    A = "COc1ccc(C2CC(=O)c3c(O)cc(O)cc3O2)cc1"         # 4'-OMe flavanone (isosakuranetin-like)
    T = "O=C1CC(c2ccccc2)Oc2cc(O)cc(O)c21"             # no 4' substituent (pinocembrin-like)
    assert reaction_centre_overlap(S, A, T)["overlap"] is True


def test_reaction_centre_overlap_false_when_delta_is_peripheral():
    # enzyme adds a methyl at one site; the target differs at a DIFFERENT, distant site
    S = "Oc1ccc(C2CC(=O)c3c(O)cc(O)cc3O2)cc1"          # 4'-OH flavanone
    A = "COc1ccc(C2CC(=O)c3c(O)cc(O)cc3O2)cc1"         # 4'-OMe flavanone (reaction site = 4')
    T = "COc1ccc(C2CC(=O)c3c(O)cc(OC)cc3O2)cc1"         # keeps the 4'-OMe; differs elsewhere on the A-ring (7-OMe not 7-OH)
    assert reaction_centre_overlap(S, A, T)["overlap"] is False


def test_reaction_centre_overlap_unparseable_is_false_not_raise():
    assert reaction_centre_overlap("x!!", "c1ccccc1", "c1ccccc1")["overlap"] is False


def test_reaction_centre_overlap_isomerisation_guard_fires_on_equal_heavy_count():
    # CHI-shaped case: S = open chalcone, A = closed flavanone (naringenin) — same heavy-atom
    # count (ring closure, no net atom change) -> the isomerisation guard must fire regardless
    # of MCS behavior, so overlap must be False and never reach the (fuzzy, unreliable) MCS path.
    S = "O=C(/C=C/c1ccc(O)cc1)c1c(O)cc(O)cc1O"                     # open chalcone (naringenin chalcone)
    A = "O=C1C[C@@H](c2ccc(O)cc2)Oc2cc(O)cc(O)c21"                 # closed flavanone (naringenin)
    T = "O=C1CC(c2ccccc2)Oc2cc(O)cc(O)c21"                         # pinocembrin-like target
    out = reaction_centre_overlap(S, A, T)
    assert out["overlap"] is False
    assert "rearrangement" in out["description"]


def test_net_atom_change_reports_rearrangement_for_isomerisation():
    # CHI: open chalcone -> closed flavanone, same molecular formula (C15H12O5) — a ring closure,
    # zero atoms added/removed. The honest fact is "rearrangement", not an MCS-derived atom count.
    S = "O=C(/C=C/c1ccc(O)cc1)c1c(O)cc(O)cc1O"          # open chalcone (naringenin chalcone)
    A = "O=C1C[C@@H](c2ccc(O)cc2)Oc2cc(O)cc(O)c21"      # closed flavanone (naringenin)
    out = net_atom_change(S, A)
    assert "rearrangement" in out


def test_net_atom_change_reports_removed_oxygen():
    # naringenin (C15H12O5) -> pinocembrin (C15H12O4): loses exactly one hydroxyl oxygen.
    naringenin = "O=C1C[C@@H](c2ccc(O)cc2)Oc2cc(O)cc(O)c21"
    pinocembrin = "C1[C@H](OC2=CC(=CC(=C2C1=O)O)O)C3=CC=CC=C3"
    out = net_atom_change(naringenin, pinocembrin)
    assert "removes 1 O" in out


def test_net_atom_change_unparseable_is_safe_not_raise():
    assert net_atom_change("nope!!", "c1ccccc1") == "structure unparseable"
