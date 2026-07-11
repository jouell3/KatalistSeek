# tests/test_msa.py
from katalistseek.core import msa

def _hits():
    # seed at 100, then 6 members >=50, plus 2 below
    return [{"accession": "SEED", "identity": 100.0}] + \
           [{"accession": f"M{i}", "identity": 74.0 - i} for i in range(6)] + \
           [{"accession": "LOW1", "identity": 38.0}, {"accession": "LOW2", "identity": 24.0}]

def test_gate_open_with_six_members_over_50():
    assert msa.family_is_coherent(_hits(), "SEED") is True

def test_gate_shut_with_five_members_over_50():
    hits = _hits()[:6]  # SEED + 5 members
    assert msa.family_is_coherent(hits, "SEED") is False

def test_gate_excludes_seed_by_accession_not_identity():
    # a genuine 100%-identical NON-seed ortholog still counts toward the family
    hits = [{"accession": "SEED", "identity": 100.0}] + \
           [{"accession": f"M{i}", "identity": 100.0} for i in range(6)]
    assert msa.family_is_coherent(hits, "SEED") is True

def test_gate_boundary_at_exactly_50():
    hits = [{"accession": "SEED", "identity": 100.0}] + \
           [{"accession": f"M{i}", "identity": 50.0} for i in range(6)]
    assert msa.family_is_coherent(hits, "SEED") is True

def test_family_members_sorted_capped_filtered():
    hits = [{"accession": "SEED", "identity": 100.0}] + \
           [{"accession": f"M{i}", "identity": float(i)} for i in range(60, 40, -1)]  # 60..41
    fam = msa.family_members(hits, "SEED", top_n=5)
    assert [m["accession"] for m in fam] == ["M60", "M59", "M58", "M57", "M56"]
    assert all(m["identity"] >= 50.0 for m in fam)

def test_best_nonseed_identity_ignores_seed_and_none():
    hits = [{"accession": "SEED", "identity": 100.0},
            {"accession": "A", "identity": None},
            {"accession": "B", "identity": 38.0}]
    assert msa.best_nonseed_identity(hits, "SEED") == 38.0
    assert msa.best_nonseed_identity([{"accession": "SEED", "identity": 100.0}], "SEED") == 0.0

def test_columns_for_positions_with_gaps():
    #      col: 0123456
    seed_aln = "MK-TAY-R"   # ungapped positions: M1 K2 T3 A4 Y5 R6
    cols = msa.columns_for_positions(seed_aln, [1, 3, 6])
    assert cols == {1: 0, 3: 3, 6: 7}

def test_residues_at_columns_gap_is_unmapped():
    member_aln = "MK-TAY-R"   # cols 0..7
    got = msa.residues_at_columns(member_aln, [0, 2, 7])
    assert got[0] == (1, "M")     # ungapped pos 1
    assert got[2] == (None, "-")  # gap at col 2 -> unmapped
    assert got[7] == (6, "R")     # ungapped pos 6 (M K T A Y R = 6 chars minus the gaps)

def test_window_clamps_at_ends():
    seqs = {"a": "ABCDEFG", "b": "abcdefg"}
    assert msa.window(seqs, 0, w=2) == {"a": "ABC", "b": "abc"}      # clamp low
    assert msa.window(seqs, 6, w=2) == {"a": "EFG", "b": "efg"}      # clamp high
    assert msa.window(seqs, 3, w=1) == {"a": "CDE", "b": "cde"}
