from katalistseek.core.modes import seed_from_mode1
from katalistseek.provenance import Provenance, Claim


def _cand(acc, reviewed, ec):
    prov = Provenance("UniProt", acc, f"u/{acc}", "t")
    return {"accession": Claim(acc, "grounded", prov), "reviewed": reviewed,
            "ec": Claim(ec, "grounded", prov) if ec else None}


def test_seed_prefers_reviewed_with_ec():
    result = {"candidates": [_cand("T1", False, "5.5.1.6"),
                             _cand("R1", True, None),
                             _cand("R2", True, "5.5.1.6")]}
    assert seed_from_mode1(result) == "R2"


def test_seed_falls_back_to_first_reviewed_then_any():
    assert seed_from_mode1({"candidates": [_cand("T1", False, "5.5.1.6")]}) == "T1"
    assert seed_from_mode1({"candidates": []}) is None
