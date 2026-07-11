from katalistseek.core.homology import branches_from_rank

def _rxn(rid, tier, members):
    return {"rhea_id": rid, "ec": "1.1.1.1", "members": members,
            "relevance": ({"tier": tier} if tier else None)}

def _mem(acc, reviewed=True, name="Enz"):
    return {"accession": {"value": acc}, "reviewed": reviewed, "protein_name": name}

def test_keeps_tier1_and_tier2_and_orders_them():
    rank = {"reactions": [
        _rxn("RHEA:1", "on_pathway_biosynthesis", [_mem("P1")]),
        _rxn("RHEA:2", "peripheral_modification", [_mem("P2")]),
        _rxn("RHEA:3", "incidental_release", [_mem("P3")]),
    ], "ranking_error": None}
    out = branches_from_rank(rank)
    assert [b["rhea_id"] for b in out] == ["RHEA:1", "RHEA:2"]      # tier3 excluded
    assert out[0]["seed_accession"] == "P1" and out[0]["tier"] == "on_pathway_biosynthesis"

def test_all_tiers_includes_incidental_and_unclear():
    rank = {"reactions": [
        _rxn("RHEA:3", "incidental_release", [_mem("P3")]),
        _rxn("RHEA:4", None, [_mem("P4")]),                          # no relevance -> 'unclear'
    ], "ranking_error": None}
    out = branches_from_rank(rank, all_tiers=True)
    assert [b["rhea_id"] for b in out] == ["RHEA:3", "RHEA:4"]
    assert out[1]["tier"] == "unclear"

def test_seed_is_first_member_reviewed_first_order():
    # members arrive already reviewed-first sorted; branches_from_rank just takes members[0]
    rank = {"reactions": [_rxn("RHEA:1", "on_pathway_biosynthesis",
                               [_mem("REVIEWED", True), _mem("UNREV", False)])], "ranking_error": None}
    assert branches_from_rank(rank)[0]["seed_accession"] == "REVIEWED"

def test_no_members_yields_none_seed_not_dropped():
    rank = {"reactions": [_rxn("RHEA:1", "on_pathway_biosynthesis", [])], "ranking_error": None}
    out = branches_from_rank(rank)
    assert len(out) == 1 and out[0]["seed_accession"] is None

def test_empty_input():
    assert branches_from_rank({}) == [] and branches_from_rank({"reactions": []}) == []
