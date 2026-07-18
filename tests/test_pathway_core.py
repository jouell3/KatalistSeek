"""Pure unit tests for core/pathway.py — currency-metabolite filtering and backbone
ordering. No I/O, no model, no network. Fixtures use short real-ish SMILES that RDKit
parses; every identifier here is synthetic (not a real ChEBI/EC), so THE ONE RULE about
not hardcoding *retrieved* biological identifiers is not in play — these are test scaffolds."""
from math import ceil

from katalistseek.core.pathway import currency_metabolites, order_pathway


# ---- fixture builders -------------------------------------------------------

def _p(chebi, name, smiles):
    return {"chebi": chebi, "name": name, "smiles": smiles}


def _rxn(rhea_id, subs, prods, enzymes=None):
    return {"rhea_id": rhea_id, "enzymes": list(enzymes or []),
            "substrates": list(subs), "products": list(prods)}


# increasing-chain-length alcohols: distinct, RDKit-parseable, larger than the inorganics
_ALCOHOLS = ["CCO", "CCCO", "CCCCO", "CCCCCO", "CCCCCCO", "CCCCCCCO",
             "CCCCCCCCO", "CCCCCCCCCO", "CCCCCCCCCCO"]


def _backbone(i):
    return _p(f"MET:{i}", f"backbone-{i}", _ALCOHOLS[i])


_WATER = _p("SYN:h2o", "water", "O")
_COF = _p("SYN:cofactor", "cofactor-like", "c1ccccc1")  # benzene: formula C6H6, NOT inorganic


def _linear_chain():
    """6 reactions, backbone MET:0 -> MET:6. A cofactor-like species appears in 4 of the 6
    reactions (high degree); water appears once (inorganic). Threshold = ceil(0.5*6)=3, so
    the cofactor (deg 4) is currency by degree, water is currency by formula, and every
    backbone metabolite (internal deg 2) stays out of the currency set."""
    rxns = []
    for i in range(6):
        subs = [_backbone(i)]
        prods = [_backbone(i + 1)]
        if i < 4:
            subs = subs + [_COF]        # cofactor consumed in reactions 0..3 -> degree 4
        if i == 0:
            subs = subs + [_WATER]      # water only once -> caught by formula, not degree
        rxns.append(_rxn(f"RHEA:{i}", subs, prods, enzymes=[{"accession": f"ACC{i}"}]))
    return rxns


# ---- currency detection -----------------------------------------------------

def test_currency_flags_high_degree_cofactor_and_inorganic_not_backbone():
    rxns = _linear_chain()
    cur = currency_metabolites(rxns)
    assert _COF["chebi"] in cur          # high-degree cofactor
    assert _WATER["chebi"] in cur        # inorganic by RDKit formula (appears only once)
    for i in range(7):
        assert f"MET:{i}" not in cur     # backbone survives


def test_default_min_degree_is_half_rounded_up_min_two():
    # 6 reactions -> ceil(3.0)=3; a species in exactly 3 reactions is currency, one in 2 is not.
    a = _p("SYN:a", "a", "c1ccccc1")
    b = _p("SYN:b", "b", "c1ccncc1")
    backbone = [_p(f"B:{i}", f"b{i}", _ALCOHOLS[i]) for i in range(7)]
    rxns = []
    for i in range(6):
        subs = [backbone[i]]
        prods = [backbone[i + 1]]
        if i < 3:
            subs = subs + [a]            # degree 3 == threshold -> currency
        if i < 2:
            subs = subs + [b]            # degree 2 < threshold -> not currency
        rxns.append(_rxn(f"R:{i}", subs, prods))
    assert ceil(0.5 * 6) == 3
    cur = currency_metabolites(rxns)
    assert a["chebi"] in cur
    assert b["chebi"] not in cur


def test_currency_min_degree_override():
    rxns = _linear_chain()
    # with a huge threshold nothing is currency by degree; only inorganics (water) remain.
    cur = currency_metabolites(rxns, min_degree=999)
    assert _COF["chebi"] not in cur
    assert _WATER["chebi"] in cur


def test_currency_detects_inorganics_by_formula():
    inorg = {
        "co2": "O=C=O", "o2": "O=O", "ammonia": "N", "phosphate": "OP(=O)(O)O",
        "diphosphate": "OP(=O)(O)OP(=O)(O)O", "proton": "[H+]",
    }
    rxns = [_rxn("R:0",
                 [_p(f"SYN:{k}", k, s) for k, s in inorg.items()] + [_backbone(0)],
                 [_backbone(1)])]
    cur = currency_metabolites(rxns)  # single reaction: nothing has high degree
    for k in inorg:
        assert f"SYN:{k}" in cur, k
    assert "MET:0" not in cur
    assert "MET:1" not in cur


def test_currency_guards_missing_and_unparseable_smiles():
    rxns = [_rxn("R:0",
                 [{"chebi": "SYN:nosmiles", "name": "x"},
                  {"chebi": "SYN:bad", "name": "y", "smiles": "not-a-smiles"},
                  _backbone(0)],
                 [_backbone(1)])]
    cur = currency_metabolites(rxns)  # must not raise
    assert "MET:0" not in cur and "MET:1" not in cur


# ---- ordering ---------------------------------------------------------------

def test_order_linear_chain_backbone_only_in_order():
    rxns = _linear_chain()
    out = order_pathway(rxns)
    assert out["branches"] == []
    steps = out["steps"]
    assert len(steps) == 6
    assert [s["substrate"]["chebi"] for s in steps] == [f"MET:{i}" for i in range(6)]
    assert [s["product"]["chebi"] for s in steps] == [f"MET:{i}" for i in range(1, 7)]
    # cofactor / water never appear as a backbone substrate or product
    for s in steps:
        assert s["substrate"]["chebi"] not in (_COF["chebi"], _WATER["chebi"])
        assert s["product"]["chebi"] not in (_COF["chebi"], _WATER["chebi"])
    # enzymes and rhea_id carried through
    assert [s["rhea_id"] for s in steps] == [f"RHEA:{i}" for i in range(6)]
    assert steps[0]["enzymes"] == [{"accession": "ACC0"}]


def test_order_empty_input():
    out = order_pathway([])
    assert out["steps"] == [] and out["branches"] == []
    assert isinstance(out["notes"], str) and out["notes"]


def test_order_single_reaction():
    rxns = [_rxn("RHEA:solo", [_backbone(0), _WATER], [_backbone(1)],
                 enzymes=[{"accession": "SOLO"}])]
    out = order_pathway(rxns)
    assert len(out["steps"]) == 1
    assert out["branches"] == []
    step = out["steps"][0]
    assert step["substrate"]["chebi"] == "MET:0"
    assert step["product"]["chebi"] == "MET:1"
    assert step["enzymes"] == [{"accession": "SOLO"}]


def test_order_branch_extra_consumer_goes_to_branches():
    # main chain MET:0 -> MET:6 (6 reactions) plus a branch off MET:2 -> MET:8.
    # 7 reactions -> threshold ceil(3.5)=4, so the branch-point (deg 3) is not mis-flagged.
    rxns = []
    for i in range(6):
        subs = [_backbone(i)]
        if i == 0:
            subs = subs + [_WATER]
        rxns.append(_rxn(f"RHEA:{i}", subs, [_backbone(i + 1)],
                         enzymes=[{"accession": f"ACC{i}"}]))
    rxns.append(_rxn("RHEA:branch", [_backbone(2)], [_backbone(8)],
                     enzymes=[{"accession": "BR"}]))
    out = order_pathway(rxns)
    assert [s["substrate"]["chebi"] for s in out["steps"]] == [f"MET:{i}" for i in range(6)]
    assert [s["product"]["chebi"] for s in out["steps"]] == [f"MET:{i}" for i in range(1, 7)]
    assert len(out["branches"]) == 1
    br = out["branches"][0]
    assert br["substrate"]["chebi"] == "MET:2" and br["product"]["chebi"] == "MET:8"
    assert br["rhea_id"] == "RHEA:branch"
    assert "MET:2" in out["notes"]  # branch point named honestly


def test_order_linear_chain_n3_plain_no_currency_stripped():
    # 3-reaction linear chain, no cofactor/water/branch at all. Every backbone metabolite
    # has degree exactly 2 (produced once, consumed once) except the two endpoints (degree 1).
    # Regression: with the old floor of 2, min_degree = max(2, ceil(0.5*3)) = 2, so every
    # internal backbone metabolite (degree 2) was wrongly stripped as "currency" and
    # order_pathway returned zero steps.
    n = 3
    rxns = [_rxn(f"RHEA:{i}", [_backbone(i)], [_backbone(i + 1)],
                 enzymes=[{"accession": f"ACC{i}"}]) for i in range(n)]
    cur = currency_metabolites(rxns)
    for i in range(n + 1):
        assert f"MET:{i}" not in cur
    out = order_pathway(rxns)
    assert len(out["steps"]) == n
    assert out["branches"] == []
    assert [s["substrate"]["chebi"] for s in out["steps"]] == [f"MET:{i}" for i in range(n)]
    assert [s["product"]["chebi"] for s in out["steps"]] == [f"MET:{i}" for i in range(1, n + 1)]


def test_order_linear_chain_n4_plain_no_currency_stripped():
    # Same regression at n=4: old floor gave min_degree = max(2, ceil(0.5*4)) = 2, still
    # stripping every degree-2 backbone intermediate and collapsing the chain to zero steps.
    n = 4
    rxns = [_rxn(f"RHEA:{i}", [_backbone(i)], [_backbone(i + 1)],
                 enzymes=[{"accession": f"ACC{i}"}]) for i in range(n)]
    cur = currency_metabolites(rxns)
    for i in range(n + 1):
        assert f"MET:{i}" not in cur
    out = order_pathway(rxns)
    assert len(out["steps"]) == n
    assert out["branches"] == []
    assert [s["substrate"]["chebi"] for s in out["steps"]] == [f"MET:{i}" for i in range(n)]
    assert [s["product"]["chebi"] for s in out["steps"]] == [f"MET:{i}" for i in range(1, n + 1)]


# ---- structural cofactor signal (root cause 2) ------------------------------
# Real reference SMILES of universal cofactors, used here as TEST SCAFFOLDS (structures, not
# retrieved biological identifiers) to prove the structural signal fires even at degree 1.
_ATP = "Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)([O-])OP(=O)([O-])OP(=O)([O-])[O-])[C@@H](O)[C@H]1O"
_NADH = ("NC(=O)C1=CN([C@@H]2O[C@H](COP(=O)([O-])OP(=O)([O-])OC[C@H]3O[C@@H]"
         "(n4cnc5c(N)ncnc54)[C@H](O)[C@@H]3O)[C@@H](O)[C@H]2O)C=CC1")
_MALONYL_COA = ("CC(C)(COP(=O)([O-])OP(=O)([O-])OC[C@H]1O[C@@H](n2cnc3c(N)ncnc32)[C@H](O)"
                "[C@@H]1OP(=O)([O-])[O-])[C@@H](O)C(=O)NCCC(=O)NCCSC(=O)CC(=O)[O-]")


def test_structural_cofactor_flagged_at_degree_one():
    # ATP, NADH and an acyl-CoA each appear in exactly ONE reaction (degree 1, below any
    # sensible threshold) and are NOT tiny inorganics — the degree/formula signals miss them.
    # The structural universal-cofactor signal must still flag all three.
    atp = _p("SYN:atp", "ATP", _ATP)
    nadh = _p("SYN:nadh", "NADH", _NADH)
    coa = _p("SYN:malcoa", "malonyl-CoA", _MALONYL_COA)
    rxns = [
        _rxn("R:0", [_backbone(0), atp], [_backbone(1)]),
        _rxn("R:1", [_backbone(1), nadh], [_backbone(2)]),
        _rxn("R:2", [_backbone(2), coa], [_backbone(3)]),
    ]
    cur = currency_metabolites(rxns)
    assert "SYN:atp" in cur
    assert "SYN:nadh" in cur
    assert "SYN:malcoa" in cur          # caught by the CoA substructure rule
    for i in range(4):
        assert f"MET:{i}" not in cur     # backbone untouched


def test_structural_cofactor_lets_multisubstrate_step_reduce_to_clean_edge():
    # A condensation-style step whose only non-currency participant is the product: two acyl-CoA
    # substrates (both caught by the CoA rule) -> a backbone product. With the structural signal
    # the two CoAs are stripped and the step no longer looks like an un-orderable multi-substrate.
    malcoa = _p("SYN:malcoa", "malonyl-CoA", _MALONYL_COA)
    coumaroyl = _p("SYN:coumcoa", "coumaroyl-CoA",
                   _MALONYL_COA.replace("SC(=O)CC(=O)[O-]", "SC(=O)/C=C/c1ccc(O)cc1"))
    cur = currency_metabolites([_rxn("R:0", [malcoa, coumaroyl], [_backbone(0)])])
    assert "SYN:malcoa" in cur and "SYN:coumcoa" in cur


# ---- connectivity-block chaining (root cause 1) -----------------------------

def test_connectivity_block_bridges_same_block_different_chebi():
    # Two participants that are the SAME compound by connectivity but carry DIFFERENT ChEBI ids
    # (the ChEBI anomer/protonation fragmentation problem) must LINK into one chain. Here the
    # middle metabolite appears as CHEBI:mid_a (produced) and CHEBI:mid_b (consumed) with the
    # same SMILES -> strict-ChEBI chaining would break; block chaining bridges it.
    a = _p("CHEBI:a", "start", "CCO")
    mid_produced = _p("CHEBI:mid_a", "middle (form A)", "CCCO")
    mid_consumed = _p("CHEBI:mid_b", "middle (form B)", "CCCO")   # same SMILES, different id
    z = _p("CHEBI:z", "end", "CCCCO")
    rxns = [
        _rxn("RHEA:1", [a], [mid_produced], enzymes=[{"accession": "E1"}]),
        _rxn("RHEA:2", [mid_consumed], [z], enzymes=[{"accession": "E2"}]),
    ]
    out = order_pathway(rxns)
    assert len(out["steps"]) == 2, out
    assert out["steps"][0]["rhea_id"] == "RHEA:1"
    assert out["steps"][1]["rhea_id"] == "RHEA:2"
    # display keeps the distinct ChEBI ids/names; the LINK is on the shared connectivity block
    assert out["steps"][0]["product"]["chebi"] == "CHEBI:mid_a"
    assert out["steps"][1]["substrate"]["chebi"] == "CHEBI:mid_b"


def test_connectivity_block_falls_back_to_chebi_when_smiles_unparseable():
    # Wildcard/missing SMILES cannot yield a block; the metabolite must still key (on its ChEBI)
    # and chain by exact ChEBI id, never crash.
    a = {"chebi": "CHEBI:wa", "name": "a", "smiles": "*C(*)=O"}   # wildcard -> no block
    b = {"chebi": "CHEBI:wb", "name": "b", "smiles": None}         # no smiles
    rxns = [_rxn("RHEA:1", [a], [b], enzymes=[{"accession": "E"}])]
    out = order_pathway(rxns)          # must not raise
    assert len(out["steps"]) == 1
    assert out["steps"][0]["substrate"]["chebi"] == "CHEBI:wa"
    assert out["steps"][0]["product"]["chebi"] == "CHEBI:wb"


# ---- source half-edge (chalcone-synthase shape) -----------------------------

def test_source_half_edge_starts_chain():
    # A reaction whose backbone reduces to ZERO substrates (all currency) + exactly ONE product
    # is a de-novo pathway ENTRY producing that metabolite (chalcone synthase: two acyl-CoAs ->
    # chalcone + CO2 + CoA). It must begin a chain (substrate=None), and the produced metabolite
    # must feed the next real edge -> a fuller chain, not a set-aside multi-substrate reaction.
    malcoa = _p("SYN:malcoa", "malonyl-CoA", _MALONYL_COA)
    coumaroyl = _p("SYN:coumcoa", "coumaroyl-CoA",
                   _MALONYL_COA.replace("SC(=O)CC(=O)[O-]", "SC(=O)/C=C/c1ccc(O)cc1"))
    co2 = _p("SYN:co2", "carbon dioxide", "O=C=O")
    chalcone = _p("CHEBI:chalcone", "chalcone", "O=C(/C=C/c1ccc(O)cc1)c1c(O)cc(O)cc1O")
    naringenin = _p("CHEBI:naringenin", "naringenin", "O=C1C[C@@H](c2ccc(O)cc2)Oc2cc(O)cc(O)c21")
    rxns = [
        _rxn("RHEA:CHS", [malcoa, coumaroyl], [chalcone, co2], enzymes=[{"accession": "CHS"}]),
        _rxn("RHEA:CHI", [chalcone], [naringenin], enzymes=[{"accession": "CHI"}]),
    ]
    out = order_pathway(rxns)
    assert len(out["steps"]) == 2, out
    assert out["steps"][0]["substrate"] is None            # de-novo entry, honest
    assert out["steps"][0]["product"]["chebi"] == "CHEBI:chalcone"
    assert out["steps"][0]["rhea_id"] == "RHEA:CHS"
    assert out["steps"][1]["substrate"]["chebi"] == "CHEBI:chalcone"
    assert out["steps"][1]["product"]["chebi"] == "CHEBI:naringenin"


# ---- structural (block-bridged) vs exact link labelling ---------------------
# Enantiomers/epimers/geometric isomers share an InChIKey CONNECTIVITY block but are DIFFERENT
# compounds with different ChEBI ids. Block-bridging correctly fuses anomers/protonation forms of
# the SAME compound, but it also collapses genuine stereoisomers — so a block-bridged join across
# two DIFFERENT ChEBI ids must be labelled an INFERRED "structural" link (stereochemistry/identity
# not confirmed), never a silently-fabricated confirmed step. A same-ChEBI join is "exact".
_L_ALANINE = "C[C@@H](N)C(=O)O"
_D_ALANINE = "C[C@H](N)C(=O)O"          # enantiomer: same connectivity block, different ChEBI


def test_stereoisomer_block_bridge_is_labelled_structural_not_confirmed():
    # Two unrelated reactions X -> L-alanine and D-alanine -> Y with NO racemase in the bag.
    # L-/D-alanine are distinct ChEBI ids sharing a connectivity block, so the walk chains them —
    # but the join across the enantiomer boundary is an INFERRED structural bridge, not a confirmed
    # step. It must be marked link=="structural" and flagged in notes, never presented unqualified.
    x = _p("CHEBI:x", "X", "CCO")
    l_ala = _p("CHEBI:lala", "L-alanine", _L_ALANINE)
    d_ala = _p("CHEBI:dala", "D-alanine", _D_ALANINE)
    y = _p("CHEBI:y", "Y", "CCCCO")
    rxns = [
        _rxn("RHEA:1", [x], [l_ala], enzymes=[{"accession": "E1"}]),
        _rxn("RHEA:2", [d_ala], [y], enzymes=[{"accession": "E2"}]),
    ]
    out = order_pathway(rxns)
    assert len(out["steps"]) == 2, out
    # first step's substrate join is trivially exact
    assert out["steps"][0]["link"] == "exact"
    # the L-ala -> D-ala join is a STRUCTURAL bridge (different ChEBI, same block) -> inferred
    assert out["steps"][1]["link"] == "structural"
    assert out["steps"][0]["product"]["chebi"] == "CHEBI:lala"
    assert out["steps"][1]["substrate"]["chebi"] == "CHEBI:dala"
    # note flags the inferred bridge; the step is NOT presented as an unqualified confirmed step
    assert "bridged by structure" in out["notes"].lower()


def test_exact_link_when_same_chebi_on_both_sides_of_join():
    # A clean linear chain where each intermediate is the SAME ChEBI on both sides of every join
    # (exact, curated match) -> every step is link=="exact", no structural bridge in notes.
    rxns = _linear_chain()
    out = order_pathway(rxns)
    assert [s["link"] for s in out["steps"]] == ["exact"] * len(out["steps"])
    assert "structural" not in out["notes"].lower()


def test_same_block_different_chebi_join_is_structural():
    # Even a benign anomer/protonation bridge (same SMILES, DIFFERENT ChEBI ids) is honestly
    # labelled "structural" — different curated ids means the identity is not confirmed exact.
    a = _p("CHEBI:a", "start", "CCO")
    mid_a = _p("CHEBI:mid_a", "middle (form A)", "CCCO")
    mid_b = _p("CHEBI:mid_b", "middle (form B)", "CCCO")   # same SMILES, different id
    z = _p("CHEBI:z", "end", "CCCCO")
    out = order_pathway([
        _rxn("RHEA:1", [a], [mid_a], enzymes=[{"accession": "E1"}]),
        _rxn("RHEA:2", [mid_b], [z], enzymes=[{"accession": "E2"}]),
    ])
    assert [s["link"] for s in out["steps"]] == ["exact", "structural"]


# ---- cofactor-anabolic pathway: terminal product is NOT stripped ------------
# The structural universal-cofactor filter fires unconditionally, which guts a cofactor-BIOSYNTHESIS
# pathway (e.g. dephospho-CoA -> CoA) by stripping CoA — the pathway's actual PRODUCT — as currency.
# Fix: a terminal backbone product (appears as a product but NEVER as a substrate — a pathway
# endpoint, likely the target) is exempt from the STRUCTURAL-cofactor strip. Degree/inorganic
# currency detection still applies.
_COA = ("CC(C)(COP(=O)([O-])OP(=O)([O-])OC[C@H]1O[C@@H](n2cnc3c(N)ncnc32)[C@H](O)"
        "[C@@H]1OP(=O)([O-])[O-])[C@@H](O)C(=O)NCCC(=O)NCCS")
_DEPHOSPHO_COA = ("CC(C)(COP(=O)([O-])OP(=O)([O-])OC[C@H]1O[C@@H](n2cnc3c(N)ncnc32)[C@H](O)"
                  "[C@@H]1O)[C@@H](O)C(=O)NCCC(=O)NCCS")   # CoA minus the 3'-phosphate


def test_terminal_cofactor_product_is_not_stripped():
    # dephospho-CoA -> CoA: CoA is the terminal product of the bag. It carries the CoA substructure
    # (structural-cofactor signal) but as the pathway endpoint it must NOT be stripped as currency.
    depho = _p("CHEBI:dephosphocoa", "dephospho-CoA", _DEPHOSPHO_COA)
    coa = _p("CHEBI:coa", "coenzyme A", _COA)
    rxns = [_rxn("RHEA:coa", [depho], [coa], enzymes=[{"accession": "E1"}])]
    cur = currency_metabolites(rxns)
    assert "CHEBI:coa" not in cur           # terminal product exempt from the structural strip
    assert "CHEBI:dephosphocoa" in cur      # consumed intermediate: still structural currency
    out = order_pathway(rxns)
    # the step survives with CoA as the backbone product (dephospho-CoA stripped -> de-novo entry)
    assert len(out["steps"]) == 1, out
    assert out["steps"][0]["product"]["chebi"] == "CHEBI:coa"


def test_order_broken_chain_reports_gap_no_invented_link():
    rxns = [
        _rxn("RHEA:a", [_backbone(0)], [_backbone(1)], enzymes=[{"accession": "A"}]),
        _rxn("RHEA:b", [_backbone(3)], [_backbone(4)], enzymes=[{"accession": "B"}]),
    ]
    out = order_pathway(rxns)
    # one connected piece becomes the main chain; the disconnected reaction is a branch
    assert len(out["steps"]) == 1
    assert len(out["branches"]) == 1
    main = out["steps"][0]
    extra = out["branches"][0]
    assert {main["rhea_id"], extra["rhea_id"]} == {"RHEA:a", "RHEA:b"}
    # no invented link: the two backbone products are never joined
    assert main["product"]["chebi"] != extra["substrate"]["chebi"]
    assert "gap" in out["notes"].lower() or "disconnect" in out["notes"].lower()
