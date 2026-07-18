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
