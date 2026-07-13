from katalistseek.core import mode2_discovery as m2
from katalistseek.clients import rhea, chebi, coconut, rhea_index
from katalistseek.clients import uniprot
from katalistseek.provenance import Claim, Provenance, now_iso


def test_native_substrate_drops_cofactors(monkeypatch):
    monkeypatch.setattr(rhea, "substrate_side_chebis", lambda rid, **k: ["CHEBI:15605", "CHEBI:58349"])
    monkeypatch.setattr(chebi, "chebi_smiles",
                        lambda cid, **k: {"CHEBI:15605": "c1ccccc1O"}.get(cid))  # NADP+ has none / filtered
    out = m2.native_substrate_smiles("RHEA:11228")
    assert out == [{"chebi": "CHEBI:15605", "smiles": "c1ccccc1O"}]   # cofactor CHEBI:58349 dropped


def _reactions(mapping):
    return lambda acc, **k: mapping.get(acc, [])


def test_enzyme_reaction_drawable_prefers_own_rhea_xref(monkeypatch):
    monkeypatch.setattr(uniprot, "catalytic_reactions",
                        _reactions({"P1": [{"rhea_id": "RHEA:1", "equation": "x = y", "ec": "1.1.1.1"}]}))
    monkeypatch.setattr(rhea, "reaction_chebis", lambda rid, **k: (["CHEBI:L"], ["CHEBI:R"]))
    monkeypatch.setattr(chebi, "chebi_smiles",
                        lambda cid, **k: {"CHEBI:L": "CCO", "CHEBI:R": "CCC"}.get(cid))
    er = m2.enzyme_reaction_drawable("P1")
    assert er["rhea_id"] == "RHEA:1" and er["representative"] is False
    assert er["reactant_smiles"] == ["CCO"] and er["product_smiles"] == ["CCC"]


def test_enzyme_reaction_drawable_falls_back_to_ec_representative(monkeypatch):
    # Generic-class annotation (no Rhea xref, e.g. chalcone isomerase) -> a concrete EC representative,
    # flagged representative so the view can label it as one grounded instance of the generic class.
    monkeypatch.setattr(uniprot, "catalytic_reactions",
                        _reactions({"P1": [{"rhea_id": None, "equation": "a chalcone = a flavanone", "ec": "5.5.1.6"}]}))
    monkeypatch.setattr(rhea, "reactions_for_ec", lambda ec, **k: ["RHEA:79891"])
    monkeypatch.setattr(rhea, "reaction_chebis", lambda rid, **k: (["CHEBI:L"], ["CHEBI:R"]))
    monkeypatch.setattr(chebi, "chebi_smiles",
                        lambda cid, **k: {"CHEBI:L": "CCO", "CHEBI:R": "CCC"}.get(cid))
    er = m2.enzyme_reaction_drawable("P1")
    assert er["rhea_id"] == "RHEA:79891" and er["ec"] == "5.5.1.6" and er["representative"] is True
    assert er["reactant_smiles"] == ["CCO"] and er["product_smiles"] == ["CCC"]


def test_enzyme_reaction_drawable_none_when_no_concrete(monkeypatch):
    # Own xref and EC both resolve only to generic wildcard classes -> nothing drawable, text stands alone.
    monkeypatch.setattr(uniprot, "catalytic_reactions",
                        _reactions({"P1": [{"rhea_id": "RHEA:9", "equation": "a chalcone = a flavanone", "ec": "5.5.1.6"}]}))
    monkeypatch.setattr(rhea, "reactions_for_ec", lambda ec, **k: ["RHEA:9"])
    monkeypatch.setattr(rhea, "reaction_chebis", lambda rid, **k: (["CHEBI:generic"], ["CHEBI:generic"]))
    monkeypatch.setattr(chebi, "chebi_smiles", lambda cid, **k: "*C=C*")  # wildcard = not concrete
    assert m2.enzyme_reaction_drawable("P1") is None


def test_candidate_substrates_uses_seed_then_ranks_grounded_first(monkeypatch):
    monkeypatch.setattr(uniprot, "catalytic_reactions",
                        _reactions({"P1": [{"rhea_id": "RHEA:1", "equation": "x = y", "ec": "1"}]}))
    monkeypatch.setattr(m2, "native_substrate_smiles",
                        lambda rid, **k: [{"chebi": "CHEBI:1", "smiles": "CCO"}])
    monkeypatch.setattr(rhea, "reaction_chebis", lambda rid, **k: (["CHEBI:L"], ["CHEBI:R"]))  # enzyme rxn sides
    monkeypatch.setattr(chebi, "chebi_smiles",
                        lambda cid, **k: {"CHEBI:L": "CCO", "CHEBI:R": "CCC",
                                          "CHEBI:rl": "CC", "CHEBI:rr": "CCCC"}.get(cid))
    # REAL Claim/Provenance analogues (grounded Claim requires a Provenance) — exercises coconut_url.
    def _claim(cid):
        return Claim(cid, "grounded", Provenance("COCONUT", f"COCONUT:{cid}",
                                                 f"https://coconut.naturalproducts.net/compounds/{cid}", now_iso()))
    monkeypatch.setattr(coconut, "similar_molecules", lambda smi, **k: {"analogues": [
        {"analogue": _claim("CNP1"), "smiles": "CCOC", "name": "A1", "organisms": ["orgA"]},
        {"analogue": _claim("CNP2"), "smiles": "CCCO", "name": "A2", "organisms": []},
    ]})
    monkeypatch.setattr(m2, "_delta", lambda a, b: {"mcs_smarts": "C", "core_fraction": 0.8})
    # A2 grounded in Rhea, A1 not
    monkeypatch.setattr(rhea_index, "resolve_local",
                        lambda smi, idx: {"chebi_ids": ["CHEBI:9"], "grounded": True} if smi == "CCCO"
                        else {"chebi_ids": [], "grounded": False})
    # REAL rhea_reactions_for_chebis shape: {"molecule_chebi", "matches":[{rhea_id, left_chebis, right_chebis, ...}]}
    monkeypatch.setattr(rhea, "rhea_reactions_for_chebis",
                        lambda ids, **k: {"molecule_chebi": ids[0], "matches": [
                            {"rhea_id": "RHEA:9", "equation": "p = q",
                             "left_chebis": {"CHEBI:rl"}, "right_chebis": {"CHEBI:rr"},
                             "enzymes": [{"protein_name": "Test enzyme",
                                          "accession": type("C", (), {"value": "P9"})(), "organism": "E. coli"}]}]})
    out = m2.candidate_substrates("P1", [], index={"blocks": {}})
    assert out["source"] == "seed" and out["err"] is None
    assert out["enzyme_reaction"]["rhea_id"] == "RHEA:1"              # enzyme reaction for the top-of-page drawing
    assert out["enzyme_reaction"]["reactant_smiles"] == ["CCO"] and out["enzyme_reaction"]["product_smiles"] == ["CCC"]
    assert [a["name"] for a in out["analogues"]] == ["A2", "A1"]      # grounded-first
    a2 = out["analogues"][0]
    assert a2["rhea_grounded"] is True
    r0 = a2["rhea_reactions"][0]                                       # drawable dict, not a bare id
    assert r0["rhea_id"] == "RHEA:9" and r0["reactant_smiles"] == ["CC"] and r0["product_smiles"] == ["CCCC"]
    assert r0["enzymes"] == [{"name": "Test enzyme", "accession": "P9", "organism": "E. coli"}]  # enzyme surfaced
    assert a2["coconut_url"] == "https://coconut.naturalproducts.net/compounds/CNP2"  # real Provenance.url


def test_candidate_substrates_fallback_to_homologue(monkeypatch):
    monkeypatch.setattr(uniprot, "catalytic_reactions",
                        _reactions({"P1": [], "H2": [{"rhea_id": "RHEA:2", "equation": "a = b", "ec": "2"}]}))
    monkeypatch.setattr(m2, "native_substrate_smiles", lambda rid, **k: [{"chebi": "CHEBI:2", "smiles": "CCO"}])
    monkeypatch.setattr(rhea, "reaction_chebis", lambda rid, **k: ([], []))  # hermetic enzyme-reaction resolve
    monkeypatch.setattr(coconut, "similar_molecules", lambda smi, **k: {"analogues": []})
    hits = [{"accession": {"value": "H2"}}]
    out = m2.candidate_substrates("P1", hits, index={"blocks": {}})
    assert out["source"] == "homologue:H2" and out["rhea_id"] == "RHEA:2"


def test_candidate_substrates_no_reaction_anywhere(monkeypatch):
    monkeypatch.setattr(uniprot, "catalytic_reactions", _reactions({}))
    out = m2.candidate_substrates("P1", [{"accession": {"value": "H2"}}], index=None)
    assert out["analogues"] == [] and out["source"] is None


def test_native_substrate_skips_wildcard_generic_class(monkeypatch):
    # A generic ChEBI class resolves to a wildcard SMILES (e.g. leucoanthocyanidin) — not searchable.
    monkeypatch.setattr(rhea, "substrate_side_chebis", lambda rid, **k: ["CHEBI:generic", "CHEBI:concrete"])
    monkeypatch.setattr(chebi, "chebi_smiles",
                        lambda cid, **k: {"CHEBI:generic": "*c1c(*)cccc1", "CHEBI:concrete": "CCO"}.get(cid))
    out = m2.native_substrate_smiles("RHEA:x")
    assert out == [{"chebi": "CHEBI:concrete", "smiles": "CCO"}]      # wildcard/generic dropped


def test_candidate_substrates_prefers_concrete_reaction(monkeypatch):
    # DFR-like: first reaction's substrate is a generic class (no concrete smiles), second is concrete.
    monkeypatch.setattr(uniprot, "catalytic_reactions",
                        _reactions({"P1": [{"rhea_id": "RHEA:generic"}, {"rhea_id": "RHEA:concrete"}]}))
    monkeypatch.setattr(m2, "native_substrate_smiles",
                        lambda rid, **k: [] if rid == "RHEA:generic" else [{"chebi": "CHEBI:9", "smiles": "CCO"}])
    monkeypatch.setattr(rhea, "reaction_chebis", lambda rid, **k: ([], []))  # hermetic enzyme-reaction resolve
    monkeypatch.setattr(coconut, "similar_molecules", lambda smi, **k: {"analogues": []})
    out = m2.candidate_substrates("P1", [], index=None)
    assert out["source"] == "seed" and out["rhea_id"] == "RHEA:concrete"   # skipped the generic reaction


def test_keeps_all_grounded_and_caps_ungrounded(monkeypatch):
    # 30 ungrounded + 3 grounded fetched -> keep ALL 3 grounded + top max_analogues ungrounded.
    monkeypatch.setattr(uniprot, "catalytic_reactions", _reactions({"P1": [{"rhea_id": "RHEA:1", "ec": "1"}]}))
    monkeypatch.setattr(m2, "native_substrate_smiles", lambda rid, **k: [{"chebi": "CHEBI:1", "smiles": "CCO"}])
    monkeypatch.setattr(rhea, "reaction_chebis", lambda rid, **k: ([], []))
    monkeypatch.setattr(m2, "_delta", lambda a, b: {"mcs_smarts": "C", "core_fraction": 0.5})
    def _c(cid):
        return Claim(cid, "grounded", Provenance("COCONUT", cid, f"http://x/{cid}", now_iso()))
    ungr = [{"analogue": _c(f"U{i}"), "smiles": f"U{i}", "name": f"U{i}", "organisms": []} for i in range(30)]
    gr = [{"analogue": _c(f"G{i}"), "smiles": f"G{i}", "name": f"G{i}", "organisms": []} for i in range(3)]
    monkeypatch.setattr(coconut, "similar_molecules", lambda smi, **k: {"analogues": gr + ungr})
    grounded_smiles = {"G0", "G1", "G2"}
    monkeypatch.setattr(rhea_index, "resolve_local",
                        lambda smi, idx: {"chebi_ids": ["CHEBI:9"], "grounded": True} if smi in grounded_smiles
                        else {"chebi_ids": [], "grounded": False})
    monkeypatch.setattr(rhea, "rhea_reactions_for_chebis", lambda ids, **k: {"molecule_chebi": ids[0], "matches": []})
    out = m2.candidate_substrates("P1", [], index={"blocks": {}}, max_analogues=24)
    g = [a for a in out["analogues"] if a["rhea_grounded"]]
    u = [a for a in out["analogues"] if not a["rhea_grounded"]]
    assert len(g) == 3 and len(u) == 24                        # all grounded kept; structural capped at 24


def test_candidate_substrates_ec_fallback_when_no_rhea_xref(monkeypatch):
    # CHI-like: own reaction has an EC but NO rhea_id; EC -> Rhea yields a concrete substrate.
    monkeypatch.setattr(uniprot, "catalytic_reactions",
                        _reactions({"P1": [{"rhea_id": None, "equation": "a chalcone = a flavanone", "ec": "5.5.1.6"}]}))
    monkeypatch.setattr(rhea, "reactions_for_ec", lambda ec, **k: ["RHEA:79891"] if ec == "5.5.1.6" else [])
    monkeypatch.setattr(m2, "native_substrate_smiles",
                        lambda rid, **k: [{"chebi": "CHEBI:15413", "smiles": "O=C(C=Cc1ccc(O)cc1)c1c(O)cc(O)cc1O"}]
                        if rid == "RHEA:79891" else [])
    monkeypatch.setattr(rhea, "reaction_chebis", lambda rid, **k: ([], []))  # hermetic enzyme-reaction resolve
    monkeypatch.setattr(coconut, "similar_molecules", lambda smi, **k: {"analogues": []})
    out = m2.candidate_substrates("P1", [], index=None)
    assert out["source"] == "seed · EC 5.5.1.6" and out["rhea_id"] == "RHEA:79891"
