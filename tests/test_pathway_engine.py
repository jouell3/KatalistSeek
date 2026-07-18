"""Tests for core/pathway_engine.py — build the Reaction bag from grounded UniProt/Rhea
calls and hand it to core.pathway.order_pathway. All clients monkeypatched to a small
in-memory fixture; no network. Every identifier here (accessions, CHEBI ids, RHEA ids) is a
synthetic test scaffold, not a real retrieved biological fact — THE ONE RULE governs live
retrieval, not test fixtures."""
from __future__ import annotations

import httpx
import pytest

import katalistseek.core.pathway_engine as pathway_engine
import katalistseek.workers as workers


@pytest.fixture(autouse=True)
def _reactome_default_empty(monkeypatch):
    """Default: Reactome has no pathway mapping for the seed, so every test not specifically
    about the Reactome Plan-A path exercises the (unchanged) Rhea fallback -- and never makes
    a real network call to reactome.org. Tests that want to exercise Plan A override this."""
    monkeypatch.setattr(pathway_engine.reactome, "pathways_for_uniprot",
                        lambda acc, species=None, client=None: [])


# ---- fixture: a tiny 2-enzyme "flavonoid-ish" chain -------------------------------------
# CHS1: precursor (CHEBI:1) -> naringenin chalcone (CHEBI:3)
# P41088 (CHI): naringenin chalcone (CHEBI:3) -> naringenin (CHEBI:5)

_PATHWAY_ANN = {"pathways": ["flavonoid biosynthesis"], "taxon_id": "3702",
                "organism": "Arabidopsis thaliana"}

_MEMBERS = [
    {"accession": "CHS1", "protein_name": "chalcone synthase", "ec": "2.3.1.74", "gene": "CHS"},
    {"accession": "P41088", "protein_name": "chalcone isomerase", "ec": "5.5.1.6", "gene": "TT5"},
]

_CATALYTIC_REACTIONS = {
    "CHS1": [{"rhea_id": "RHEA:100", "equation": "precursor = naringenin chalcone", "ec": "2.3.1.74"}],
    "P41088": [{"rhea_id": "RHEA:200", "equation": "naringenin chalcone = naringenin", "ec": "5.5.1.6"}],
}

_REACTION_CHEBIS = {
    "RHEA:100": (["CHEBI:1"], ["CHEBI:3"]),
    "RHEA:200": (["CHEBI:3"], ["CHEBI:5"]),
}

_INDEX = {"chebi_smiles": {"CHEBI:1": "C1", "CHEBI:3": "C3", "CHEBI:5": "C5"}}

_NAMES = {"CHEBI:1": "precursor", "CHEBI:3": "naringenin chalcone", "CHEBI:5": "naringenin"}


def _patch_happy_path(monkeypatch, *, seed="P41088"):
    monkeypatch.setattr(pathway_engine.uniprot, "pathway_annotation",
                        lambda acc, client=None: _PATHWAY_ANN if acc == seed else
                        {"pathways": [], "taxon_id": None, "organism": None})
    monkeypatch.setattr(pathway_engine.uniprot, "enzymes_in_pathway",
                        lambda pathway, taxon_id, **kw: list(_MEMBERS))
    monkeypatch.setattr(pathway_engine.uniprot, "catalytic_reactions",
                        lambda acc, client=None: list(_CATALYTIC_REACTIONS.get(acc, [])))
    monkeypatch.setattr(pathway_engine.rhea, "reaction_chebis",
                        lambda rhea_id, client=None: _REACTION_CHEBIS.get(rhea_id, ([], [])))
    monkeypatch.setattr(pathway_engine, "_rhea_idx", lambda: dict(_INDEX))
    monkeypatch.setattr(pathway_engine.chebi, "chebi_name",
                        lambda chebi_id, client=None: _NAMES.get(chebi_id))
    monkeypatch.setattr(pathway_engine.chebi, "chebi_smiles",
                        lambda chebi_id, client=None: None)  # index covers everything; never called


def test_resolve_pathway_enzyme_seed_orders_chs_before_chi(monkeypatch):
    _patch_happy_path(monkeypatch)
    out = pathway_engine.resolve_pathway(seed_accession="P41088")

    assert out["error"] is None
    assert out["source"] == "rhea"
    assert out["pathway"] == "flavonoid biosynthesis"
    assert out["organism"] == "Arabidopsis thaliana"
    assert out["seed_accession"] == "P41088"

    steps = out["steps"]
    assert len(steps) == 2
    assert steps[0]["substrate"]["chebi"] == "CHEBI:1"
    assert steps[0]["product"]["chebi"] == "CHEBI:3"
    assert steps[0]["substrate"]["name"] == "precursor"
    assert steps[0]["substrate"]["smiles"] == "C1"
    assert [e["accession"] for e in steps[0]["enzymes"]] == ["CHS1"]
    assert steps[0]["rhea_id"] == "RHEA:100"

    assert steps[1]["substrate"]["chebi"] == "CHEBI:3"
    assert steps[1]["product"]["chebi"] == "CHEBI:5"
    assert steps[1]["product"]["name"] == "naringenin"
    assert [e["accession"] for e in steps[1]["enzymes"]] == ["P41088"]
    assert steps[1]["rhea_id"] == "RHEA:200"

    # enzymes carry the fixed contract shape, including a UniProt URL
    enz = steps[1]["enzymes"][0]
    assert enz["name"] == "chalcone isomerase"
    assert enz["ec"] == "5.5.1.6"
    assert enz["url"] == "https://www.uniprot.org/uniprotkb/P41088/entry"


def test_resolve_pathway_no_pathway_annotation_is_honest_error(monkeypatch):
    monkeypatch.setattr(pathway_engine.uniprot, "pathway_annotation",
                        lambda acc, client=None: {"pathways": [], "taxon_id": None, "organism": None})
    out = pathway_engine.resolve_pathway(seed_accession="NOPATH")
    assert out["error"] is not None
    assert out["steps"] == []
    assert out["source"] == "rhea"
    assert out["seed_accession"] == "NOPATH"


def test_resolve_pathway_requires_a_seed():
    out = pathway_engine.resolve_pathway()
    assert out["error"] is not None
    assert out["steps"] == []


def test_resolve_pathway_molecule_seed_uses_first_pathway_annotated_candidate(monkeypatch):
    class _Acc:
        def __init__(self, v):
            self.value = v

    mode1_result = {"candidates": [
        {"accession": _Acc("NOPATH_CAND")},
        {"accession": _Acc("P41088")},
    ]}
    monkeypatch.setattr(pathway_engine, "run_mode1", lambda *a, **kw: mode1_result)
    _patch_happy_path(monkeypatch)
    out = pathway_engine.resolve_pathway(name="naringenin")
    assert out["error"] is None
    assert out["seed_accession"] == "P41088"
    assert len(out["steps"]) == 2


def test_resolve_pathway_molecule_seed_no_candidate_has_pathway_is_honest_error(monkeypatch):
    class _Acc:
        def __init__(self, v):
            self.value = v

    monkeypatch.setattr(pathway_engine, "run_mode1",
                        lambda *a, **kw: {"candidates": [{"accession": _Acc("NOPATH_CAND")}]})
    monkeypatch.setattr(pathway_engine.uniprot, "pathway_annotation",
                        lambda acc, client=None: {"pathways": [], "taxon_id": None, "organism": None})
    out = pathway_engine.resolve_pathway(name="some xenobiotic")
    assert out["error"] is not None
    assert out["steps"] == []


def test_collect_reaction_bag_ec_bridges_when_own_comment_has_no_rhea_xref(monkeypatch):
    """A member whose own catalytic-activity comment carries no Rhea xref (a generic
    ChEBI-class equation, e.g. real chalcone isomerase's "a chalcone = a flavanone.") is
    bridged via its EC to the first Rhea reaction whose BOTH sides are concrete (non-wildcard)
    structures -- mirroring core/mode2_discovery.py's existing EC-bridge convention."""
    monkeypatch.setattr(pathway_engine.uniprot, "catalytic_reactions",
                        lambda acc, client=None: [{"rhea_id": None, "equation": "a chalcone = a flavanone.",
                                                    "ec": "5.5.1.6"}])
    monkeypatch.setattr(pathway_engine.rhea, "reactions_for_ec",
                        lambda ec, client=None: ["RHEA:BAD", "RHEA:200"] if ec == "5.5.1.6" else [])

    def _chebis(rhea_id, client=None):
        return {"RHEA:BAD": (["CHEBI:9"], []),          # unresolvable product side -- must be skipped
                "RHEA:200": (["CHEBI:3"], ["CHEBI:5"])}.get(rhea_id, ([], []))
    monkeypatch.setattr(pathway_engine.rhea, "reaction_chebis", _chebis)
    monkeypatch.setattr(pathway_engine, "_rhea_idx", lambda: dict(_INDEX))
    monkeypatch.setattr(pathway_engine.chebi, "chebi_name", lambda cid, client=None: _NAMES.get(cid))
    monkeypatch.setattr(pathway_engine.chebi, "chebi_smiles", lambda cid, client=None: None)

    bag, errors = pathway_engine._collect_reaction_bag(
        [{"accession": "P41088", "protein_name": "chalcone isomerase", "ec": "5.5.1.6"}])
    assert errors == []
    assert len(bag) == 1
    assert bag[0]["rhea_id"] == "RHEA:200"
    assert bag[0]["substrates"][0]["chebi"] == "CHEBI:3"
    assert bag[0]["products"][0]["chebi"] == "CHEBI:5"
    assert bag[0]["enzymes"][0]["accession"] == "P41088"


# ---- Reactome Plan A + Rhea fallback -------------------------------------------------------
# A tiny synthetic 2-step Reactome-shaped Reaction bag -- already in the shared engine shape
# ordered_reactions() returns, so it feeds core.pathway.order_pathway exactly like the
# hand-assembled Rhea bag does. Reused across the Plan-A tests below.

_REACTOME_PATHWAYS = [{"stId": "R-TEST-1", "name": "Test biosynthesis"}]

_REACTOME_BAG = [
    {"rhea_id": "RHEA:900", "enzymes": [{"accession": "X", "name": "enzyme X", "ec": "1.1.1.1"}],
     "substrates": [{"chebi": "CHEBI:1", "name": "precursor", "smiles": "C1"}],
     "products": [{"chebi": "CHEBI:3", "name": "chalcone", "smiles": "C3"}]},
    {"rhea_id": "RHEA:901", "enzymes": [{"accession": "X", "name": "enzyme X", "ec": "1.1.1.1"}],
     "substrates": [{"chebi": "CHEBI:3", "name": "chalcone", "smiles": "C3"}],
     "products": [{"chebi": "CHEBI:5", "name": "naringenin", "smiles": "C5"}]},
]


def _patch_reactome_happy_path(monkeypatch, *, organism="Testia testis"):
    monkeypatch.setattr(pathway_engine.uniprot, "pathway_annotation",
                        lambda acc, client=None: {"pathways": [], "taxon_id": None,
                                                   "organism": organism})
    monkeypatch.setattr(pathway_engine.reactome, "pathways_for_uniprot",
                        lambda acc, species=None, client=None: list(_REACTOME_PATHWAYS))
    monkeypatch.setattr(pathway_engine.reactome, "ordered_reactions",
                        lambda stid, client=None: list(_REACTOME_BAG) if stid == "R-TEST-1" else [])


def test_resolve_pathway_prefers_reactome_when_available(monkeypatch):
    _patch_reactome_happy_path(monkeypatch)
    out = pathway_engine.resolve_pathway(seed_accession="X")

    assert out["error"] is None
    assert out["source"] == "reactome"
    assert out["pathway"] == "Test biosynthesis"
    assert out["organism"] == "Testia testis"
    assert out["seed_accession"] == "X"

    steps = out["steps"]
    assert len(steps) == 2
    assert steps[0]["substrate"]["chebi"] == "CHEBI:1"
    assert steps[0]["product"]["chebi"] == "CHEBI:3"
    assert steps[0]["rhea_id"] == "RHEA:900"
    assert [e["accession"] for e in steps[0]["enzymes"]] == ["X"]
    assert steps[1]["substrate"]["chebi"] == "CHEBI:3"
    assert steps[1]["product"]["chebi"] == "CHEBI:5"
    assert steps[1]["rhea_id"] == "RHEA:901"

    # enzymes still get normalized into the fixed contract shape (a UniProt URL added).
    enz = steps[0]["enzymes"][0]
    assert enz["url"] == "https://www.uniprot.org/uniprotkb/X/entry"


def test_resolve_pathway_falls_back_to_rhea_when_reactome_has_no_pathway(monkeypatch):
    # the autouse fixture already makes reactome.pathways_for_uniprot return [] -- assert the
    # engine falls through to the (unchanged) Rhea path rather than reporting an error.
    _patch_happy_path(monkeypatch)
    out = pathway_engine.resolve_pathway(seed_accession="P41088")
    assert out["error"] is None
    assert out["source"] == "rhea"
    assert len(out["steps"]) == 2


def test_resolve_pathway_falls_back_to_rhea_when_reactome_ordered_reactions_is_empty(monkeypatch):
    monkeypatch.setattr(pathway_engine.reactome, "pathways_for_uniprot",
                        lambda acc, species=None, client=None: list(_REACTOME_PATHWAYS))
    monkeypatch.setattr(pathway_engine.reactome, "ordered_reactions",
                        lambda stid, client=None: [])   # a pathway mapping exists, but no steps
    _patch_happy_path(monkeypatch)
    out = pathway_engine.resolve_pathway(seed_accession="P41088")
    assert out["error"] is None
    assert out["source"] == "rhea"
    assert len(out["steps"]) == 2


def test_resolve_pathway_falls_back_to_rhea_when_reactome_transport_error(monkeypatch):
    def boom(acc, species=None, client=None):
        raise httpx.ConnectError("down")
    monkeypatch.setattr(pathway_engine.reactome, "pathways_for_uniprot", boom)
    _patch_happy_path(monkeypatch)
    out = pathway_engine.resolve_pathway(seed_accession="P41088")
    assert out["error"] is None
    assert out["source"] == "rhea"
    assert len(out["steps"]) == 2


_REACTOME_BAG_UNCLEAN = [
    # a single multi-substrate/multi-product reaction: 2 backbone substrates + 2 backbone
    # products is neither the (1,1) clean-edge shape nor the (0,1) source-half-edge shape, so
    # order_pathway routes it to "unclean" and produces ZERO backbone steps -- a non-empty
    # Reactome reaction bag that still yields nothing to chain.
    {"rhea_id": "RHEA:999", "enzymes": [{"accession": "X", "name": "enzyme X", "ec": "1.1.1.1"}],
     "substrates": [{"chebi": "CHEBI:1", "name": "precursor", "smiles": "C1"},
                    {"chebi": "CHEBI:2", "name": "co-substrate", "smiles": "C2"}],
     "products": [{"chebi": "CHEBI:3", "name": "chalcone", "smiles": "C3"},
                  {"chebi": "CHEBI:4", "name": "byproduct", "smiles": "C4"}]},
]


def test_resolve_pathway_falls_back_to_rhea_when_reactome_yields_zero_backbone_steps(monkeypatch):
    """A non-empty Reactome reaction bag that order_pathway reduces to zero backbone steps
    must NOT be reported as a successful (empty) Reactome result -- it should fall through to
    Rhea just like an empty raw bag or a transport failure does."""
    monkeypatch.setattr(pathway_engine.reactome, "pathways_for_uniprot",
                        lambda acc, species=None, client=None: list(_REACTOME_PATHWAYS))
    monkeypatch.setattr(pathway_engine.reactome, "ordered_reactions",
                        lambda stid, client=None: list(_REACTOME_BAG_UNCLEAN) if stid == "R-TEST-1" else [])
    _patch_happy_path(monkeypatch)
    out = pathway_engine.resolve_pathway(seed_accession="P41088")
    assert out["error"] is None
    assert out["source"] == "rhea"
    assert len(out["steps"]) == 2


def test_resolve_pathway_falls_back_to_rhea_when_reactome_ordered_reactions_raises(monkeypatch):
    monkeypatch.setattr(pathway_engine.reactome, "pathways_for_uniprot",
                        lambda acc, species=None, client=None: list(_REACTOME_PATHWAYS))

    def boom(stid, client=None):
        raise httpx.ConnectError("down")
    monkeypatch.setattr(pathway_engine.reactome, "ordered_reactions", boom)
    _patch_happy_path(monkeypatch)
    out = pathway_engine.resolve_pathway(seed_accession="P41088")
    assert out["error"] is None
    assert out["source"] == "rhea"
    assert len(out["steps"]) == 2


def test_resolve_pathway_reactome_pathway_selection_prefers_name_match(monkeypatch):
    """When a seed accession maps to several Reactome pathways, the one whose name matches
    the seed's own UniProt PATHWAY-comment leaf term is picked over an earlier-listed,
    unrelated one (e.g. a disease-variant pathway Reactome also maps the accession to)."""
    monkeypatch.setattr(pathway_engine.uniprot, "pathway_annotation",
                        lambda acc, client=None: {"pathways": ["flavonoid biosynthesis"],
                                                   "taxon_id": "3702", "organism": "Arabidopsis thaliana"})
    monkeypatch.setattr(pathway_engine.reactome, "pathways_for_uniprot",
                        lambda acc, species=None, client=None: [
                            {"stId": "R-TEST-UNRELATED", "name": "Defective X causes disease Y"},
                            {"stId": "R-TEST-1", "name": "Flavonoid biosynthesis"},
                        ])
    monkeypatch.setattr(pathway_engine.reactome, "ordered_reactions",
                        lambda stid, client=None: list(_REACTOME_BAG) if stid == "R-TEST-1" else [])
    out = pathway_engine.resolve_pathway(seed_accession="X")
    assert out["source"] == "reactome"
    assert out["pathway"] == "Flavonoid biosynthesis"


# ---- worker -------------------------------------------------------------------------------

class FakeHandle:
    def __init__(self):
        self.result = None
        self.progress = None

    def set_result(self, r):
        self.result = r

    def set_progress(self, done, total):
        self.progress = (done, total)


def test_pathway_worker_carries_the_contract(monkeypatch):
    _patch_happy_path(monkeypatch)
    h = FakeHandle()
    workers.pathway_worker(h, accession="P41088")
    assert h.result["error"] is None
    assert h.result["source"] == "rhea"
    assert len(h.result["steps"]) == 2
    assert h.progress == (1, 1)


def test_pathway_worker_top_level_failure_is_contained(monkeypatch):
    def boom(seed_accession=None, name=None, smiles=None):
        raise RuntimeError("kaboom")
    monkeypatch.setattr(workers.pathway_engine, "resolve_pathway", boom)
    h = FakeHandle()
    workers.pathway_worker(h, accession="P41088")
    assert "error" in h.result
    assert "kaboom" in h.result["error"]
    assert h.progress == (1, 1)
