from katalistseek.benchmark import runner as R
from katalistseek.benchmark.corpus import Molecule


def _entry(cid, *, producing, prod, sub, core=0.9, analogue_only=None):
    from katalistseek.provenance import Claim, Provenance
    return {"analog": Claim(cid, "grounded", Provenance("COCONUT", cid, f"u/{cid}", "t")),
            "analog_smiles": "c1ccccc1", "analog_name": cid, "core_fraction": core,
            "delta": {"core_fraction": core, "target_only": ["O"], "analogue_only": analogue_only or []},
            "oligomer": {"drop": False}, "grounded": True, "chebi_ids": ["CHEBI:1"],
            "appears_as_product": prod, "appears_as_substrate": sub,
            "producing": [{"rhea_id": "RHEA:1"}] if producing else [], "candidates": [], "retrieval_errors": []}


def test_deterministic_cells_product_homologue():
    cells = R.deterministic_cells(_entry("A", producing=True, prod=True, sub=False))
    assert cells["oligomer_drop"] is False and cells["grounded"] is True
    assert cells["appears_as_product"] is True and cells["appears_as_substrate"] is False
    assert cells["role"] in ("product_sibling", "both")
    assert cells["bucket"] == "product_homologue"


def test_deterministic_cells_substrate_homologue():
    # substructure (analogue_only empty) + no producing + not a product sibling -> substrate bucket
    cells = R.deterministic_cells(_entry("B", producing=False, prod=False, sub=True))
    assert cells["role"] in ("substrate", "both")
    assert cells["bucket"] == "substrate_homologue"


def test_deterministic_cells_grid_when_neither():
    # not substrate-eligible (analogue bigger), not product -> grid
    cells = R.deterministic_cells(_entry("C", producing=False, prod=False, sub=False,
                                         analogue_only=["C", "C"]))
    assert cells["bucket"] == "grid"


def test_resolve_entries_runs_run_one_route_for_grid(monkeypatch):
    import katalistseek.benchmark.runner as _R
    pinned = {"id": "G1", "smiles": "c1ccccc1", "name": "gridmol"}
    grid_entry = {"analog": type("C", (), {"value": "G1"})(), "analog_smiles": "c1ccccc1",
                  "analog_name": "gridmol", "core_fraction": 0.7,
                  "delta": {"core_fraction": 0.7, "target_only": [], "analogue_only": []},
                  "oligomer": {"drop": False}, "grounded": True, "chebi_ids": ["CHEBI:9"]}
    monkeypatch.setattr(_R, "discover_routes", lambda t, **k: {
        "routes": [], "substrate_only": [], "grid": [grid_entry], "refused": False, "message": "m"})
    called = {"n": 0}
    def fake_run_one(e, t, **k):
        called["n"] += 1
        return dict(e, appears_as_product=True, appears_as_substrate=False,
                    producing=[{"rhea_id": "RHEA:9"}], candidates=[], retrieval_errors=[])
    monkeypatch.setattr(_R, "run_one_route", fake_run_one)
    mol = Molecule(name="t", smiles="Oc1ccccc1", analogues=[pinned])
    entries = _R.resolve_entries(mol, client=None, index={})
    assert called["n"] == 1                              # grid entry pulled through run_one_route
    assert entries["G1"]["appears_as_product"] is True
