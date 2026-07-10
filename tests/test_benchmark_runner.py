from katalistseek.benchmark import runner as R
from katalistseek.benchmark.corpus import Molecule


def _index_with_smiles():
    return {"provenance": {"source": "Rhea", "record_id": "Rhea:release-1",
                           "url": "https://ftp.expasy.org/x", "retrieved_at": "t"},
            "chebi_smiles": {"CHEBI:SUB": "c1ccccc1O"}}   # phenol -> tanimoto-close to "c1ccccc1"


def _entry(cid, *, producing, prod, sub, core=0.9, analogue_only=None, left_chebis=None):
    from katalistseek.provenance import Claim, Provenance
    producing_matches = ([{"rhea_id": "RHEA:1", "direction": "produces",
                          "left_chebis": left_chebis or set()}] if producing else [])
    return {"analog": Claim(cid, "grounded", Provenance("COCONUT", cid, f"u/{cid}", "t")),
            "analog_smiles": "c1ccccc1", "analog_name": cid, "core_fraction": core,
            "delta": {"core_fraction": core, "target_only": ["O"], "analogue_only": analogue_only or []},
            "oligomer": {"drop": False}, "grounded": True, "chebi_ids": ["CHEBI:1"],
            "appears_as_product": prod, "appears_as_substrate": sub,
            "producing": producing_matches, "candidates": [], "retrieval_errors": []}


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


def test_deterministic_cells_reaction_compat_signals_when_substrate_resolvable():
    # producing reaction with a left_chebi resolvable via the index -> both signal cells are bools
    e = _entry("A", producing=True, prod=True, sub=False, left_chebis={"CHEBI:SUB"})
    cells = R.deterministic_cells(e, target_smiles="c1ccccc1O", index=_index_with_smiles())
    assert cells["reaction_centre_overlap"] in (True, False)
    assert cells["delta_direction_peak"] in (True, False)
    assert isinstance(cells["reaction_centre_overlap"], bool)
    assert isinstance(cells["delta_direction_peak"], bool)


def test_deterministic_cells_reaction_compat_blank_when_no_producing_reaction():
    # no producing reaction at all -> no representative match -> no S -> BLANK, never guessed
    e = _entry("B", producing=False, prod=False, sub=True)
    cells = R.deterministic_cells(e, target_smiles="c1ccccc1O", index=_index_with_smiles())
    assert cells["reaction_centre_overlap"] == ""
    assert cells["delta_direction_peak"] == ""


def test_deterministic_cells_reaction_compat_blank_when_substrate_unresolvable():
    # producing reaction present but left_chebis don't resolve to a concrete structure -> BLANK
    e = _entry("D", producing=True, prod=True, sub=False, left_chebis={"CHEBI:NOPE"})
    cells = R.deterministic_cells(e, target_smiles="c1ccccc1O", index=_index_with_smiles())
    assert cells["reaction_centre_overlap"] == ""
    assert cells["delta_direction_peak"] == ""


def test_deterministic_cells_reaction_compat_blank_when_no_target_smiles_or_index():
    # deterministic_cells called without target_smiles/index (legacy call site) -> BLANK, no crash
    e = _entry("A", producing=True, prod=True, sub=False, left_chebis={"CHEBI:SUB"})
    cells = R.deterministic_cells(e)
    assert cells["reaction_centre_overlap"] == ""
    assert cells["delta_direction_peak"] == ""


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


class _PipelineLLM:
    """Answers all three discovery tools so classify_and_reason completes on pinned routes."""
    backend = "ollama"; model = "stub"
    def respond(self, system, messages, tools, **k):
        name = tools[0]["name"]
        if name == "assess_reaction_compatibility":
            return {"stop_reason": "tool_use", "content": [{"type": "tool_use", "name": name,
                "input": {"compatible": "compatible", "confidence": "high", "rationale": "compatible"}}]}
        if name == "rank_reactions":
            res = [{"index": 0, "tier": "on_pathway_biosynthesis", "role": "x", "rationale": "r", "on_pathway": True}]
        elif name == "assess_transfer":
            res = [{"index": 0, "feasible": "plausible", "confidence": "medium", "rationale": "room", "pocket_features": "cleft"}]
        else:  # classify_transformations
            res = [{"index": 0, "direction": "target_is_product", "reaction_class": "methylation",
                    "rationale": "adds methyl", "one_step": True}]
        return {"stop_reason": "tool_use", "content": [{"type": "tool_use", "name": name, "input": {"results": res}}]}


def test_actual_rows_deterministic_only_when_no_llm(monkeypatch):
    import katalistseek.benchmark.runner as _R
    e = _entry("A", producing=True, prod=True, sub=False)
    monkeypatch.setattr(_R, "resolve_entries", lambda m, **k: {"A": e})
    mol = Molecule(name="t", smiles="Oc1ccccc1", analogues=[{"id": "A", "smiles": "c1ccccc1", "name": "A"}])
    rows = _R.actual_rows(mol, client=None, llm=None)
    # _entry's default delta (analogue_only=[], core=0.9) is both a product sibling AND
    # substrate-eligible -> classify_analog_role returns "both" (see test_deterministic_cells_*
    # in this file, which already tolerates "product_sibling" or "both" for the same fixture).
    assert rows[0]["role"] in ("product_sibling", "both") and rows[0]["bucket"] == "product_homologue"
    assert rows[0]["relevance_tier"] == "" and rows[0]["transfer_feasible"] == ""   # LLM band blank
    assert rows[0]["reaction_compatible"] == ""                                     # LLM band blank


def test_actual_rows_fills_llm_band_for_product_route(monkeypatch):
    import katalistseek.benchmark.runner as _R
    import katalistseek.core.discovery as _D
    # product route with a candidate so classify_and_reason reaches relevance + transfer
    from katalistseek.provenance import Claim, Provenance
    route = _entry("A", producing=True, prod=True, sub=False)
    route["producing"] = [{"rhea_id": "RHEA:1", "direction": "produces", "left_chebis": {"CHEBI:S"}}]
    route["candidates"] = [{"accession": Claim("E1", "grounded", Provenance("UniProt", "E1", "u", "t")),
                            "rhea_id": "RHEA:1", "protein_name": "p", "reviewed": True}]
    monkeypatch.setattr(_R, "resolve_entries", lambda m, **k: {"A": route})
    # keep pockets/substrate offline
    monkeypatch.setattr(_D, "resolve_representative_pockets",
        lambda c, **k: [{"ec": "5.5.1.6", "representative": "E1", "protein_name": "p",
                         "members": [{"accession": "E1", "protein_name": "p", "reviewed": True}],
                         "pocket": type("P", (), {"tier": "grounded", "residues": []})()}])
    monkeypatch.setattr(_D, "resolve_native_substrate",
        lambda match, s, idx: {"smiles": "c1ccccc1", "chebi": "CHEBI:S", "provenance": Provenance("Rhea", "r", "u", "t")})
    mol = Molecule(name="t", smiles="Oc1ccccc1", analogues=[{"id": "A", "smiles": "c1ccccc1", "name": "A"}])
    rows = _R.actual_rows(mol, client=None, llm=_PipelineLLM(), index={})
    assert rows[0]["relevance_tier"] == "on_pathway_biosynthesis"
    assert rows[0]["transfer_feasible"] == "plausible"
    assert rows[0]["reaction_compatible"] == "compatible"   # from the top class's reaction_compat


def test_llm_cells_reaction_compatible_blank_for_substrate_route(monkeypatch):
    import katalistseek.benchmark.runner as _R
    # substrate-only route (no producing reaction) -> classify_and_reason routes it to
    # substrate_homologue, which has no `classes`/`reaction_compat` at all -> blank, not guessed.
    route = _entry("B", producing=False, prod=False, sub=True)
    entries = {"B": route}
    mol = Molecule(name="t", smiles="Oc1ccccc1", analogues=[{"id": "B", "smiles": "c1ccccc1", "name": "B"}])
    cells = _R.llm_cells(entries, mol, llm=_PipelineLLM(), client=None, index={})
    assert cells["B"]["reaction_compatible"] == ""


def test_resolve_entries_preserves_grounded_for_auto_routed(monkeypatch):
    # regression: run_one_route drops `grounded`/`oligomer`; discover_routes only auto-processes
    # grounded, non-oligomer analogues, so a routed entry must resolve as grounded=True.
    import katalistseek.benchmark.runner as _R
    routed = {"analog": type("C", (), {"value": "R1"})(), "analog_smiles": "c1ccccc1",
              "analog_name": "routed", "core_fraction": 0.9,
              "delta": {"core_fraction": 0.9, "target_only": ["O"], "analogue_only": []},
              "appears_as_product": True, "appears_as_substrate": False,
              "producing": [{"rhea_id": "RHEA:1"}], "candidates": [], "chebi_ids": ["CHEBI:1"]}
    monkeypatch.setattr(_R, "discover_routes", lambda t, **k: {
        "routes": [routed], "substrate_only": [], "grid": [], "refused": False, "message": "m"})
    from katalistseek.benchmark.corpus import Molecule
    mol = Molecule(name="t", smiles="Oc1ccccc1", analogues=[{"id": "R1", "smiles": "c1ccccc1", "name": "routed"}])
    entries = _R.resolve_entries(mol, client=None, index={})
    cells = _R.deterministic_cells(entries["R1"])
    assert cells["grounded"] is True and cells["oligomer_drop"] is False
