"""Live validation gate for the Rhea-path pathway engine (Task 3). Hits real UniProt/Rhea/
ChEBI. Run: python -m pytest tests/test_pathway_validation.py -v -m live

These tests assert what live retrieval + core.pathway.order_pathway ACTUALLY produce on two
real pathways (Arabidopsis flavonoid biosynthesis via chalcone isomerase P41088; human
glycolysis via GAPDH P04406) -- not an idealized result. Every identifier asserted below
(RHEA:79891, ChEBI names/ids, enzyme accessions) was retrieved live during this task's own
development session and is reproduced here as a grounded regression check, per THE ONE RULE
("fetch it, or leave a TODO" -- these were fetched, not recalled).

MEASURED FINDING (see task-3-report.md for the full diagnostic): on this narrow, single-
organism, reviewed-only slice, chalcone synthase's condensation step (2 substrates: malonyl-
CoA + coumaroyl-CoA) never reduces to a clean backbone edge -- CoA/malonyl-CoA appear in only
ONE reaction of the ~9-reaction flavonoid bag, far below order_pathway's degree-based currency
threshold, which is calibrated for larger bags. Chalcone isomerase's own reaction (EC-bridged,
since its UniProt comment carries no Rhea xref) IS grounded correctly-directed, but is not
guaranteed to win the tie-break into the exposed `steps` list among several other single-edge
candidates, and `resolve_pathway`'s fixed contract does not expose the `branches` bucket where
a losing-but-real edge lands. So the CHS-then-CHI two-step "money shot" ordering does NOT
reliably appear in `steps`; what IS reliably and honestly verified below is (a) the wiring runs
error-free on live data, (b) whatever chain does emerge is self-consistent and correctly
grounded, and (c) the EC-bridge grounds CHI's own reaction correctly, in isolation, regardless
of the tie-break."""
from __future__ import annotations

import pytest

from katalistseek.core.pathway_engine import _collect_reaction_bag, resolve_pathway


@pytest.mark.live
def test_ec_bridge_grounds_chi_reaction_correctly_oriented():
    """Focused live check of the EC-bridge fallback in isolation (independent of pathway
    member retrieval / tie-break luck). CHI's own UniProt comment (P41088) carries NO Rhea
    xref -- "a chalcone = a flavanone." -- so grounding it requires EC 5.5.1.6 -> Rhea. Live-
    retrieved during this session: rhea.reactions_for_ec("5.5.1.6") == ["RHEA:79891",
    "RHEA:80007"]; RHEA:79891 is the concrete (non-wildcard) naringenin-chalcone -> naringenin
    reaction, RHEA:80007 is a generic-ChEBI-class pair the concreteness filter must reject."""
    bag, errors = _collect_reaction_bag([
        {"accession": "P41088", "protein_name": "Chalcone--flavanone isomerase 1",
         "ec": "5.5.1.6", "gene": "TT5"},
    ])
    assert errors == []
    assert len(bag) == 1
    rxn = bag[0]
    assert rxn["rhea_id"] == "RHEA:79891"
    assert len(rxn["substrates"]) == 1 and len(rxn["products"]) == 1
    assert "chalcone" in rxn["substrates"][0]["name"].lower()
    assert rxn["substrates"][0]["smiles"]
    assert "naringenin" in rxn["products"][0]["name"].lower()
    assert rxn["products"][0]["smiles"]
    assert rxn["enzymes"] == [{"accession": "P41088",
                               "name": "Chalcone--flavanone isomerase 1", "ec": "5.5.1.6"}]


@pytest.mark.live
def test_resolve_pathway_live_flavonoid_arabidopsis_chi():
    """Full engine run, enzyme seed = Arabidopsis chalcone isomerase (P41088). Validates the
    end-to-end wiring on real data: pathway_annotation -> enzymes_in_pathway -> per-member
    catalytic_reactions (+ EC-bridge) -> reaction_chebis -> order_pathway -> contract. See the
    module docstring for why CHS/CHI ordering specifically is not asserted here."""
    out = resolve_pathway(seed_accession="P41088")
    assert out["error"] is None
    assert out["source"] == "rhea"
    assert out["pathway"] == "flavonoid biosynthesis"
    assert "Arabidopsis" in (out["organism"] or "")
    assert out["seed_accession"] == "P41088"

    steps = out["steps"]
    assert steps, "expected at least one grounded ordered step"
    # ORDER holds for whatever chain emerged: each step's product feeds the next step's substrate.
    for a, b in zip(steps, steps[1:]):
        assert a["product"]["chebi"] == b["substrate"]["chebi"]
    # every step carries a grounded, non-empty, correctly-shaped enzyme list
    for s in steps:
        assert s["enzymes"]
        for e in s["enzymes"]:
            assert e["accession"]
            assert e["url"] == f"https://www.uniprot.org/uniprotkb/{e['accession']}/entry"


@pytest.mark.live
def test_resolve_pathway_live_glycolysis_human_gapdh_orders_correctly():
    """Full engine run, enzyme seed = human GAPDH (P04406). GAPDH's own live UniProt PATHWAY
    text is UniPathway step-annotated ("...pyruvate from D-glyceraldehyde 3-phosphate: step
    1/5") -- this test also live-confirms the _pathway_leaf fix (uniprot.py) actually degroups
    the family to "glycolysis" (not the enzyme-specific step description) end to end.

    MEASURED RESULT: the ~24-member reviewed-human 'glycolysis' bag orders into a 2-step
    chain -- glucose-6-phosphate -> fructose-6-phosphate -> fructose-1,6-bisphosphate (the
    phosphoglucose-isomerase-then-phosphofructokinase segment of real glycolysis), correctly
    directed. It does not extend back to glucose (hexokinase's product is a differently-
    curated glucopyranose ChEBI form per reaction -- a real ChEBI-granularity gap, not an
    invented link) or forward to pyruvate (aldolase's 1-substrate/2-product split is honestly
    non-linear; NAD/NADH, used by only the single GAPDH reaction in this bag, fall below
    order_pathway's degree-based currency threshold). See task-3-report.md."""
    out = resolve_pathway(seed_accession="P04406")
    assert out["error"] is None
    assert out["source"] == "rhea"
    assert out["pathway"] == "glycolysis"
    assert "sapiens" in (out["organism"] or "").lower()
    assert out["seed_accession"] == "P04406"

    steps = out["steps"]
    assert len(steps) >= 2, f"expected a multi-step ordered chain, got: {steps}"
    # ORDER: consecutive steps connect (this is what the validation gate is FOR).
    for a, b in zip(steps, steps[1:]):
        assert a["product"]["chebi"] == b["substrate"]["chebi"]

    # Directional biology sense, from LIVE ChEBI names (not hardcoded ids): the chain starts
    # at a plain hexose-6-phosphate and ends at the 1,6-bisphosphate two steps later.
    first_sub_name = steps[0]["substrate"]["name"].lower()
    last_prod_name = steps[-1]["product"]["name"].lower()
    assert "6-phosphate" in first_sub_name and "bisphosphate" not in first_sub_name
    assert "bisphosphate" in last_prod_name

    # Grounded enzyme: glucose-6-phosphate isomerase (P06744), live-retrieved this session.
    first_step_accessions = {e["accession"] for e in steps[0]["enzymes"]}
    assert "P06744" in first_step_accessions
