"""Live validation gate for the pathway engine (Task 3 + 3b Rhea path; Task 8 adds Reactome as
Plan A -- see the glycolysis test below, now grounded via Reactome). Hits real UniProt/Rhea/
ChEBI/Reactome. Run: python -m pytest tests/test_pathway_validation.py -v -m live

These tests assert what live retrieval + core.pathway.order_pathway ACTUALLY produce on two
real pathways (Arabidopsis flavonoid biosynthesis via chalcone isomerase P41088; human
glycolysis via GAPDH P04406) -- not an idealized result. Every identifier asserted below
(RHEA:79891, ChEBI names/ids, enzyme accessions) was retrieved live during this task's own
development session and is reproduced here as a grounded regression check, per THE ONE RULE
("fetch it, or leave a TODO" -- these were fetched, not recalled).

TASK-3b FIX (structure-based chaining + structural cofactor filter) -- measured before/after:

  * FLAVONOID (P41088): BEFORE the fix the main chain was a single incidental edge
    (3'-unsubstituted flavone -> 3'-hydroxyflavonoid) -- chalcone synthase's condensation was
    set aside as multi-substrate (malonyl-CoA + coumaroyl-CoA below the degree threshold), and
    chalcone isomerase's chalcone -> naringenin edge lost the tie-break into an unexposed bucket.
    AFTER: the CoA cofactors are stripped structurally, so CHS reduces to a clean de-novo entry
    producing the chalcone, and the chain is the 2-step CHS -> CHI money shot:
        (de-novo) -> 2',4,4',6'-tetrahydroxychalcone -> (S)-naringenin.

  * GLYCOLYSIS (P04406): BEFORE the fix the main chain was 2 steps
    (glucose-6-P -> fructose-6-P -> fructose-1,6-bisP). AFTER: 3 steps, extending BACK to free
    glucose -- the anomer bridge (D-glucopyranose 6-phosphate CHEBI:61548 and alpha-D-glucose
    6-phosphate CHEBI:58225 are the SAME compound, different ChEBI ids, now linked on their
    shared InChIKey connectivity block):
        D-glucopyranose -> [glucose-6-P forms] -> fructose-6-P -> fructose-1,6-bisP.
    It still does NOT reach pyruvate from the Rhea bag alone: aldolase's fructose-1,6-bisP ->
    DHAP + G3P is a genuine 1-substrate/2-product split (honestly non-linear), and the lower
    (G3P -> ... -> PEP -> pyruvate) segment is a separate connected piece in this reviewed-human
    bag -- both surfaced honestly in `branches`/`notes`, never bridged. Reactome (a later task)
    covers the full marquee glucose->pyruvate chain. See task-3b-report.md."""
from __future__ import annotations

import pytest

from katalistseek.core.pathway import _participant_key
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
def test_resolve_pathway_live_flavonoid_arabidopsis_chi_money_shot():
    """Full engine run, enzyme seed = Arabidopsis chalcone isomerase (P41088). AFTER task-3b the
    main chain is the 2-step CHS -> CHI money shot: chalcone synthase (its two acyl-CoA substrates
    filtered as currency -> a de-novo entry producing the chalcone) feeding chalcone isomerase
    (chalcone -> (S)-naringenin, EC-bridged). BEFORE the fix this was a single incidental edge."""
    out = resolve_pathway(seed_accession="P41088")
    assert out["error"] is None
    assert out["source"] == "rhea"
    assert out["pathway"] == "flavonoid biosynthesis"
    assert "Arabidopsis" in (out["organism"] or "")
    assert out["seed_accession"] == "P41088"

    steps = out["steps"]
    # AFTER: fuller chain -- 2 steps (was 1 incidental edge before the CoA cofactor filter).
    assert len(steps) == 2, f"expected the 2-step CHS->CHI money shot, got: {steps}"

    # Step 1: chalcone synthase as a de-novo entry (both acyl-CoAs are currency) -> the chalcone.
    chs = steps[0]
    assert chs["substrate"] is None, "CHS is a de-novo entry: its only backbone participant is the product"
    assert "chalcone" in chs["product"]["name"].lower()
    assert chs["product"]["chebi"] == "CHEBI:15413"       # 2',4,4',6'-tetrahydroxychalcone (live)
    assert chs["enzymes"] and all(e["accession"] for e in chs["enzymes"])

    # Step 2: chalcone isomerase (the seed) -- chalcone -> (S)-naringenin.
    chi = steps[1]
    assert chi["substrate"]["chebi"] == "CHEBI:15413"
    assert "naringenin" in chi["product"]["name"].lower()
    assert chi["product"]["chebi"] == "CHEBI:17846"       # (S)-naringenin (live)
    assert "P41088" in {e["accession"] for e in chi["enzymes"]}

    # consecutive steps connect on the shared connectivity block (here the same chalcone).
    assert _participant_key(steps[0]["product"]) == _participant_key(steps[1]["substrate"])
    # both joins are EXACT (same ChEBI on both sides -- the chalcone is CHEBI:15413 either way):
    # no structural bridge is fabricated here, so no step is inferred.
    assert [s["link"] for s in steps] == ["exact", "exact"]
    assert "bridged by structure" not in out["notes"].lower()

    # every step carries a grounded, correctly-shaped enzyme list with a UniProt URL.
    for s in steps:
        assert s["enzymes"]
        for e in s["enzymes"]:
            assert e["accession"]
            assert e["url"] == f"https://www.uniprot.org/uniprotkb/{e['accession']}/entry"

    # branches are now surfaced through the contract (side-edges that fell off the main chain).
    assert isinstance(out["branches"], list) and out["branches"]


@pytest.mark.live
def test_resolve_pathway_live_glycolysis_human_gapdh_orders_correctly():
    """Full engine run, enzyme seed = human GAPDH (P04406). GAPDH's own live UniProt PATHWAY
    text is UniPathway step-annotated ("...pyruvate from D-glyceraldehyde 3-phosphate: step
    1/5") -- this test also live-confirms the _pathway_leaf fix (uniprot.py) degroups the
    family to "glycolysis" (not the enzyme-specific step description) end to end.

    TASK-8 UPDATE -- Reactome is now Plan A and DOES map P04406 (unlike Arabidopsis CHI below),
    so this test now exercises the Reactome path, not the Rhea fallback (see
    test_resolve_pathway_live_flavonoid_arabidopsis_chi_money_shot below for that).

    MEASURED RESULT (this session, live, no 429s hit): source == "reactome", pathway ==
    "Glycolysis", organism == "Homo sapiens", and the ~28-event Reactome 'Glycolysis'
    containedEvents bag (regulatory PFKFB1 phosphorylation cycles, GCK:GCKR complex
    translocation, and a glucosamine-6-P crossover all included, per the client's own honest
    "not this client's job to filter regulatory-vs-backbone" contract) orders into a 6-step
    main chain -- MORE steps than the Rhea-only 3-step result (the old Rhea bag's clean-edge
    walk topped out at glucose -> ... -> fructose-1,6-bisphosphate; this session's actual
    6-step Reactome chain, all "exact" links):
        glycerone phosphate(2-) -> D-glyceraldehyde 3-phosphate(2-) [TPI1, RHEA:18587]
        -> 3-phosphonato-D-glyceroyl phosphate(4-) [GAPDH/GAPDHS, RHEA:10301]
        -> 3-phosphonato-D-glycerate(3-) [PGK1/PGK2, RHEA:14803]
        -> 2-phosphonato-D-glycerate(3-) [PGAM1/PGAM2, RHEA:15903]
        -> phosphonatoenolpyruvate [ENO1/ENO2/ENO3/ENO4, RHEA:10165]
        -> pyruvate [PKM/PKLR, RHEA:18159]
    i.e. the LOWER glycolytic segment (triose-phosphate -> pyruvate), reaching all the way to
    pyruvate for the first time (the Rhea-only bag never did). The UPPER segment (free glucose
    -> ... -> fructose-1,6-bisphosphate) is present in the bag too but lands in `branches`, not
    the main chain, because aldolase's fructose-1,6-bisP -> DHAP + G3P is still a genuine 1->2
    split (same honest limit as the Rhea path: a clean single-substrate/single-product edge
    graph can't fuse a 1->2 split into one continuous walk) -- `order_pathway` correctly picks
    the LONGER of the two resulting connected segments as the main chain and honestly reports
    the other (11 disconnected reactions + 5 set-aside multi-participant reactions, including
    that aldolase split) in `branches`/`notes`. Nothing here is invented -- this is what
    Reactome's own curated event graph plus the existing backbone/cofactor filter produced."""
    out = resolve_pathway(seed_accession="P04406")
    assert out["error"] is None
    assert out["source"] == "reactome"
    assert out["pathway"] == "Glycolysis"
    assert "sapiens" in (out["organism"] or "").lower()
    assert out["seed_accession"] == "P04406"

    steps = out["steps"]
    # MORE steps than the Rhea-only 3-step result -- the whole point of Plan A.
    assert len(steps) > 3, f"expected a fuller chain than the 3-step Rhea-only result, got: {steps}"

    # consecutive steps connect on the shared connectivity block (same contract as the Rhea path).
    for a, b in zip(steps, steps[1:]):
        assert _participant_key(a["product"]) == _participant_key(b["substrate"]), (a, b)

    # GAPDH itself (the seed) is grounded on its own step, correctly oriented (G3P -> 1,3-BPG).
    all_accessions = {e["accession"] for s in steps for e in s["enzymes"]}
    assert "P04406" in all_accessions

    # Directional biology sense, from LIVE Reactome/ChEBI names (not hardcoded ids): the chain
    # now reaches all the way to pyruvate -- something the Rhea-only bag never managed (the
    # aldolase 1->2 split always separated the lower segment as an honest disconnected piece).
    last_prod_name = steps[-1]["product"]["name"].lower()
    assert "pyruvate" in last_prod_name

    # branches are surfaced through the contract (the upper glucose->F1,6BP segment, plus
    # regulatory side-loops Reactome's containedEvents includes, land here -- never silently
    # dropped nor fused into a chain the data doesn't support).
    assert isinstance(out["branches"], list) and out["branches"]
