"""Money-shot eval (deterministic half of the 2-case honesty harness): given the
naringenin Mode-1 shape, the on-pathway isomerization must rank above the incidental
glucoside hydrolysis, and the correct enzymes must sit under each. The refusal control
(ethyl 4-oxocyclohexanecarboxylate) is exercised by the Mode-1 refusal tests."""
from katalistseek.core import relevance as R
from katalistseek.provenance import Claim, Provenance


def _cand(acc, name, rhea_id, ec, reviewed, organism):
    prov = Provenance("UniProt", acc, f"https://www.uniprot.org/uniprotkb/{acc}/entry", "t")
    ec_prov = Provenance("Rhea", rhea_id, f"https://www.rhea-db.org/rhea/{rhea_id.split(':')[-1]}", "t")
    return {"accession": Claim(acc, "grounded", prov), "protein_name": name,
            "ec": Claim(ec, "grounded", ec_prov) if ec else None, "organism": organism,
            "reviewed": reviewed, "rhea_id": rhea_id, "rhea_url": ec_prov.url,
            "reaction_ec": Claim(ec or "?", "grounded", ec_prov),
            "reaction_equation": ("a chalcone = a flavanone" if rhea_id == "RHEA:79891"
                                  else "naringenin 7-O-beta-D-glucoside + H2O = naringenin + D-glucose"),
            "grounding": "ec" if rhea_id == "RHEA:79891" else "rhea-reaction"}


NARINGENIN = {"target": "naringenin",
    "smiles": Claim("C1[C@H](OC2=CC(=CC(=C2C1=O)O)O)C3=CC=C(C=C3)O", "grounded",
                    Provenance("PubChem", "CID:439246", "https://pubchem.ncbi.nlm.nih.gov/compound/439246", "t")),
    "grounded": True,
    "message": "2 reactions match naringenin in Rhea",
    "natural_signal": {"label": "natural", "organisms": ["Arabidopsis thaliana"]},
    "candidates": [  # grounded order out of Mode 1: lactases (rhea-reaction) first, CHIs (ec) second
        _cand("P09848", "Lactase/phlorizin hydrolase", "RHEA:69671", None, True, "Homo sapiens"),
        _cand("Q02401", "Lactase/phlorizin hydrolase", "RHEA:69671", None, True, "Rattus norvegicus"),
        _cand("P41088", "Chalcone--flavanone isomerase 1", "RHEA:79891", "5.5.1.6", True, "Arabidopsis thaliana"),
        _cand("P28012", "Chalcone--flavanone isomerase", "RHEA:79891", "5.5.1.6", True, "Medicago sativa")],
    "rhea_matches": [{"rhea_id": "RHEA:69671", "direction": "produces"},
                     {"rhea_id": "RHEA:79891", "direction": "produces"}]}


class _CorrectLLM:
    backend = "ollama"; model = "stub"
    def respond(self, s, m, t, **k):
        # index 0 = hydrolysis, index 1 = isomerization (order of first appearance in candidates)
        return {"stop_reason": "tool_use", "content": [{"type": "tool_use", "name": "rank_reactions",
            "input": {"results": [
                {"index": 0, "tier": "incidental_release", "role": "glucoside hydrolysis",
                 "rationale": "releases naringenin from its 7-O-glucoside; not de novo synthesis",
                 "on_pathway": False},
                {"index": 1, "tier": "on_pathway_biosynthesis", "role": "ring-closure isomerization",
                 "rationale": "forms the flavanone C-ring — the committed biosynthetic step",
                 "on_pathway": True}]}}]}


def test_naringenin_isomerization_ranks_above_hydrolysis():
    out = R.rank_candidates(NARINGENIN, llm=_CorrectLLM())
    assert out["ranking_error"] is None
    first, second = out["reactions"]
    assert first["rhea_id"] == "RHEA:79891" and first["relevance"].tier == "on_pathway_biosynthesis"
    assert {m["accession"].value for m in first["members"]} == {"P41088", "P28012"}   # the CHIs
    assert second["rhea_id"] == "RHEA:69671" and second["relevance"].tier == "incidental_release"
    assert {m["accession"].value for m in second["members"]} == {"P09848", "Q02401"} # the lactases
    # the whole point: no candidate lost in the re-ranking
    assert sum(len(r["members"]) for r in out["reactions"]) == 4
