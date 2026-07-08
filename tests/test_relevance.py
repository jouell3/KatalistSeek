from katalistseek.core import relevance as R
from katalistseek.provenance import Claim, Provenance


def _c(acc, name, rhea_id, ec, reviewed=True, organism="Arabidopsis thaliana"):
    prov = Provenance("UniProt", acc, f"https://www.uniprot.org/uniprotkb/{acc}/entry", "t")
    ec_prov = Provenance("Rhea", rhea_id, f"https://www.rhea-db.org/rhea/{rhea_id.split(':')[-1]}", "t")
    return {"accession": Claim(acc, "grounded", prov), "protein_name": name,
            "ec": Claim(ec, "grounded", ec_prov), "organism": organism, "reviewed": reviewed,
            "rhea_id": rhea_id, "rhea_url": ec_prov.url, "reaction_ec": Claim(ec, "grounded", ec_prov),
            "reaction_equation": f"eq-{rhea_id}", "grounding": "ec"}


def test_reactions_from_result_collapses_by_rhea_id_with_indices():
    result = {"target": "naringenin", "candidates": [
        _c("P09848", "Lactase", "RHEA:69671", None, organism="Homo sapiens"),
        _c("Q02401", "Lactase", "RHEA:69671", None, organism="Rattus norvegicus"),
        _c("P41088", "CHI 1", "RHEA:79891", "5.5.1.6"),
        _c("P28012", "CHI", "RHEA:79891", "5.5.1.6", organism="Medicago sativa")],
        "rhea_matches": [{"rhea_id": "RHEA:69671", "direction": "produces"},
                         {"rhea_id": "RHEA:79891", "direction": "produces"}]}
    reactions = R.reactions_from_result(result)
    assert [r["rhea_id"] for r in reactions] == ["RHEA:69671", "RHEA:79891"]
    assert [r["index"] for r in reactions] == [0, 1]
    assert reactions[0]["ec"] is None and reactions[1]["ec"] == "5.5.1.6"
    assert len(reactions[0]["members"]) == 2 and len(reactions[1]["members"]) == 2
    assert reactions[1]["direction"] == "produces"


def test_reactions_from_result_empty_when_no_candidates():
    assert R.reactions_from_result({"candidates": []}) == []
