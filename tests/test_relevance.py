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


import pytest
from katalistseek.core.relevance import ReactionRelevance


class _FakeRankLLM:
    backend = "ollama"; model = "qwen3.6:35b"
    def __init__(self, results): self._results = results
    def respond(self, system, messages, tools, **kwargs):
        return {"stop_reason": "tool_use",
                "content": [{"type": "tool_use", "name": "rank_reactions",
                             "input": {"results": self._results}}]}


def _naringenin_result():
    result = {"target": "naringenin",
              "smiles": Claim("C1...O", "grounded", Provenance("PubChem", "CID:439246", "u", "t")),
              "grounded": True, "candidates": [
                  _c("P09848", "Lactase", "RHEA:69671", None, organism="Homo sapiens"),
                  _c("Q02401", "Lactase", "RHEA:69671", None, organism="Rattus norvegicus"),
                  _c("P41088", "CHI 1", "RHEA:79891", "5.5.1.6", reviewed=True),
                  _c("A0A2I2F2J6", "CHI-like", "RHEA:79891", "5.5.1.6", reviewed=False,
                     organism="Aspergillus candidus")],
              "rhea_matches": [{"rhea_id": "RHEA:69671", "direction": "produces"},
                               {"rhea_id": "RHEA:79891", "direction": "produces"}]}
    return result


def test_rank_puts_biosynthesis_reaction_above_hydrolysis():
    # index 0 = hydrolysis (lactase), index 1 = isomerization (CHI)
    llm = _FakeRankLLM([
        {"index": 0, "tier": "incidental_release", "role": "glucoside hydrolysis",
         "rationale": "releases naringenin from its 7-O-glucoside", "on_pathway": False},
        {"index": 1, "tier": "on_pathway_biosynthesis", "role": "ring-closure isomerization",
         "rationale": "forms the flavanone C-ring", "on_pathway": True}])
    out = R.rank_candidates(_naringenin_result(), llm=llm)
    assert out["ranking_error"] is None
    tiers = [r["relevance"].tier for r in out["reactions"]]
    assert tiers == ["on_pathway_biosynthesis", "incidental_release"]     # CHI first
    chi = out["reactions"][0]
    assert chi["members"][0]["accession"].value == "P41088"              # reviewed before TrEMBL
    assert chi["relevance"].claim.label == "inferred" and chi["relevance"].claim.provenance is None
    assert chi["relevance"].reasoning["backend"] == "ollama"


def test_rank_falls_back_to_raw_order_on_llm_failure_dropping_nothing():
    class _Boom:
        backend = "ollama"; model = "m"
        def respond(self, *a, **k): raise RuntimeError("ollama down")
    result = _naringenin_result()
    out = R.rank_candidates(result, llm=_Boom())
    assert "ollama down" in out["ranking_error"]
    assert [r["rhea_id"] for r in out["reactions"]] == ["RHEA:69671", "RHEA:79891"]  # raw order
    assert all(r["relevance"] is None for r in out["reactions"])
    total = sum(len(r["members"]) for r in out["reactions"])
    assert total == len(result["candidates"])                            # nothing dropped


def test_rank_retries_past_empty_then_skips_missing_index():
    class _FlakyThenPartial:
        backend = "ollama"; model = "m"
        def __init__(self): self.calls = 0
        def respond(self, s, m, t, **k):
            self.calls += 1
            if self.calls == 1:
                return {"stop_reason": "end_turn", "content": []}         # empty -> retry
            return {"stop_reason": "tool_use", "content": [{"type": "tool_use",
                "name": "rank_reactions", "input": {"results": [       # only index 1 returned
                    {"index": 1, "tier": "on_pathway_biosynthesis", "role": "r",
                     "rationale": "x", "on_pathway": True}]}}]}
    out = R.rank_candidates(_naringenin_result(), llm=_FlakyThenPartial())
    assert out["ranking_error"] is None
    by_id = {r["rhea_id"]: r for r in out["reactions"]}
    assert by_id["RHEA:79891"]["relevance"].tier == "on_pathway_biosynthesis"
    assert by_id["RHEA:69671"]["relevance"] is None                      # unranked -> stays, no invent
    assert by_id["RHEA:69671"] is out["reactions"][-1]                   # unranked sinks to unclear slot


def test_rank_raises_are_caught_after_exhausting_attempts():
    class _AlwaysEmpty:
        backend = "ollama"; model = "m"
        def __init__(self): self.calls = 0
        def respond(self, *a, **k): self.calls += 1; return {"stop_reason": "end_turn", "content": []}
    llm = _AlwaysEmpty()
    out = R.rank_candidates(_naringenin_result(), llm=llm)
    assert out["ranking_error"] and llm.calls == R._RANK_MAX_ATTEMPTS     # bounded, not infinite
