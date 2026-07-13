from katalistseek.core import mode2_pocket_fit as M


class _LLM:
    model = "stub-model"
    def __init__(self, rankings): self._r = rankings
    def respond(self, system, messages, tools, max_tokens=0, tool_choice=None):
        _LLM.last_user = messages[0]["content"]
        return {"content": [{"type": "tool_use", "input": {"rankings": self._r}}]}


def _rows():
    d = {"volume": 1400.0, "hydrophobicity": 12.0, "polarity": 20.0,
         "polar_sasa": 100.0, "apolar_sasa": 200.0, "druggability": 0.6}
    return [{"index": 0, "accession": "A", "protein_name": "seed", "organism": "at", "is_seed": True,
             "descriptors": dict(d, volume=1500.0), "note": None},
            {"index": 1, "accession": "B", "protein_name": "hom1", "organism": "os", "is_seed": False,
             "descriptors": dict(d), "note": None},
            {"index": 2, "accession": "C", "protein_name": "hom2", "organism": "sp", "is_seed": False,
             "descriptors": None, "note": "no measurable cavity"}]


def test_rank_merges_by_index_sorts_and_skips():
    llm = _LLM([{"index": 1, "score": 5, "rationale": "roomy"},
                {"index": 0, "score": 2, "rationale": "tight"}])
    out = M.rank_family_pocket_fit("O", "O", _rows(), llm=llm)
    assert out["ok"] is True and out["model"] == "stub-model"
    assert [r["accession"] for r in out["rows"]] == ["B", "A"]      # sorted by score desc
    assert out["rows"][0]["score"] == 5 and out["rows"][1]["score"] == 2
    assert [s["accession"] for s in out["skipped"]] == ["C"]         # None-descriptor never scored
    # the un-scorable member C's descriptors were NOT sent to the model (only indices 0 and 1 appear)
    assert "[0]" in _LLM.last_user and "[1]" in _LLM.last_user and "index 2" not in _LLM.last_user.lower()


def test_rank_one_rule_prompt_has_no_verdict_and_forbids_flexibility():
    assert "flexib" in M._POCKET_RANK_SYSTEM.lower()               # explicitly addresses flexibility
    # the system prompt must not pre-judge a score
    assert "score of" not in M._POCKET_RANK_SYSTEM.lower()


def test_rank_llm_failure_is_safe():
    class _Boom:
        model = "x"
        def respond(self, *a, **k): raise RuntimeError("down")
    out = M.rank_family_pocket_fit("O", "O", _rows(), llm=_Boom())
    assert out["ok"] is False and "down" in out["message"]


def test_rank_captures_overall_reasoning():
    class _LLMR:
        model = "m"
        def respond(self, system, messages, tools, max_tokens=0, tool_choice=None):
            return {"content": [{"type": "tool_use", "input": {
                "reasoning": "compared each volume to the ligand size",
                "rankings": [{"index": 0, "score": 4, "rationale": "ok"}]}}]}
    out = M.rank_family_pocket_fit("CCO", "OCC", _rows(), llm=_LLMR())
    assert out["ok"] is True
    assert out["reasoning"] == "compared each volume to the ligand size"


def test_rank_reasoning_absent_is_none():
    # the existing stub returns rankings with no top-level reasoning -> key present, value None
    llm = _LLM([{"index": 0, "score": 3, "rationale": "x"}])
    out = M.rank_family_pocket_fit("CCO", "OCC", _rows(), llm=llm)
    assert out["ok"] is True and out.get("reasoning") is None
