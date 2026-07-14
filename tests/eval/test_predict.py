from eval.datasets import Dataset
from eval.predict import predict_scores


class _FakeLLM:
    """Stands in for make_llm output: returns a rank_pocket_fit tool_use that scores each
    scorable pocket by index. Score = 5 - index so we can assert the mapping deterministically."""
    model = "fake"

    def respond(self, system, messages, tools, max_tokens=None, tool_choice=None):
        prompt = messages[0]["content"]
        indices = [int(line.split("]")[0][1:]) for line in prompt.splitlines()
                   if line.startswith("[")]
        rankings = [{"index": i, "score": max(1, 5 - i), "rationale": "test"} for i in indices]
        return {"content": [{"type": "tool_use", "name": "rank_pocket_fit",
                             "input": {"reasoning": "r", "rankings": rankings}}]}


def _rows():
    d = {"volume": 500.0, "hydrophobicity": 10.0, "polarity": 5.0,
         "polar_sasa": 100.0, "apolar_sasa": 200.0, "druggability": 0.5}
    return [
        {"enzyme_id": "e0", "index": 0, "accession": "A", "n_anchor": 4, "descriptors": d, "note": ""},
        {"enzyme_id": "e1", "index": 1, "accession": "B", "n_anchor": 3, "descriptors": d, "note": ""},
        {"enzyme_id": "e2", "index": 2, "accession": "C", "n_anchor": 0, "descriptors": None, "note": "skip"},
    ]


def test_predict_scores_maps_by_index_and_skips_descriptorless():
    ds = Dataset(name="t", enzymes={"e0": "M", "e1": "M", "e2": "M"},
                 substrates=["CCO", "CCC"], truth={})
    scores = predict_scores(ds, _rows(), llm=_FakeLLM(), native_context="CCCCCC(=O)O")
    assert scores[("e0", 0)] == 5 and scores[("e1", 0)] == 4      # 5 - index
    assert scores[("e0", 1)] == 5 and scores[("e1", 1)] == 4      # both substrates scored
    assert ("e2", 0) not in scores                                # descriptorless enzyme skipped
