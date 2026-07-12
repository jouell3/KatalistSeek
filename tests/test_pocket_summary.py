import pytest
from katalistseek.core import pocket_summary as ps


class _FakeLLM:
    """Returns a scripted sequence of respond() payloads; records the last call."""
    model = "fake-model-1"
    def __init__(self, payloads): self._payloads = list(payloads); self.calls = []
    def respond(self, system, messages, tools, max_tokens=None, tool_choice=None, think=None):
        self.calls.append({"system": system, "messages": messages, "tools": tools})
        return self._payloads.pop(0)


def _tool_call(fields):
    return {"content": [{"type": "tool_use", "input": fields}]}

_FIELDS = {"metrics_meaning": "Volume is cavity size in cubic angstroms.",
           "family_reading": "P05167 has the largest pocket at 1600, ~14% over the seed.",
           "where_to_look": "P05167 could be a first structural candidate to test."}

_ROWS = [{"accession": "SEED", "organism": "(seed)",
          "descriptors": {"volume": 1400.0, "hydrophobicity": 18.0, "polarity": 19.0,
                          "druggability": 0.67, "polar_sasa": 150.0, "apolar_sasa": 260.0,
                          "residue_overlap": 3, "n_anchor": 3}},
         {"accession": "P05167", "organism": "Hordeum vulgare",
          "descriptors": {"volume": 1600.0, "hydrophobicity": 16.0, "polarity": 20.0,
                          "druggability": 0.55, "polar_sasa": 170.0, "apolar_sasa": 280.0,
                          "residue_overlap": 3, "n_anchor": 3}}]
_CTX = {"target": "vanillin", "ec": "4.1.2.65", "seed_name": "Vanillin synthase"}


def test_summarize_returns_three_fields_and_model():
    llm = _FakeLLM([_tool_call(_FIELDS)])
    out = ps.summarize_pocket_family(llm, _ROWS, _CTX)
    assert out["ok"] is True
    assert out["model"] == "fake-model-1"
    assert out["metrics_meaning"] == _FIELDS["metrics_meaning"]
    assert out["family_reading"] == _FIELDS["family_reading"]
    assert out["where_to_look"] == _FIELDS["where_to_look"]


def test_summarize_retries_on_no_tool_call():
    llm = _FakeLLM([{"content": [{"type": "text", "text": "no tool"}]}, _tool_call(_FIELDS)])
    out = ps.summarize_pocket_family(llm, _ROWS, _CTX)
    assert out["where_to_look"] == _FIELDS["where_to_look"]
    assert len(llm.calls) == 2   # retried once


def test_summarize_raises_after_budget():
    llm = _FakeLLM([{"content": []}] * 10)
    with pytest.raises(ValueError):
        ps.summarize_pocket_family(llm, _ROWS, _CTX)


def test_system_prompt_bans_new_identifiers():
    assert "accession" in ps._SYSTEM.lower()
    assert "no new" in ps._SYSTEM.lower() or "do not" in ps._SYSTEM.lower()


def test_prompt_includes_rows_and_context():
    p = ps._prompt(_ROWS, _CTX)
    assert "P05167" in p and "Hordeum vulgare" in p and "1600" in p
    assert "vanillin" in p.lower() and "4.1.2.65" in p
