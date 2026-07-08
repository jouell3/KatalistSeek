import json
import httpx
import pytest
from katalistseek import model


def _client(handler):
    return httpx.Client(transport=httpx.MockTransport(handler))


def test_classify_tool_schema_has_no_identifier_field():
    props = model.CLASSIFY_TOOL["input_schema"]["properties"]["results"]["items"]["properties"]
    assert set(props) == {"index", "direction", "reaction_class", "rationale", "one_step"}
    # nothing that could carry an EC / accession / organism
    assert not any(k in props for k in ("ec", "accession", "uniprot", "organism", "gene", "enzyme"))
    assert props["direction"]["enum"] == ["target_is_substrate", "target_is_product", "either"]


def test_ollama_translates_tools_and_normalizes_tool_call():
    captured = {}
    def handler(req):
        captured["body"] = json.loads(req.content)
        assert req.url.path == "/api/chat"
        return httpx.Response(200, json={"message": {"content": "",
            "tool_calls": [{"function": {"name": "classify_transformations",
                                         "arguments": {"results": [{"index": 0, "direction": "either",
                                             "reaction_class": "oxidation", "rationale": "x", "one_step": True}]}}}]}})
    llm = model.OllamaLLM(model="gemma4:31b", client=_client(handler))
    out = llm.respond("sys", [{"role": "user", "content": "hi"}], [model.CLASSIFY_TOOL])
    # request carried the tool in Ollama's function shape
    assert captured["body"]["tools"][0]["function"]["name"] == "classify_transformations"
    # response normalized to an Anthropic tool_use block
    tu = [b for b in out["content"] if b["type"] == "tool_use"]
    assert tu and tu[0]["name"] == "classify_transformations"
    assert tu[0]["input"]["results"][0]["reaction_class"] == "oxidation"
    assert out["stop_reason"] == "tool_use"
    assert llm.backend == "ollama"


def test_ollama_unreachable_backend_raises():
    def boom(req):
        raise httpx.ConnectError("refused")
    with pytest.raises(Exception):
        model.OllamaLLM(client=_client(boom)).respond("s", [{"role": "user", "content": "x"}], [model.CLASSIFY_TOOL])


def test_anthropic_normalizes_tool_use_via_injected_client():
    class _Block:
        type = "tool_use"; id = "t1"; name = "classify_transformations"
        input = {"results": []}
    class _Resp:
        stop_reason = "tool_use"; content = [_Block()]
    class _Msgs:
        def create(self, **kw): return _Resp()
    class _SDK:
        messages = _Msgs()
    llm = model.AnthropicLLM(model="claude-sonnet-4-6", client=_SDK())
    out = llm.respond("s", [{"role": "user", "content": "x"}], [model.CLASSIFY_TOOL])
    assert out["content"][0]["name"] == "classify_transformations"
    assert llm.backend == "anthropic"


def test_make_llm_defaults_to_ollama(monkeypatch):
    monkeypatch.delenv("KATALISTSEEK_MODEL_BACKEND", raising=False)
    assert isinstance(model.make_llm(), model.OllamaLLM)
    assert isinstance(model.make_llm(backend="anthropic", client=object()), model.AnthropicLLM)
