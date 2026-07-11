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


def test_ollama_think_false_by_default():
    """OllamaLLM.respond request body must include think=False by default."""
    captured = {}
    def handler(req):
        captured["body"] = json.loads(req.content)
        return httpx.Response(200, json={"message": {"content": "", "tool_calls": []}})
    llm = model.OllamaLLM(model="gemma4:31b", client=_client(handler))
    llm.respond("sys", [{"role": "user", "content": "hi"}], [model.CLASSIFY_TOOL])
    assert captured["body"]["think"] is False


def test_ollama_max_tokens_sets_num_predict():
    """OllamaLLM.respond passes max_tokens as options.num_predict when provided."""
    captured = {}
    def handler(req):
        captured["body"] = json.loads(req.content)
        return httpx.Response(200, json={"message": {"content": "", "tool_calls": []}})
    llm = model.OllamaLLM(model="gemma4:31b", client=_client(handler))
    llm.respond("sys", [{"role": "user", "content": "hi"}], [model.CLASSIFY_TOOL], max_tokens=512)
    assert captured["body"].get("options", {}).get("num_predict") == 512
    assert captured["body"]["options"]["num_ctx"] == model.DEFAULT_OLLAMA_NUM_CTX


def test_ollama_caps_num_ctx_and_omits_num_predict_when_no_max_tokens():
    """OllamaLLM.respond always caps num_ctx; num_predict only when max_tokens is passed."""
    captured = {}
    def handler(req):
        captured["body"] = json.loads(req.content)
        return httpx.Response(200, json={"message": {"content": "", "tool_calls": []}})
    llm = model.OllamaLLM(model="gemma4:31b", client=_client(handler))
    llm.respond("sys", [{"role": "user", "content": "hi"}], [model.CLASSIFY_TOOL])
    assert captured["body"]["options"]["num_ctx"] == model.DEFAULT_OLLAMA_NUM_CTX
    assert "num_predict" not in captured["body"]["options"]


def test_anthropic_raises_on_max_tokens_stop_reason():
    """AnthropicLLM.respond raises RuntimeError when stop_reason == 'max_tokens'."""
    class _Resp:
        stop_reason = "max_tokens"
        content = []
    class _Msgs:
        def create(self, **kw): return _Resp()
    class _SDK:
        messages = _Msgs()
    llm = model.AnthropicLLM(model="claude-haiku-4-5-20251001", client=_SDK())
    with pytest.raises(RuntimeError, match="reasoning truncated at max_tokens"):
        llm.respond("s", [{"role": "user", "content": "x"}], [model.CLASSIFY_TOOL])


def test_anthropic_passes_effective_max_tokens_to_create():
    """AnthropicLLM.respond passes the given max_tokens (or self.max_tokens) to create."""
    captured = {}
    class _Block:
        type = "tool_use"; id = "t1"; name = "classify_transformations"
        input = {"results": []}
    class _Resp:
        stop_reason = "tool_use"; content = [_Block()]
    class _Msgs:
        def create(self, **kw):
            captured["kw"] = kw
            return _Resp()
    class _SDK:
        messages = _Msgs()
    # test with explicit max_tokens argument
    llm = model.AnthropicLLM(model="claude-haiku-4-5-20251001", client=_SDK(), max_tokens=4096)
    llm.respond("s", [{"role": "user", "content": "x"}], [model.CLASSIFY_TOOL], max_tokens=6000)
    assert captured["kw"]["max_tokens"] == 6000
    # test fallback to self.max_tokens
    llm2 = model.AnthropicLLM(model="claude-haiku-4-5-20251001", client=_SDK(), max_tokens=4096)
    llm2.respond("s", [{"role": "user", "content": "x"}], [model.CLASSIFY_TOOL])
    assert captured["kw"]["max_tokens"] == 4096


def test_anthropic_forces_tool_choice_when_given():
    """tool_choice=<name> forces the structured call so the model cannot emit a runaway
    prose preamble before the tool; omitting it leaves the choice free."""
    captured = {}
    class _Block:
        type = "tool_use"; id = "t1"; name = "classify_transformations"
        input = {"results": []}
    class _Resp:
        stop_reason = "tool_use"; content = [_Block()]
    class _Msgs:
        def create(self, **kw):
            captured["kw"] = kw
            return _Resp()
    class _SDK:
        messages = _Msgs()
    llm = model.AnthropicLLM(model="claude-haiku-4-5-20251001", client=_SDK())
    llm.respond("s", [{"role": "user", "content": "x"}], [model.CLASSIFY_TOOL],
                tool_choice="classify_transformations")
    assert captured["kw"]["tool_choice"] == {"type": "tool", "name": "classify_transformations"}
    # omitted -> no tool_choice key, model is free to choose
    llm.respond("s", [{"role": "user", "content": "x"}], [model.CLASSIFY_TOOL])
    assert "tool_choice" not in captured["kw"]


def test_rank_tool_schema_has_no_identifier_field():
    props = model.RANK_TOOL["input_schema"]["properties"]["results"]["items"]["properties"]
    # the ONE RULE: the model cannot emit any identifier
    for forbidden in ("ec", "accession", "rhea_id", "rhea", "uniprot", "organism", "gene"):
        assert forbidden not in props, f"{forbidden} must not be an output field"
    assert set(props) == {"index", "tier", "role", "rationale", "on_pathway"}
    tier_enum = props["tier"]["enum"]
    assert tier_enum == ["on_pathway_biosynthesis", "peripheral_modification",
                         "incidental_release", "unclear"]
    assert model.RANK_TOOL["name"] == "rank_reactions"
    assert model.RANK_TOOL["input_schema"]["required"] == ["results"]


def test_transfer_tool_schema_has_no_identifier_field():
    props = model.TRANSFER_TOOL["input_schema"]["properties"]["results"]["items"]["properties"]
    for forbidden in ("ec", "accession", "rhea_id", "uniprot", "organism", "gene", "enzyme"):
        assert forbidden not in props
    assert set(props) == {"index", "feasible", "confidence", "rationale", "pocket_features"}
    assert props["feasible"]["enum"] == ["plausible", "unlikely", "uncertain"]
    assert props["confidence"]["enum"] == ["high", "medium", "low"]
    assert model.TRANSFER_TOOL["name"] == "assess_transfer"
    assert model.TRANSFER_TOOL["input_schema"]["required"] == ["results"]


def test_reaction_compat_tool_shape():
    from katalistseek import model
    t = model.REACTION_COMPAT_TOOL
    assert t["name"] == "assess_reaction_compatibility"
    props = t["input_schema"]["properties"]
    assert props["compatible"]["enum"] == ["compatible", "incompatible", "uncertain"]
    for forbidden in ("ec", "accession", "uniprot", "organism", "gene", "enzyme"):
        assert forbidden not in props
