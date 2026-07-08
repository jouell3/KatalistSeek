"""Swappable reasoning backend, ported in shape from EnzymeCopilot/enzymecopilot/backends.py.
Both classes expose respond(system, messages, tools) -> normalized Anthropic-shaped dict.
Default is local Ollama (free); Anthropic is opt-in. Structured output is a FORCED tool call:
the tool schema is the output contract and, by having no identifier field, mechanically
enforces THE ONE RULE (the model cannot return an EC/accession/organism)."""
from __future__ import annotations
import json
import os
from .http import post_json

OLLAMA_URL = "http://localhost:11434/api/chat"
DEFAULT_OLLAMA_MODEL = "gemma4:31b"
DEFAULT_ANTHROPIC_MODEL = "claude-sonnet-4-6"
DEFAULT_OLLAMA_TIMEOUT = 600.0

CLASSIFY_TOOL = {
    "name": "classify_transformations",
    "description": ("Classify, per analogue, the single most likely one-step biochemical "
                    "transformation relating it to the target molecule. Chemistry only."),
    "input_schema": {
        "type": "object",
        "properties": {
            "results": {
                "type": "array",
                "items": {
                    "type": "object",
                    "properties": {
                        "index": {"type": "integer", "description": "analogue index from the prompt"},
                        "direction": {"type": "string",
                                      "enum": ["target_is_substrate", "target_is_product", "either"]},
                        "reaction_class": {"type": "string",
                                           "description": "e.g. oxidation, reduction, hydroxylation, "
                                                          "deamination, methylation, glycosylation, "
                                                          "hydrolysis, isomerization"},
                        "rationale": {"type": "string"},
                        "one_step": {"type": "boolean",
                                     "description": "plausibly a single enzymatic step?"},
                    },
                    "required": ["index", "direction", "reaction_class", "rationale", "one_step"],
                },
            }
        },
        "required": ["results"],
    },
}


def _tools_to_ollama(tools: list) -> list:
    return [{"type": "function",
             "function": {"name": t["name"], "description": t["description"],
                          "parameters": t["input_schema"]}} for t in tools]


def _messages_to_ollama(system: str, messages: list) -> list:
    out = [{"role": "system", "content": system}]
    for msg in messages:
        content = msg["content"]
        out.append({"role": msg["role"],
                    "content": content if isinstance(content, str) else json.dumps(content)})
    return out


def _normalize_ollama(resp: dict) -> dict:
    msg = resp.get("message", {}) or {}
    content = []
    text = msg.get("content") or ""
    if text:
        content.append({"type": "text", "text": text})
    calls = msg.get("tool_calls") or []
    for i, call in enumerate(calls):
        fn = call.get("function", {})
        args = fn.get("arguments", {})
        if isinstance(args, str):
            args = json.loads(args)
        content.append({"type": "tool_use", "id": f"call_{i}", "name": fn.get("name"), "input": args})
    return {"stop_reason": "tool_use" if calls else "end_turn", "content": content}


class OllamaLLM:
    backend = "ollama"

    def __init__(self, model: str = DEFAULT_OLLAMA_MODEL, url: str = OLLAMA_URL,
                 timeout: float = DEFAULT_OLLAMA_TIMEOUT, client=None):
        self.model, self.url, self.timeout, self.client = model, url, timeout, client

    def respond(self, system: str, messages: list, tools: list) -> dict:
        body = {"model": self.model, "messages": _messages_to_ollama(system, messages),
                "tools": _tools_to_ollama(tools), "stream": False}
        return _normalize_ollama(post_json(self.url, body, timeout=self.timeout, client=self.client))


class AnthropicLLM:
    backend = "anthropic"

    def __init__(self, model: str = DEFAULT_ANTHROPIC_MODEL, client=None):
        if client is None:
            from anthropic import Anthropic
            client = Anthropic()
        self.client, self.model = client, model

    def respond(self, system: str, messages: list, tools: list) -> dict:
        resp = self.client.messages.create(model=self.model, max_tokens=2048,
                                            system=system, messages=messages, tools=tools)
        content = []
        for b in resp.content:
            if b.type == "text":
                content.append({"type": "text", "text": b.text})
            elif b.type == "tool_use":
                content.append({"type": "tool_use", "id": b.id, "name": b.name, "input": b.input})
        return {"stop_reason": resp.stop_reason, "content": content}


def make_llm(backend: str | None = None, model: str | None = None, client=None):
    backend = backend or os.environ.get("KATALISTSEEK_MODEL_BACKEND", "ollama")
    if backend == "ollama":
        return OllamaLLM(model=model or os.environ.get("KATALISTSEEK_OLLAMA_MODEL", DEFAULT_OLLAMA_MODEL),
                         url=os.environ.get("KATALISTSEEK_OLLAMA_URL", OLLAMA_URL), client=client)
    if backend == "anthropic":
        return AnthropicLLM(model=model or os.environ.get("KATALISTSEEK_ANTHROPIC_MODEL", DEFAULT_ANTHROPIC_MODEL),
                            client=client)
    raise ValueError(f"unknown backend {backend!r} (expected 'ollama' or 'anthropic')")
