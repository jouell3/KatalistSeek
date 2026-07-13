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
DEFAULT_OLLAMA_MODEL = "qwen3.6:35b" #"ornith:35b" "qwen3.5:35b-mlx" "ornith:35b" "qwen3.5:9b" "qwen3.6:35b"
DEFAULT_ANTHROPIC_MODEL = "claude-haiku-4-5-20251001" #"claude-opus-4-8" "claude-sonnet-5" 
DEFAULT_OLLAMA_TIMEOUT = 600.0
# Cap the Ollama context window. Our calls are stateless and small (a short prompt + a bounded
# tool call), so a modest context is plenty; models otherwise default to a huge window (qwen3.6
# loads at 256K), which reserves a large KV cache and can slow every token. Experiment: tune/remove
# if it makes no difference (calls carry no history, so the effect is on allocation, not truncation).
DEFAULT_OLLAMA_NUM_CTX = 8192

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

RANK_TOOL = {
    "name": "rank_reactions",
    "description": ("Rank, per reaction, how relevant it is to biosynthesising the target "
                    "molecule. Chemistry only — never name an enzyme, EC, accession, or organism."),
    "input_schema": {
        "type": "object",
        "properties": {
            "results": {
                "type": "array",
                "items": {
                    "type": "object",
                    "properties": {
                        "index": {"type": "integer", "description": "reaction index from the prompt"},
                        "tier": {"type": "string",
                                 "enum": ["on_pathway_biosynthesis", "peripheral_modification",
                                          "incidental_release", "unclear"],
                                 "description": "relevance to de novo biosynthesis of the target"},
                        "role": {"type": "string",
                                 "description": "short reaction role, e.g. 'ring-closure isomerization'"},
                        "rationale": {"type": "string", "description": "one line, grounded in the chemistry"},
                        "on_pathway": {"type": "boolean",
                                       "description": "true if this builds the target's core scaffold"},
                    },
                    "required": ["index", "tier", "role", "rationale", "on_pathway"],
                },
            }
        },
        "required": ["results"],
    },
}

TRANSFER_TOOL = {
    "name": "assess_transfer",
    "description": ("Assess, per enzyme class, whether the pocket that binds its native substrate S "
                    "could also accept a new substrate that differs from S by the given delta (the new "
                    "substrate is en route to the target product), reasoning from binding-pocket residues "
                    "and the structural change. Chemistry and structure only — never name an enzyme, EC, "
                    "accession, or organism."),
    "input_schema": {
        "type": "object",
        "properties": {
            "results": {
                "type": "array",
                "items": {
                    "type": "object",
                    "properties": {
                        "index": {"type": "integer", "description": "enzyme-class index from the prompt"},
                        "feasible": {"type": "string", "enum": ["plausible", "unlikely", "uncertain"],
                                     "description": "could the pocket accept the PRECURSOR (native S + delta)?"},
                        "confidence": {"type": "string", "enum": ["high", "medium", "low"]},
                        "rationale": {"type": "string",
                                      "description": "one line, grounded in the pocket residues + delta; REQUIRED"},
                        "pocket_features": {"type": "string",
                                            "description": "the measured descriptors / residues cited for the call"},
                    },
                    "required": ["index", "feasible", "confidence", "rationale", "pocket_features"],
                },
            }
        },
        "required": ["results"],
    },
}


NATIVE_FIT_TOOL = {
    "name": "assess_native_fit",
    "description": "Report whether the enzyme's OWN native substrate fits its measured pocket.",
    "input_schema": {
        "type": "object",
        "properties": {
            "fits": {"type": "boolean",
                     "description": "does the native substrate plausibly fit this measured pocket?"},
            "rationale": {"type": "string", "description": "one line citing a measured descriptor; REQUIRED"},
        },
        "required": ["fits", "rationale"],
    },
}


POCKET_RANK_TOOL = {
    "name": "rank_pocket_fit",
    "description": ("Given a candidate substrate and a set of enzyme pockets described ONLY by their "
                    "measured geometry (volume, hydrophobicity, polarity, SASA, druggability), score how "
                    "likely each pocket is to accept that substrate. Reason from the numbers versus the "
                    "substrate's size and physicochemistry — never from residue identity or flexibility. "
                    "Refer to each pocket ONLY by its given index; never name an enzyme, EC, accession, "
                    "residue, or organism. Call rank_pocket_fit exactly once."),
    "input_schema": {
        "type": "object",
        "properties": {
            # reasoning FIRST (schema order = generation order): the model's bounded scratchpad to
            # compare the substrate against each pocket's measured geometry before committing scores.
            "reasoning": {"type": "string", "description": (
                "Think briefly FIRST: how large/polar is the substrate, and for each indexed pocket does "
                "its measured volume/hydrophobicity/polarity plausibly accommodate it? Decide scores after.")},
            "rankings": {
                "type": "array",
                "description": "one entry per scorable pocket, keyed by the index you were given",
                "items": {
                    "type": "object",
                    "properties": {
                        "index": {"type": "integer", "description": "the pocket's given index"},
                        "score": {"type": "integer", "minimum": 1, "maximum": 5,
                                  "description": "1 = geometry clearly excludes the substrate; "
                                                 "5 = geometry comfortably accommodates it"},
                        "rationale": {"type": "string",
                                      "description": "one line citing a measured descriptor; REQUIRED"},
                    },
                    "required": ["index", "score", "rationale"],
                },
            },
        },
        "required": ["rankings"],
    },
}


REACTION_COMPAT_TOOL = {
    "name": "assess_reaction_compatibility",
    "description": ("Given an enzyme's documented reaction (it converts a native substrate S into a "
                    "product A) and a desired target T, judge whether that same reaction, run on a "
                    "modified substrate, could plausibly yield T — i.e. does T retain the feature the "
                    "reaction produces, with any other difference lying away from the reaction site. "
                    "Chemistry and structure only — never name an enzyme, EC, accession, or organism."),
    "input_schema": {
        "type": "object",
        "properties": {
            # reasoning MUST be first: the model generates fields in schema order, so this is its
            # bounded scratchpad — it works out the reaction site here BEFORE committing to a verdict.
            # (Forcing the tool with the verdict first makes the model decide blind and fail on hard
            # cases; leaving it unforced lets the prose preamble run away past max_tokens.)
            "reasoning": {"type": "string", "description": (
                "Think step by step FIRST, in a few sentences: which atoms or bond does the reaction "
                "change when it converts S into A (the reaction site)? Does the way T differs from A "
                "sit AT that site or away from it? Decide the verdict only after this.")},
            "compatible": {"type": "string", "enum": ["compatible", "incompatible", "uncertain"],
                           "description": "could this reaction produce the target? Decide AFTER reasoning."},
            "confidence": {"type": "string", "enum": ["high", "medium", "low"]},
            "rationale": {"type": "string", "description": "one line, structural; REQUIRED"},
        },
        "required": ["reasoning", "compatible", "confidence", "rationale"],
    },
}


REACTION_COMPAT_TOOL_LEAN = {
    # Lean variant for UN-FORCED backends (Ollama). No `reasoning` field: that field exists only to
    # give a FORCED model (Anthropic) a scratchpad before the verdict — an un-forced local model can
    # reason freely anyway, so the field just makes it emit a long essay (slow) for no structural gain.
    # Same output contract minus `reasoning`.
    "name": "assess_reaction_compatibility",
    "description": REACTION_COMPAT_TOOL["description"],
    "input_schema": {
        "type": "object",
        "properties": {
            "compatible": {"type": "string", "enum": ["compatible", "incompatible", "uncertain"],
                           "description": "could this reaction produce the target?"},
            "confidence": {"type": "string", "enum": ["high", "medium", "low"]},
            "rationale": {"type": "string", "description": "one line, structural; REQUIRED"},
        },
        "required": ["compatible", "confidence", "rationale"],
    },
}


PRECURSOR_TOOL = {
    "name": "propose_precursor",
    "description": ("An enzyme performs ONE fixed reaction: it converts a native substrate S into "
                    "product A. Propose the substrate S' that this SAME reaction would convert into a "
                    "desired target product T instead of A — S' relates to T exactly as S relates to A "
                    "(take S and place on it the same feature by which T differs from A). Give S' as a "
                    "valid SMILES. Chemistry and structure only — never name an enzyme, EC, accession, "
                    "gene, or organism."),
    "input_schema": {
        "type": "object",
        "properties": {
            # reasoning first = the model's bounded scratchpad (it works out the transform before
            # committing the structure), same idiom as REACTION_COMPAT_TOOL.
            "reasoning": {"type": "string", "description": (
                "Think first, in a few sentences: what atoms/bond does the S->A reaction change (the "
                "reaction site)? How does T differ from A? Place that same difference on S to build S'.")},
            "s_prime": {"type": "string", "description": "the proposed precursor substrate as a SMILES string"},
            "rationale": {"type": "string", "description": "one line: why this S' yields T under the same reaction"},
        },
        "required": ["s_prime", "rationale"],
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
                 timeout: float = DEFAULT_OLLAMA_TIMEOUT, client=None, think: bool = False):
        self.model, self.url, self.timeout, self.client, self.think = model, url, timeout, client, think

    def respond(self, system: str, messages: list, tools: list, max_tokens: int | None = None,
                tool_choice: str | None = None, think=None) -> dict:
        # tool_choice is accepted for signature parity with AnthropicLLM but ignored (Ollama cannot
        # force a specific tool). `think` overrides the instance default per-call: a bool, or an
        # Ollama thinking level ("low"/"medium"/"high"/"max") for models that support graded
        # thinking — the model reasons in its separate thinking channel (bounded by the level) and
        # still emits a clean tool call, which a plain tool schema alone does not reliably elicit.
        body = {"model": self.model, "messages": _messages_to_ollama(system, messages),
                "tools": _tools_to_ollama(tools), "stream": False,
                "think": self.think if think is None else think,
                "options": {"num_ctx": DEFAULT_OLLAMA_NUM_CTX}}
        if max_tokens is not None:
            body["options"]["num_predict"] = max_tokens
        return _normalize_ollama(post_json(self.url, body, timeout=self.timeout, client=self.client))


class AnthropicLLM:
    backend = "anthropic"

    def __init__(self, model: str = DEFAULT_ANTHROPIC_MODEL, client=None, max_tokens: int = 4096):
        if client is None:
            from anthropic import Anthropic
            client = Anthropic()
        self.client, self.model, self.max_tokens = client, model, max_tokens

    def respond(self, system: str, messages: list, tools: list, max_tokens: int | None = None,
                tool_choice: str | None = None, think=None) -> dict:
        # think is accepted for signature parity with OllamaLLM but ignored here (Anthropic
        # extended thinking is a separate mechanism we do not use for these structured calls).
        effective = max_tokens or self.max_tokens
        # Prompt caching: the system prompt + tool schemas are byte-identical on every call for a
        # given reasoning step, so mark the static prefix cacheable. Anthropic caches tools+system
        # up to the marked block, serving them from cache on subsequent molecules/analogues (cheaper
        # and faster). A cache_control on the system block covers the tools that precede it too.
        system_blocks = [{"type": "text", "text": system, "cache_control": {"type": "ephemeral"}}]
        kwargs = dict(model=self.model, max_tokens=effective,
                      system=system_blocks, messages=messages, tools=tools)
        if tool_choice is not None:
            # Force the structured call: the model emits the tool JSON directly with no prose
            # preamble, which is what otherwise runs away (Sonnet/Opus can ramble thousands of
            # tokens before calling the tool, truncating at max_tokens on ambiguous cases).
            kwargs["tool_choice"] = {"type": "tool", "name": tool_choice}
        resp = self.client.messages.create(**kwargs)
        if resp.stop_reason == "max_tokens":
            raise RuntimeError(
                f"reasoning truncated at max_tokens={effective}; "
                "increase max_tokens or reduce the number of analogues"
            )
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
