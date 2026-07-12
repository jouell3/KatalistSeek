"""Advisory, plain-language interpretation of the measured pocket-descriptor table.

Mirrors core/relevance.py: a forced tool + retrying single call. This reasons OVER the
grounded/computed descriptors already shown — it invents nothing (THE ONE RULE). The output
is model interpretation, never a grounded fact: no provenance, always rendered as advisory."""
from __future__ import annotations

_SUMMARY_MAX_ATTEMPTS = 3

SUMMARY_TOOL = {
    "name": "interpret_pocket_family",
    "description": "Return a plain-language, three-part interpretation of the measured "
                   "pocket-descriptor table shown to you.",
    "input_schema": {
        "type": "object",
        "properties": {
            "metrics_meaning": {"type": "string",
                "description": "Plain-language glossary of the metrics that appear in the table "
                               "(only those present), for a non-expert reader."},
            "family_reading": {"type": "string",
                "description": "Descriptive read of what the numbers show across the family "
                               "relative to the seed reference row (biggest/smallest pocket, how "
                               "uniform the chemistry is)."},
            "where_to_look": {"type": "string",
                "description": "A cautious hint about which ortholog to consider first, framed "
                               "explicitly as a structural hypothesis to test, not evidence of "
                               "activity."},
        },
        "required": ["metrics_meaning", "family_reading", "where_to_look"],
    },
}

_SYSTEM = (
    "You explain a table of MEASURED protein binding-pocket descriptors (computed by fpocket) to "
    "a non-expert, for one enzyme family aligned to a seed reference. Produce exactly three parts "
    "by calling interpret_pocket_family once: (1) what the metrics mean, (2) what this family's "
    "numbers show versus the seed, (3) which ortholog might be worth trying first. Frame part (3) "
    "as a STRUCTURAL HYPOTHESIS TO TEST — never as evidence of activity; a bigger or different "
    "pocket may or may not change what substrates an enzyme accepts. Interpret ONLY the numbers in "
    "the table. Reference ONLY the organisms and accessions already listed. Do NOT introduce any "
    "new EC number, accession, gene, organism, or residue. Be concise and concrete."
)


def _fmt_descriptors(d: dict) -> str:
    if "skipped" in d:
        return f"no measurement ({d['skipped']})"
    keys = [("volume", "Å³"), ("hydrophobicity", ""), ("polarity", ""), ("druggability", ""),
            ("polar_sasa", "Å² polar SASA"), ("apolar_sasa", "Å² apolar SASA")]
    parts = []
    for k, unit in keys:
        v = d.get(k)
        if isinstance(v, (int, float)):
            parts.append(f"{k}={v:g}{(' ' + unit) if unit else ''}")
    if d.get("n_anchor"):
        parts.append(f"anchored {d.get('residue_overlap', 0)}/{d['n_anchor']} residues")
    return ", ".join(parts)


def _prompt(table_rows: list, context: dict) -> str:
    lines = [f"Target molecule: {context.get('target') or '?'}",
             f"Reaction EC: {context.get('ec') or '?'}",
             f"Seed enzyme: {context.get('seed_name') or '?'}", "",
             "Measured pocket descriptors (first row is the seed reference):"]
    for r in table_rows:
        org = r.get("organism") or "?"
        acc = r.get("accession") or "?"
        lines.append(f"- {org} ({acc}): {_fmt_descriptors(r.get('descriptors') or {})}")
    return "\n".join(lines)


def summarize_pocket_family(llm, table_rows: list, context: dict) -> dict:
    """One advisory summary call, retrying on empty/no-tool-call/missing-field. Returns
    {ok, model, metrics_meaning, family_reading, where_to_look}. Raises after the budget."""
    user = _prompt(table_rows, context)
    for _ in range(_SUMMARY_MAX_ATTEMPTS):
        result = llm.respond(_SYSTEM, [{"role": "user", "content": user}], [SUMMARY_TOOL],
                             max_tokens=2048, tool_choice=SUMMARY_TOOL["name"])
        calls = [b for b in result.get("content", []) if b.get("type") == "tool_use"]
        if calls:
            inp = calls[0].get("input") or {}
            fields = {k: inp.get(k) for k in ("metrics_meaning", "family_reading", "where_to_look")}
            if all(isinstance(v, str) and v.strip() for v in fields.values()):
                return {"ok": True, "model": getattr(llm, "model", "?"), **fields}
    raise ValueError(f"model did not return a usable interpret_pocket_family call "
                     f"after {_SUMMARY_MAX_ATTEMPTS} attempts")
