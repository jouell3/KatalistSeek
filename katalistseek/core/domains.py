"""Deterministic Pfam domain-architecture comparison. Pure — no I/O, no model. The seed's
ordered Pfam signature is the reference; a member is 'identical' (same accessions, same order),
'differs' (accession SETS differ — missing and/or extra), or 'rearranged' (same set, different
order or count). 'differs' takes precedence over 'rearranged': order only matters once the sets
are equal. Every accession compared came from a live InterPro call (THE ONE RULE)."""
from __future__ import annotations


def architecture_signature(domains: list[dict]) -> tuple[str, ...]:
    """The ordered tuple of Pfam accessions — the architecture's 'shape'."""
    return tuple(d["pfam_acc"] for d in domains)


def compare_to_seed(seed_domains: list[dict], member_domains: list[dict]) -> dict:
    seed_sig = architecture_signature(seed_domains)
    member_sig = architecture_signature(member_domains)
    missing = sorted(set(seed_sig) - set(member_sig))
    extra = sorted(set(member_sig) - set(seed_sig))
    if missing or extra:
        verdict = "differs"
    elif seed_sig == member_sig:
        verdict = "identical"
    else:
        verdict = "rearranged"
    return {"verdict": verdict, "missing": missing, "extra": extra}
