"""CLI for the Mode-1 grounded spine. Every printed identifier carries its handle.

    uv run python -m katalistseek.cli "naringenin"
"""
from __future__ import annotations
import sys
from .core.modes import run_mode1


def _fmt_claim(c) -> str:
    if c is None:
        return "-"
    if c.provenance is None:
        return f"{c.value} [{c.label}]"
    return f"{c.value} [{c.label}: {c.provenance.source} {c.provenance.record_id} -> {c.provenance.url}]"


def main(argv=None) -> int:
    argv = argv if argv is not None else sys.argv[1:]
    if not argv:
        print('usage: python -m katalistseek.cli "<target molecule name>"')
        return 2
    name = argv[0]
    r = run_mode1(name)
    print(f"# KatalistSeek Mode 1 — target: {name}\n")
    print("SMILES:", _fmt_claim(r["smiles"]))
    sig = r["natural_signal"]
    if sig:
        if "error" in sig:
            note = r.get("np_note") or f"unavailable ({sig['error']})"
            print(f"Natural-product signal: unavailable — {note}")
        else:
            print("Natural-product signal:", sig.get("label"),
                  (f"(organisms: {', '.join(sig.get('organisms', []))})" if sig.get("organisms") else ""))
    print()
    if not r["grounded"]:
        print("RESULT: NOT GROUNDED —", r["message"])
        return 1
    print("RESULT:", r["message"], "\n")
    for i, c in enumerate(r["candidates"], 1):
        tag = ("Rhea reaction" if c.get("grounding") == "rhea-reaction"
               else f"via EC (catalyzes this EC; not annotated to {c['rhea_id']})")
        print(f"[{i}] {c['protein_name'] or '(unnamed)'} — {c['organism'] or '?'} "
              f"({'reviewed' if c['reviewed'] else 'unreviewed'})  [{tag}]")
        print("     accession:", _fmt_claim(c["accession"]))
        # For EC-bridge candidates, reaction_ec is the grounded bridge EC; prefer it.
        if c.get("grounding") == "ec":
            ec_to_show = c["reaction_ec"] or c["ec"]
        else:
            ec_to_show = c["ec"] or c["reaction_ec"]
        print("     EC:", _fmt_claim(ec_to_show), "| reaction:", c["rhea_id"], "->", c["rhea_url"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
