"""CLI for the Mode-1 grounded spine. Every printed identifier carries its handle.

    uv run python -m katalistseek.cli "naringenin"
"""
from __future__ import annotations
import sys
from .core.modes import run_mode1
from .core.relevance import rank_candidates
from .core import discovery as _discovery_mod


def _fmt_claim(c) -> str:
    if c is None:
        return "-"
    prov = getattr(c, "provenance", None)
    label = getattr(c, "label", "?")
    if prov is None:
        return f"{c.value} [{label}]"
    return f"{c.value} [{label}: {prov.source} {prov.record_id} -> {prov.url}]"


def _discover_and_print(smiles: str) -> None:
    r = _discovery_mod.run_discovery(smiles)
    if r.get("error"):
        print(f"\n[discovery unavailable] {r['error']}"); return
    if r["refused"]:
        print(f"\n[discovery] {r['message']}"); return
    print(f"\n# Discovery — hypotheses to make this target (via grounded analogs)\n")
    for route in r.get("product_homologue", []):
        t = route.get("transformation") or {}
        print(f"analog {route['analog'].value} ({route.get('analog_name') or '?'}) "
              f"· core {route['core_fraction']:.0%} · {t.get('reaction_class', '?')}")
        for c in route.get("classes", []):
            v = c.get("verdict")
            if v:
                print(f"   [{v.feasible} · {v.confidence}] EC {c.get('ec')} (rep {c.get('representative')})")
                print(f"      substrate S [grounded]: {v.substrate_smiles}")
                print(f"      {v.rationale}")
        print()
    if r.get("reasoning_error"):
        print(f"[reasoning unavailable — routes shown without verdicts] {r['reasoning_error']}")


def _rank_and_print(result) -> None:
    ranked = rank_candidates(result)
    if ranked["ranking_error"]:
        print(f"\n[ranking unavailable — showing grounded order] {ranked['ranking_error']}")
        return
    print("\n# Ranked by relevance to biosynthesising the target\n")
    for r in ranked["reactions"]:
        rel = r["relevance"]
        tier = rel.tier if rel else "unclear"
        role = f" — {rel.role}" if rel and rel.role else ""
        print(f"== {tier}{role} ==  {r['equation'] or r['rhea_id']}")
        if rel and rel.rationale:
            print(f"   rationale [inferred: {rel.reasoning['model']}]: {rel.rationale}")
        for c in r["members"]:
            print(f"   - {c.get('protein_name') or '(unnamed)'} ({c.get('organism') or '?'}) "
                  f"{c['accession'].value}")
        print()


def main(argv=None) -> int:
    argv = argv if argv is not None else sys.argv[1:]
    flags = {a for a in argv if a.startswith("--")}
    positional = [a for a in argv if not a.startswith("--")]
    if not positional:
        print('usage: python -m katalistseek.cli "<target molecule name>" [--rank]')
        return 2
    name = positional[0]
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
        if "--discover" in flags:
            smi = r.get("smiles")
            if smi is not None:
                _discover_and_print(smi.value)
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
    if "--rank" in flags:
        _rank_and_print(r)
    if "--discover" in flags:
        smi = r.get("smiles")
        if smi is not None:
            _discover_and_print(smi.value)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
