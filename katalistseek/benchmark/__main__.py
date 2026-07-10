"""Benchmark CLI.
  --record <mol>     record/refresh a molecule's DB cassette (LIVE network + local LLM off)
  --generate <mol>   top-up cassette (serve cached hits, record new misses e.g. pockets), run
                     pipeline (live LLM), emit truth.csv pre-filled with actuals for adjudication
  --scorecard [mol]  replay cassette, run N times, diff vs frozen truth, write dated report
"""
from __future__ import annotations
import argparse, os
from .cassette import build_client
from .corpus import load_manifest, load_truth, dump_truth
from .runner import actual_rows
from .scorecard import deterministic_drift, llm_breadth, render_report
from ..model import make_llm

CORPUS_DIR = os.path.join("tests", "corpus")
CARDS = os.path.join(CORPUS_DIR, "cards")


def _card(mol_name, ext):
    return os.path.join(CARDS, f"{mol_name}.{ext}")


def _find(mols, name):
    m = next((m for m in mols if m.name == name), None)
    if m is None:
        raise SystemExit(f"molecule {name!r} not in {CORPUS_DIR}/corpus.json")
    return m


def cmd_record(mol):
    client, cas = build_client(_card(mol.name, "cassette.json"), mode="record")
    try:
        actual_rows(mol, client=client, llm=None)        # deterministic pass populates the cassette
    finally:
        cas.save(); client.close()
    print(f"recorded {len(cas.entries)} interactions -> {_card(mol.name, 'cassette.json')}")


def cmd_generate(mol):
    # Top-up mode: the deterministic --record pass (llm=None) never triggers the LLM band's
    # DB calls (AlphaFold pockets, UniProt binding residues), so serve cached hits and record
    # any new misses live here, then save — the cassette becomes complete for strict replay
    # (--scorecard / the regression pytest). The LLM itself stays outside the cassette (own client).
    client, cas = build_client(_card(mol.name, "cassette.json"), mode="record")
    try:
        rows = actual_rows(mol, client=client, llm=make_llm())
    finally:
        cas.save(); client.close()
    dump_truth(_card(mol.name, "truth.csv"), rows)
    print(f"wrote pre-filled truth -> {_card(mol.name, 'truth.csv')} (adjudicate, then it is frozen)")


def cmd_scorecard(mols, runs=3, at=None):
    # Per-molecule isolation: one molecule's pipeline raising (e.g. a non-deterministic LLM band
    # fetching an un-recorded DB call) must not abort the rest of the run. mode='replay_or_fetch'
    # self-heals by fetching the miss live and caching it (additive only); cas.save() persists any
    # such top-up so the next scorecard run replays clean. Strict offline mode='replay' stays
    # reserved for tests/corpus/test_corpus_regression.py.
    lines = []
    errored = []
    for mol in mols:
        client, cas = build_client(_card(mol.name, "cassette.json"), mode="replay_or_fetch")
        try:
            truth = load_truth(_card(mol.name, "truth.csv"))
            all_runs = [actual_rows(mol, client=client, llm=make_llm()) for _ in range(runs)]
            drift = deterministic_drift(all_runs[0], truth)
            breadth = llm_breadth(all_runs, truth)
            lines.append(render_report(mol.name, drift, breadth, all_runs[0]))
        except Exception as e:
            errored.append((mol.name, e))
            lines.append(f"# Scorecard — {mol.name}\n\n**ERRORED:** {type(e).__name__}: {e}")
        finally:
            cas.save(); client.close()
    report = "\n\n---\n\n".join(lines)
    if at:
        os.makedirs(os.path.join(CORPUS_DIR, "scorecard"), exist_ok=True)
        out = os.path.join(CORPUS_DIR, "scorecard", f"{at}-scorecard.md")
        open(out, "w", encoding="utf-8").write(report)
        print(f"wrote {out}")
    print(report)
    if errored:
        print(f"\n{len(errored)} molecule(s) errored: " +
              ", ".join(f"{name} ({type(e).__name__})" for name, e in errored))


def main(argv=None):
    ap = argparse.ArgumentParser(prog="katalistseek.benchmark")
    ap.add_argument("--record", metavar="MOL")
    ap.add_argument("--generate", metavar="MOL")
    ap.add_argument("--scorecard", nargs="?", const="__all__", metavar="MOL")
    ap.add_argument("--runs", type=int, default=3)
    ap.add_argument("--date", default=None, help="YYYY-MM-DD stamp for the scorecard snapshot")
    args = ap.parse_args(argv)
    mols = load_manifest(os.path.join(CORPUS_DIR, "corpus.json"))
    if args.record:
        cmd_record(_find(mols, args.record))
    elif args.generate:
        cmd_generate(_find(mols, args.generate))
    elif args.scorecard:
        sel = mols if args.scorecard == "__all__" else [_find(mols, args.scorecard)]
        cmd_scorecard(sel, runs=args.runs, at=args.date)
    else:
        ap.print_help()


if __name__ == "__main__":
    main()
