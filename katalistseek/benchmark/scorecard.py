"""Diff actual pipeline output vs the frozen ground-truth table. Deterministic band -> hard drift
list; LLM band -> breadth % (averaged over N runs), skipping truth cells left blank (unadjudicated)."""
from __future__ import annotations
from .corpus import DETERMINISTIC_COLS, LLM_COLS


def _index(rows):
    return {r["analogue_id"]: r for r in rows}


def deterministic_drift(actual_rows, truth_rows) -> list:
    truth = _index(truth_rows)
    drift = []
    for a in actual_rows:
        t = truth.get(a["analogue_id"])
        if t is None:
            continue
        for col in DETERMINISTIC_COLS:
            exp = str(t.get(col, ""))
            if exp == "":
                continue                                  # unverified deterministic cell -> skip
            got = str(a.get(col, ""))
            if got != exp:
                drift.append({"analogue_id": a["analogue_id"], "column": col,
                              "expected": exp, "actual": got})
    return drift


def llm_breadth(actual_runs, truth_rows) -> dict:
    """actual_runs: list of per-run row-lists. Returns {col: fraction of (analogue,run) pairs whose
    value matches the adjudicated truth}. Columns with no adjudicated truth cell are omitted."""
    truth = _index(truth_rows)
    hits, total = {c: 0 for c in LLM_COLS}, {c: 0 for c in LLM_COLS}
    for run in actual_runs:
        for a in run:
            t = truth.get(a["analogue_id"])
            if t is None:
                continue
            for col in LLM_COLS:
                exp = str(t.get(col, ""))
                if exp == "":
                    continue                              # not adjudicated -> not scored
                total[col] += 1
                if str(a.get(col, "")) == exp:
                    hits[col] += 1
    return {c: hits[c] / total[c] for c in LLM_COLS if total[c]}


def render_report(molecule_name, drift, breadth, rows) -> str:
    lines = [f"# Scorecard — {molecule_name}", ""]
    lines.append(f"**Deterministic drift:** {len(drift)}")
    for d in drift:
        lines.append(f"- {d['analogue_id']}.{d['column']}: expected `{d['expected']}`, got `{d['actual']}`")
    lines.append("")
    lines.append("**LLM breadth:**")
    for col, frac in sorted(breadth.items()):
        lines.append(f"- {col}: {frac:.0%}")
    lines.append("")
    lines.append("| analogue | role | bucket | relevance_tier | transfer_feasible | routeB_one_step |")
    lines.append("|---|---|---|---|---|---|")
    for r in rows:
        lines.append(f"| {r['analogue_id']} | {r.get('role','')} | {r.get('bucket','')} | "
                     f"{r.get('relevance_tier','')} | {r.get('transfer_feasible','')} | {r.get('routeB_one_step','')} |")
    return "\n".join(lines)
