"""Pure scoring for the pocket-reasoning validation harness. No I/O, no network — every
function is deterministic and unit-tested. AUROC is the primary metric (per-substrate,
averaged); the volume matrix and the permutation null are the two Bar-B baselines the
reasoning must beat; gate_filter powers the swept anchoring-coverage curve."""
from __future__ import annotations
import random


def roc_auc(pairs) -> float | None:
    """AUROC of binary labels vs scores via average-rank Mann-Whitney U. pairs: list of
    (label 0/1, score). None if either class is absent."""
    pos = [s for l, s in pairs if l == 1]
    neg = [s for l, s in pairs if l == 0]
    if not pos or not neg:
        return None
    ordered = sorted(s for _, s in pairs)
    ranks, i, n = {}, 0, len(ordered)
    while i < n:                                   # average ranks for ties (1-based)
        j = i
        while j < n and ordered[j] == ordered[i]:
            j += 1
        avg = (i + 1 + j) / 2.0
        ranks[ordered[i]] = avg
        i = j
    sum_pos = sum(ranks[s] for s in pos)
    return (sum_pos - len(pos) * (len(pos) + 1) / 2.0) / (len(pos) * len(neg))


def _substrate_pairs(scores, truth, enzyme_ids, sub_idx):
    return [(truth[(e, sub_idx)], scores[(e, sub_idx)])
            for e in enzyme_ids
            if (e, sub_idx) in scores and (e, sub_idx) in truth]


def mean_substrate_auroc(scores, truth, enzyme_ids, n_substrates) -> dict:
    per = []
    for s in range(n_substrates):
        pairs = _substrate_pairs(scores, truth, enzyme_ids, s)
        auc = roc_auc(pairs) if len(pairs) >= 2 else None
        per.append({"substrate": s, "auroc": auc, "n_scored": len(pairs)})
    scored = [p["auroc"] for p in per if p["auroc"] is not None]
    return {"auroc": (sum(scored) / len(scored)) if scored else None,
            "n_substrates_scored": len(scored), "per_substrate": per}


def volume_matrix(volume_by_enzyme, n_substrates) -> dict:
    return {(e, s): float(v) for e, v in volume_by_enzyme.items() for s in range(n_substrates)}


def gate_filter(scores, n_anchor_by_enzyme, min_anchor) -> dict:
    return {(e, s): v for (e, s), v in scores.items()
            if n_anchor_by_enzyme.get(e, 0) >= min_anchor}


def permutation_auroc(scores, truth, enzyme_ids, n_substrates, *, rounds=1000, rng_seed=0) -> dict:
    rng = random.Random(rng_seed)
    vals = []
    for _ in range(rounds):
        shuffled = {}
        for s in range(n_substrates):
            present = [e for e in enzyme_ids if (e, s) in scores]
            perm = present[:]
            rng.shuffle(perm)
            for src, dst in zip(present, perm):
                shuffled[(dst, s)] = scores[(src, s)]
        out = mean_substrate_auroc(shuffled, truth, enzyme_ids, n_substrates)
        if out["auroc"] is not None:
            vals.append(out["auroc"])
    vals.sort()
    mean = sum(vals) / len(vals) if vals else 0.5
    p95 = vals[min(len(vals) - 1, int(0.95 * len(vals)))] if vals else 0.5
    return {"mean": mean, "p95": p95}
