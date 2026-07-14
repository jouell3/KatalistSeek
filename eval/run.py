# eval/run.py
"""Orchestrate the validation end to end and write one honest report. Runs the shipped
reasoning against the ground-truth matrix, computes the LLM AUROC plus the two Bar-B
baselines (volume, permutation null) across a swept anchoring gate, and never hides the
skipped count. Family-agnostic: point it at any enzyme-datasets *_binary.csv."""
from __future__ import annotations
import csv
import os
from eval.datasets import load_matrix
from eval.structures import resolve_structures
from eval.pockets import resolve_reference, build_pocket_rows
from eval.predict import predict_scores
from eval.score import (mean_substrate_auroc, volume_matrix, permutation_auroc, gate_filter)
from katalistseek.model import make_llm


def _gate_values(gates, ref_n):
    out = {}
    for g in gates:
        if g == "all":
            out["all"] = ref_n
        elif g == "half":
            out["half"] = max(1, ref_n // 2)
        else:
            out[str(g)] = int(g)
    return out


def run_validation(csv_path, *, refseq_fasta, reference_query, backend, native_context, gates, name="") -> dict:
    ds = load_matrix(csv_path, name=name)
    structures = resolve_structures(ds, refseq_fasta=refseq_fasta)
    n_mapped = sum(1 for v in structures.values() if v)
    ref_acc, ref_pos = resolve_reference(reference_query)
    rows = build_pocket_rows(ds, structures, ref_acc, ref_pos)
    scorable = [r for r in rows if r["descriptors"]]
    llm = make_llm(backend)
    scores = predict_scores(ds, rows, llm=llm, native_context=native_context)

    enzyme_ids = [r["enzyme_id"] for r in rows]
    n_anchor = {r["enzyme_id"]: r["n_anchor"] for r in rows}
    volume = {r["enzyme_id"]: r["descriptors"]["volume"] for r in scorable}
    vol_scores = volume_matrix(volume, len(ds.substrates))

    sweep = []
    for label, thr in _gate_values(gates, len(ref_pos)).items():
        g_llm = gate_filter(scores, n_anchor, thr)
        g_vol = gate_filter(vol_scores, n_anchor, thr)
        llm_auc = mean_substrate_auroc(g_llm, ds.truth, enzyme_ids, len(ds.substrates))
        vol_auc = mean_substrate_auroc(g_vol, ds.truth, enzyme_ids, len(ds.substrates))
        null = permutation_auroc(g_llm, ds.truth, enzyme_ids, len(ds.substrates),
                                 rounds=1000, rng_seed=0)
        n_kept = len({e for (e, _s) in g_llm})
        sweep.append({"gate": label, "min_anchor": thr, "n_enzymes": n_kept,
                      "llm_auroc": llm_auc["auroc"], "volume_auroc": vol_auc["auroc"],
                      "null_mean": null["mean"], "null_p95": null["p95"],
                      "n_substrates_scored": llm_auc["n_substrates_scored"]})

    return {"name": name, "reference": ref_acc, "reference_residues": len(ref_pos),
            "backend": backend, "model": getattr(llm, "model", "?"),
            "n_enzymes": len(ds.enzymes), "n_substrates": len(ds.substrates),
            "n_mapped_structures": n_mapped, "n_scorable_pockets": len(scorable),
            "anchor_distribution": sorted(n_anchor.values()),
            "sweep": sweep, "scores": scores, "rows": rows, "dataset": ds}


def write_report(results, out_dir) -> str:
    os.makedirs(out_dir, exist_ok=True)
    matrix_path = os.path.join(out_dir, "predicted_matrix.csv")
    ds = results["dataset"]
    with open(matrix_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["enzyme_id", "substrate_idx", "predicted_score", "truth"])
        for (eid, sidx), score in sorted(results["scores"].items()):
            w.writerow([eid, sidx, score, ds.truth.get((eid, sidx), "")])

    lines = [f"# Pocket-reasoning validation — {results['name']}", "",
             f"- reference: {results['reference']} ({results['reference_residues']} grounded pocket residues)",
             f"- model: {results['backend']} / {results['model']}",
             f"- enzymes: {results['n_enzymes']} · substrates: {results['n_substrates']}",
             f"- structures mapped (RefSeq->UniProt->AlphaFold): {results['n_mapped_structures']}/{results['n_enzymes']}",
             f"- pockets scorable: {results['n_scorable_pockets']}",
             f"- anchor-count distribution: {results['anchor_distribution']}", "",
             "## AUROC vs gate (Bar B: LLM must beat BOTH volume and null)", "",
             "| gate | min_anchor | enzymes | substrates | LLM AUROC | volume AUROC | null mean | null p95 |",
             "|------|-----------|---------|-----------|-----------|--------------|-----------|----------|"]
    for s in results["sweep"]:
        def _f(x): return f"{x:.3f}" if isinstance(x, float) else str(x)
        lines.append(f"| {s['gate']} | {s['min_anchor']} | {s['n_enzymes']} | "
                     f"{s['n_substrates_scored']} | {_f(s['llm_auroc'])} | {_f(s['volume_auroc'])} | "
                     f"{_f(s['null_mean'])} | {_f(s['null_p95'])} |")
    lines += ["", "## Caveats",
              "- Artificial pNP-ester substrates: tests acyl-tunnel accommodation, narrower than NP promiscuity.",
              "- Single-family pilot (thiolase); one number until other families run.",
              "- RefSeq->UniProt->AlphaFold coverage reduces N (~45% on OleA); skipped enzymes are counted above.",
              "- Reasoning uses gross descriptors; a null/negative result demotes pocket-fit to 'context, not verdict'."]
    report_path = os.path.join(out_dir, "report.md")
    with open(report_path, "w") as f:
        f.write("\n".join(lines) + "\n")
    return report_path


if __name__ == "__main__":
    # Backend from env: default local (free). Set KATALISTSEEK_MODEL_BACKEND=anthropic for the
    # cloud second opinion (billed — needs ANTHROPIC_API_KEY). Cloud results write to a separate
    # dir so the local-model report is preserved for side-by-side comparison.
    backend = os.environ.get("KATALISTSEEK_MODEL_BACKEND", "ollama")
    out_dir = "eval/out/cloud" if backend == "anthropic" else "eval/out"
    res = run_validation("eval/data/olea_binary.csv",
                         refseq_fasta="eval/data/refseq/olea_notag.fasta",
                         reference_query="OleA Xanthomonas campestris",
                         backend=backend,
                         native_context="CCCCCCCCCCCC(=O)O",
                         gates=(1, 2, 3, "half", "all"),
                         name="olea")
    print(f"backend: {backend} -> report:", write_report(res, out_dir))
