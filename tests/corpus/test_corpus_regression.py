"""Offline regression: replay each corpus molecule's cassette (no network, no LLM) and assert the
DETERMINISTIC band still matches the frozen ground truth. LLM breadth is the separate live
`python -m katalistseek.benchmark --scorecard` CLI, not this test."""
import os
import pytest
from katalistseek.benchmark.cassette import build_client
from katalistseek.benchmark.corpus import load_manifest, load_truth
from katalistseek.benchmark.runner import actual_rows
from katalistseek.benchmark.scorecard import deterministic_drift

CORPUS = os.path.join("tests", "corpus")


def _molecules_with_truth():
    manifest = os.path.join(CORPUS, "corpus.json")
    if not os.path.exists(manifest):
        return []
    out = []
    for m in load_manifest(manifest):
        truth = os.path.join(CORPUS, "cards", f"{m.name}.truth.csv")
        cassette = os.path.join(CORPUS, "cards", f"{m.name}.cassette.json")
        if os.path.exists(truth) and os.path.exists(cassette) and m.analogues:
            out.append(m)
    return out


@pytest.mark.parametrize("mol", _molecules_with_truth(), ids=lambda m: m.name)
def test_deterministic_band_matches_truth(mol):
    client, _ = build_client(os.path.join(CORPUS, "cards", f"{mol.name}.cassette.json"), mode="replay")
    try:
        rows = actual_rows(mol, client=client, llm=None)     # deterministic band only
    finally:
        client.close()
    truth = load_truth(os.path.join(CORPUS, "cards", f"{mol.name}.truth.csv"))
    drift = deterministic_drift(rows, truth)
    assert drift == [], f"deterministic drift for {mol.name}: {drift}"
