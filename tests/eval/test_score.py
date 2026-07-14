from eval.score import (roc_auc, mean_substrate_auroc, volume_matrix,
                        permutation_auroc, gate_filter)


def test_roc_auc_perfect_and_inverse_and_degenerate():
    assert roc_auc([(1, 0.9), (1, 0.8), (0, 0.2), (0, 0.1)]) == 1.0     # perfect
    assert roc_auc([(0, 0.9), (0, 0.8), (1, 0.2), (1, 0.1)]) == 0.0     # inverted
    assert roc_auc([(1, 0.5), (0, 0.5)]) == 0.5                          # all ties -> 0.5
    assert roc_auc([(1, 0.9), (1, 0.1)]) is None                        # one class -> None


def test_mean_substrate_auroc_averages_only_scorable_substrates():
    # 3 enzymes, 2 substrates. Substrate 0: scores track truth (AUROC 1.0).
    # Substrate 1: all-active truth -> unscorable, skipped.
    truth = {("e0", 0): 1, ("e1", 0): 0, ("e2", 0): 1,
             ("e0", 1): 1, ("e1", 1): 1, ("e2", 1): 1}
    scores = {("e0", 0): 5, ("e1", 0): 1, ("e2", 0): 4,
              ("e0", 1): 3, ("e1", 1): 2, ("e2", 1): 5}
    out = mean_substrate_auroc(scores, truth, ["e0", "e1", "e2"], n_substrates=2)
    assert out["n_substrates_scored"] == 1        # substrate 1 (all-active) skipped
    assert out["auroc"] == 1.0


def test_volume_matrix_broadcasts_constant_per_enzyme():
    vm = volume_matrix({"e0": 900.0, "e1": 100.0}, n_substrates=2)
    assert vm[("e0", 0)] == 900.0 and vm[("e0", 1)] == 900.0
    assert vm[("e1", 0)] == 100.0 and vm[("e1", 1)] == 100.0


def test_gate_filter_drops_low_anchor_enzymes():
    scores = {("e0", 0): 5, ("e1", 0): 3, ("e2", 0): 4}
    kept = gate_filter(scores, {"e0": 5, "e1": 2, "e2": 4}, min_anchor=4)
    assert set(kept) == {("e0", 0), ("e2", 0)}    # e1 (n_anchor 2) dropped


def test_permutation_auroc_is_reproducible_and_near_half():
    truth = {("e0", 0): 1, ("e1", 0): 0, ("e2", 0): 1, ("e3", 0): 0}
    scores = {("e0", 0): 4, ("e1", 0): 3, ("e2", 0): 2, ("e3", 0): 1}
    a = permutation_auroc(scores, truth, ["e0", "e1", "e2", "e3"], 1, rounds=200, rng_seed=7)
    b = permutation_auroc(scores, truth, ["e0", "e1", "e2", "e3"], 1, rounds=200, rng_seed=7)
    assert a == b                                 # deterministic under a fixed seed
    assert 0.2 < a["mean"] < 0.8                  # null centred near 0.5
