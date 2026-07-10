from katalistseek.benchmark import scorecard as S


def _row(aid, **cells):
    base = {"analogue_id": aid, "analogue_smiles": "s", "analogue_name": aid,
            "oligomer_drop": "False", "grounded": "True", "appears_as_product": "True",
            "appears_as_substrate": "False", "role": "product_sibling", "bucket": "product_homologue",
            "relevance_tier": "on_pathway_biosynthesis", "transfer_feasible": "plausible",
            "routeB_one_step": "", "notes": ""}
    base.update({k: str(v) for k, v in cells.items()})
    return base


def test_deterministic_drift_flags_changed_cell():
    truth = [_row("A", role="product_sibling")]
    actual = [_row("A", role="substrate")]                # role drifted
    drift = S.deterministic_drift(actual, truth)
    assert len(drift) == 1 and drift[0]["column"] == "role"
    assert drift[0]["expected"] == "product_sibling" and drift[0]["actual"] == "substrate"


def test_deterministic_drift_none_when_matching():
    truth = [_row("A")]
    assert S.deterministic_drift([_row("A")], truth) == []


def test_llm_breadth_averages_over_runs():
    truth = [_row("A", transfer_feasible="plausible")]
    run_hit = [_row("A", transfer_feasible="plausible")]
    run_miss = [_row("A", transfer_feasible="unlikely")]
    breadth = S.llm_breadth([run_hit, run_hit, run_miss], truth)   # 2/3 on transfer_feasible
    assert abs(breadth["transfer_feasible"] - 2/3) < 1e-6


def test_llm_breadth_skips_unadjudicated_truth():
    truth = [_row("A", relevance_tier="")]                # blank truth cell = not adjudicated
    breadth = S.llm_breadth([[_row("A", relevance_tier="incidental_release")]], truth)
    assert "relevance_tier" not in breadth or breadth["relevance_tier"] is None


def test_render_report_is_markdown():
    md = S.render_report("pinocembrin", [], {"transfer_feasible": 1.0}, [_row("A")])
    assert "pinocembrin" in md and "transfer_feasible" in md
