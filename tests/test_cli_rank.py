from katalistseek import cli
from tests.test_relevance_eval import NARINGENIN, _CorrectLLM


def test_cli_rank_prints_tiers_biosynthesis_first(monkeypatch, capsys):
    monkeypatch.setattr(cli, "run_mode1", lambda name: NARINGENIN)
    monkeypatch.setattr("katalistseek.core.relevance.make_llm", lambda *a, **k: _CorrectLLM())
    rc = cli.main(["naringenin", "--rank"])
    out = capsys.readouterr().out
    assert rc == 0
    assert "on_pathway_biosynthesis" in out and "incidental_release" in out
    # biosynthesis tier printed before the incidental one
    assert out.index("on_pathway_biosynthesis") < out.index("incidental_release")
    assert "P41088" in out and "P09848" in out                # candidates still listed
