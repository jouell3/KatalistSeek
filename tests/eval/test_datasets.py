import textwrap
from eval.datasets import load_matrix, Dataset


def _write_csv(tmp_path):
    p = tmp_path / "toy_binary.csv"
    p.write_text(textwrap.dedent("""\
        ,SEQ,SUBSTRATES,Activity
        0,MAAA,CCO,1
        1,MBBB,CCO,0
        2,MAAA,CCC,0
        3,MBBB,CCC,1
    """))
    return str(p)


def test_load_matrix_builds_grid(tmp_path):
    ds = load_matrix(_write_csv(tmp_path), name="toy")
    assert isinstance(ds, Dataset) and ds.name == "toy"
    assert ds.enzymes == {"e0": "MAAA", "e1": "MBBB"}       # unique SEQ, first-seen order
    assert ds.substrates == ["CCO", "CCC"]                   # unique SUBSTRATES, first-seen order
    assert ds.truth[("e0", 0)] == 1 and ds.truth[("e1", 0)] == 0
    assert ds.truth[("e0", 1)] == 0 and ds.truth[("e1", 1)] == 1
    assert len(ds.truth) == 4                                # complete 2x2 grid


def test_load_matrix_counts_full_olea_shape_is_generic(tmp_path):
    # a 3-enzyme x 2-substrate block loads as a 6-cell grid regardless of family
    p = tmp_path / "x.csv"
    p.write_text("idx,SEQ,SUBSTRATES,Activity\n"
                 "0,MA,S1,1\n1,MB,S1,0\n2,MC,S1,1\n0,MA,S2,0\n1,MB,S2,1\n2,MC,S2,0\n")
    ds = load_matrix(str(p))
    assert len(ds.enzymes) == 3 and len(ds.substrates) == 2 and len(ds.truth) == 6
