"""CLI wiring tests: lock the bootstrap-vs-regression cassette modes. --generate must TOP UP
(mode='record' + save) so the LLM band's DB fetches (pockets) get cached; --scorecard must be
strict REPLAY (offline). A revert of either mode is a silent corpus-integrity bug, so assert them."""
import katalistseek.benchmark.__main__ as M
from katalistseek.benchmark.corpus import Molecule


class _Client:
    def close(self): pass


class _Cas:
    def __init__(self): self.entries = {}; self.saved = False
    def save(self): self.saved = True


def test_cmd_generate_tops_up_in_record_mode_and_saves(monkeypatch):
    seen = {}
    cas = _Cas()
    def fake_build(path, *, mode):
        seen["mode"] = mode
        return _Client(), cas
    order = []
    monkeypatch.setattr(M, "build_client", fake_build)
    monkeypatch.setattr(M, "make_llm", lambda *a, **k: object())
    monkeypatch.setattr(M, "actual_rows", lambda mol, **k: (order.append("actual_rows"), [{"analogue_id": "A"}])[1])
    dumped = {}
    def fake_dump(path, rows):
        order.append("dump_truth"); dumped["rows"] = rows
    monkeypatch.setattr(M, "dump_truth", fake_dump)
    # record save order: save() must happen before dump_truth (cassette persisted, then truth written)
    real_save = cas.save
    monkeypatch.setattr(cas, "save", lambda: (order.append("save"), real_save())[1])

    M.cmd_generate(Molecule(name="x", smiles="C", analogues=[]))

    assert seen["mode"] == "record"                 # top-up, NOT strict replay
    assert cas.saved is True
    assert order == ["actual_rows", "save", "dump_truth"]
    assert dumped["rows"] == [{"analogue_id": "A"}]


def test_cmd_scorecard_uses_strict_replay(monkeypatch):
    seen = {}
    def fake_build(path, *, mode):
        seen["mode"] = mode
        return _Client(), _Cas()
    monkeypatch.setattr(M, "build_client", fake_build)
    monkeypatch.setattr(M, "make_llm", lambda *a, **k: object())
    monkeypatch.setattr(M, "load_truth", lambda p: [])
    monkeypatch.setattr(M, "actual_rows", lambda mol, **k: [])
    monkeypatch.setattr(M, "deterministic_drift", lambda a, t: [])
    monkeypatch.setattr(M, "llm_breadth", lambda runs, t: {})
    monkeypatch.setattr(M, "render_report", lambda *a: "report")

    M.cmd_scorecard([Molecule(name="x", smiles="C", analogues=[])], runs=1, at=None)

    assert seen["mode"] == "replay"                 # scoring is fully offline
