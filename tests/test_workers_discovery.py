import katalistseek.workers as W


class _Handle:
    def __init__(self): self.result = None; self.progress = None
    def set_result(self, r): self.result = r
    def set_progress(self, d, t): self.progress = (d, t)


def test_discovery_survey_worker_serializes_two_sections(monkeypatch):
    monkeypatch.setattr(W, "survey_analogs", lambda target, max_analogues=None: {
        "target": target, "section1": [{"analog_smiles": "c1ccccc1", "product_reactions": [], "substrate_reactions": []}],
        "section2": [], "refused": False, "message": "1 analog"})
    h = _Handle()
    W.discovery_survey_worker(h, "CCO", 25)
    assert h.result["section1"][0]["analog_smiles"] == "c1ccccc1"
    assert h.result["refused"] is False and h.progress == (1, 1)
