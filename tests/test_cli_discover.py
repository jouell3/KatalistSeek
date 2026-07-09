from katalistseek import cli


def test_cli_discover_prints_tiers(monkeypatch, capsys):
    result = {"target": "Oc1ccccc1", "refused": False, "reasoning_error": None, "substrate_homologue": [],
              "message": "1 route", "product_homologue": [{"analog": type("C", (), {"value": "A1"})(), "analog_name": "benzene-ish",
                  "core_fraction": 0.9, "transformation": {"reaction_class": "hydroxylation", "rationale": "x"},
                  "classes": [type("K", (), {"get": lambda self, k, d=None: {"ec": "5.5.1.6", "representative": "E1",
                      "verdict": type("V", (), {"feasible": "plausible", "confidence": "medium", "rationale": "room",
                          "substrate_smiles": "c1ccccc1"})()}.get(k, d)})()]}]}
    monkeypatch.setattr(cli, "run_mode1", lambda name: {"smiles": type("C", (), {"value": "Oc1ccccc1"})(), "grounded": False, "message": "not grounded", "natural_signal": None})
    monkeypatch.setattr("katalistseek.core.discovery.run_discovery", lambda *a, **k: result)
    rc = cli.main(["some-novel-molecule", "--discover"])
    out = capsys.readouterr().out
    # product-homologue route (analog A1) printed with its verdict + grounded substrate line
    assert "hydroxylation" in out and "plausible" in out and "A1" in out
    assert "EC 5.5.1.6" in out
    assert "substrate S [grounded]: c1ccccc1" in out
