"""SMILES-input path for Mode-1: start from a grounded structure (an analogue the user clicked),
not a name. THE ONE RULE: the structure is reused, provenance is honest, nothing is recalled."""
import pytest
from katalistseek.core import modes


class _StubClient:
    """Never used: the SMILES path must NOT call name_to_smiles (which would hit the network)."""


def test_smiles_path_skips_name_resolution(monkeypatch):
    # If run_mode1 tried to resolve by name, this would raise — proving the SMILES path bypassed it.
    def _boom(*a, **k):
        raise AssertionError("name_to_smiles must not be called when a SMILES is supplied")
    monkeypatch.setattr(modes, "name_to_smiles", _boom)
    # Stub the downstream network calls so the test is offline + deterministic.
    monkeypatch.setattr(modes, "is_natural_product", lambda smiles, client=None: {"label": "natural", "color": "#1a7f37", "organisms": []})
    monkeypatch.setattr(modes, "query_rhea", lambda smiles, client=None: {"matches": []})
    out = modes.run_mode1("naringenin", smiles="C1[C@H](OC2=CC(=CC(=C2C1=O)O)O)C3=CC=C(C=C3)O", label="naringenin")
    assert out["target"] == "naringenin"
    assert out["smiles"] is not None
    assert out["smiles"].value  # a canonical SMILES string
    assert out["smiles"].provenance.source == "provided structure"


def test_bad_smiles_refuses_not_raises(monkeypatch):
    monkeypatch.setattr(modes, "name_to_smiles", lambda *a, **k: (_ for _ in ()).throw(AssertionError("no name path")))
    out = modes.run_mode1("junk", smiles="not-a-smiles", label="junk")
    assert out["grounded"] is False
    assert "structure" in out["message"].lower()


def test_name_path_unchanged_when_no_smiles(monkeypatch):
    monkeypatch.setattr(modes, "name_to_smiles", lambda name, client=None: {"error": "PubChem down"})
    out = modes.run_mode1("whatever")   # no smiles -> name path -> honest failure
    assert out["grounded"] is False
    assert "resolve" in out["message"].lower()
