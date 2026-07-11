from katalistseek.core.discovery import _transfer_prompt, _pocket_geometry_summary
from katalistseek.core.pocket import Pocket, PocketGeometry
from katalistseek.provenance import Claim, Provenance


def _geom():
    prov = Provenance("fpocket 4.2.3 (computed)", "X", "u", "2026-07-11T00:00:00Z")
    return PocketGeometry(310.0, 22.0, 8.0, 120.0, 210.0, 0.6, 18, 4, Claim("s", "grounded", prov))


def test_geometry_summary_present_and_absent():
    pk = Pocket("X", "grounded", [], None, None, "n", geometry=_geom())
    s = _pocket_geometry_summary(pk)
    assert "vol" in s and "310" in s
    assert _pocket_geometry_summary(Pocket("X", "grounded", [], None, None, "n")) == ""


def test_transfer_prompt_includes_geometry_but_no_target():
    pk = Pocket("X", "grounded", [], None, None, "n", geometry=_geom())
    classes = [{"substrate": {"smiles": "CCO"}, "pocket": pk}]
    prompt = _transfer_prompt("added +2C", classes)
    assert "310" in prompt                      # measured volume reaches the model
    assert "CCO" in prompt                       # native substrate S is sent
    # name-blindness: no accession leaks through the summary
    assert "X" not in prompt.replace("added +2C", "")  # accession never rendered
