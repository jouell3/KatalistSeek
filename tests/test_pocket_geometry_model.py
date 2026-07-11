from katalistseek.core.pocket import Pocket, PocketGeometry
from katalistseek.provenance import Claim, Provenance
from katalistseek.serialize import _convert

def _geom():
    prov = Provenance("fpocket 4.2.3 (computed)", "P41088", "https://alphafold.ebi.ac.uk/x", "2026-07-11T00:00:00Z")
    return PocketGeometry(volume=310.0, hydrophobicity=22.0, polarity=8.0, polar_sasa=120.0,
                          apolar_sasa=210.0, druggability=0.6, n_lining_residues=18, residue_overlap=4,
                          geometry=Claim("vol=310Å³", "grounded", prov))

def test_pocket_geometry_serializes_with_grounded_claim():
    pk = Pocket("P41088", "grounded", [], None, None, "note", geometry=_geom())
    d = _convert(pk)
    assert d["geometry"]["volume"] == 310.0
    assert d["geometry"]["residue_overlap"] == 4
    assert d["geometry"]["geometry"]["label"] == "grounded"
    assert d["geometry"]["geometry"]["provenance"]["source"] == "fpocket 4.2.3 (computed)"

def test_pocket_geometry_none_serializes_as_none():
    pk = Pocket("P41088", "grounded", [], None, None, "note")
    assert _convert(pk)["geometry"] is None
