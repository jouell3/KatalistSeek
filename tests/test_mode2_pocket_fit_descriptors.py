import types
from katalistseek.core import mode2_pocket_fit as M


class _Geo:
    def __init__(self, vol): self._vol = vol
    def to_dict(self): return {"volume": self._vol, "hydrophobicity": 12.0, "polarity": 20.0,
                               "polar_sasa": 100.0, "apolar_sasa": 200.0, "druggability": 0.6}


def _pocket(residues, geometry):
    return types.SimpleNamespace(accession="X", tier="grounded",
                                 residues=residues, structure={"x": 1}, note="", geometry=geometry)


def test_resolve_family_descriptors_grounded_and_skipped(monkeypatch):
    # member A grounds a pocket + geometry; member B has no residues -> skipped with a note
    def fake_resolve_pocket(acc, client=None):
        return _pocket(residues=[object()], geometry=None) if acc == "A" else _pocket(residues=[], geometry=None)
    monkeypatch.setattr(M, "resolve_pocket", fake_resolve_pocket)
    monkeypatch.setattr(M, "fetch_prediction", lambda acc, client=None: {"pdb_url": "u"})
    monkeypatch.setattr(M, "fetch_structure", lambda url, client=None: "PDBTEXT")
    monkeypatch.setattr(M, "resolve_pocket_geometry",
                        lambda pk, pdb, **k: _pocket(residues=pk.residues, geometry=_Geo(1400.0)))
    members = [{"accession": "A", "protein_name": "chi", "organism": "at", "is_seed": True},
               {"accession": "B", "protein_name": "hom", "organism": "os", "is_seed": False}]
    rows = M.resolve_family_pocket_descriptors(members)
    assert rows[0]["index"] == 0 and rows[0]["is_seed"] is True
    assert rows[0]["descriptors"]["volume"] == 1400.0
    assert rows[1]["descriptors"] is None and rows[1]["note"]          # honest skip, never scored
