import dataclasses
from katalistseek.core.pocket import Pocket, PocketResidue, resolve_pocket_geometry
from katalistseek.clients.fpocket import FpocketCavity
from katalistseek.provenance import Claim, Provenance


def _res(pos):
    prov = Provenance("UniProt", "P41088", "https://uniprot.org/x", "2026-07-11T00:00:00Z")
    return PocketResidue(pos, "A", "binding", 95.0, Claim(pos, "grounded", prov))


def _pk(positions, tier="grounded"):
    prov = Provenance("AlphaFold", "P41088", "https://alphafold.ebi.ac.uk/x", "2026-07-11T00:00:00Z")
    return Pocket("P41088", tier, [_res(p) for p in positions], Claim("m", "grounded", prov), None, "note")


def test_anchors_highest_overlap_cavity(monkeypatch):
    import katalistseek.core.pocket as P
    cavs = [FpocketCavity({"volume": 100.0, "hydrophobicity": 1.0, "polarity": 1.0,
                           "polar_sasa": 1.0, "apolar_sasa": 1.0, "druggability": 0.1}, {999}),
            FpocketCavity({"volume": 310.0, "hydrophobicity": 22.0, "polarity": 8.0,
                           "polar_sasa": 120.0, "apolar_sasa": 210.0, "druggability": 0.6},
                          {59, 124, 201})]
    monkeypatch.setattr(P, "run_fpocket", lambda cif, runner=None: cavs)
    out = resolve_pocket_geometry(_pk([59, 124, 201, 300]), "cif")
    assert out.geometry is not None
    assert out.geometry.volume == 310.0
    assert out.geometry.residue_overlap == 3
    assert out.geometry.geometry.label == "grounded"


def test_no_overlap_returns_none(monkeypatch):
    import katalistseek.core.pocket as P
    cavs = [FpocketCavity({"volume": 100.0}, {999})]
    monkeypatch.setattr(P, "run_fpocket", lambda cif, runner=None: cavs)
    out = resolve_pocket_geometry(_pk([59, 124]), "cif")
    assert out.geometry is None
    assert "no cavity" in out.note.lower()


def test_tier_none_short_circuits(monkeypatch):
    import katalistseek.core.pocket as P
    called = {"n": 0}
    monkeypatch.setattr(P, "run_fpocket", lambda cif, runner=None: called.__setitem__("n", 1) or [])
    out = resolve_pocket_geometry(_pk([], tier="none"), "cif")
    assert out.geometry is None
    assert called["n"] == 0   # fpocket never invoked when there are no grounded residues
