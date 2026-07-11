import shutil
from pathlib import Path
from katalistseek.clients.fpocket import run_fpocket, parse_info, FpocketCavity, _read_lining_positions

FIX = Path(__file__).parent / "fixtures" / "fpocket_chi_p41088.info.txt"
POCKET1_ATM = Path(__file__).parent / "fixtures" / "fpocket_chi_p41088_pocket1_atm.pdb"


def test_read_lining_positions_from_real_fixture(tmp_path):
    # Real recorded fpocket pocket-1 atom file for CHI P41088 (the anchored cavity). Locks the
    # fixed-column residue parse against genuine fpocket PDB output — the CHI grounded binding
    # residues (T59/Y117/N124/S201) MUST appear in the cavity's lining set, or anchoring silently
    # yields zero overlap and no geometry (the exact bug the CIF-vs-PDB output-naming caused).
    pockets = tmp_path / "pockets"
    pockets.mkdir()
    shutil.copy(POCKET1_ATM, pockets / "pocket1_atm.pdb")
    lining = _read_lining_positions(str(pockets))
    assert 1 in lining
    assert {59, 117, 124, 201} <= lining[1]

def test_parse_info_extracts_normalized_descriptors():
    pockets = parse_info(FIX.read_text())
    assert pockets, "at least one pocket parsed"
    d = pockets[0]
    assert "volume" in d and isinstance(d["volume"], float)
    assert "hydrophobicity" in d
    assert "druggability" in d

def test_run_fpocket_missing_binary_returns_empty():
    def boom(_cif):
        raise FileNotFoundError("fpocket not installed")
    assert run_fpocket("dummy", runner=boom) == []

def test_run_fpocket_uses_injected_runner():
    # runner returns (info_text, {pocket_index: {lining positions}})
    fake = (FIX.read_text(), {1: {59, 124, 201}})
    cavities = run_fpocket("dummy", runner=lambda _cif: fake)
    assert len(cavities) >= 1
    assert isinstance(cavities[0], FpocketCavity)
    assert cavities[0].lining_positions == {59, 124, 201}
    assert cavities[0].descriptors["volume"] > 0
