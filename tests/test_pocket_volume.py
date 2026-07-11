from katalistseek.core import pocket_volume

# fpocket info.txt with two pockets; runner returns (info_text, {idx: lining_positions}).
_INFO = """Pocket 1 :
	Volume : 900.0
	Hydrophobicity score : 10.0
	Polarity score : 12.0
	Polar SASA : 100.0
	Apolar SASA : 200.0
	Druggability Score : 0.40
Pocket 2 :
	Volume : 1500.0
	Hydrophobicity score : 18.0
	Polarity score : 19.0
	Polar SASA : 150.0
	Apolar SASA : 260.0
	Druggability Score : 0.67
"""

def _runner(positions_by_pocket):
    def run(_structure_text):
        return _INFO, positions_by_pocket
    return run

def test_picks_cavity_overlapping_transferred_residues():
    # transferred residues 50,60,70 line pocket 2 -> its descriptors are returned
    runner = _runner({1: {5, 6, 7}, 2: {50, 60, 70}})
    got = pocket_volume.anchored_descriptors("PDBTEXT", [50, 60, 70], accession="P1", runner=runner)
    assert got["volume"] == 1500.0
    assert got["druggability"] == 0.67
    assert got["residue_overlap"] == 3
    assert got["n_anchor"] == 3

def test_all_gap_transfer_is_skipped():
    got = pocket_volume.anchored_descriptors("PDBTEXT", [None, None], accession="P1", runner=_runner({1: {5}}))
    assert "skipped" in got and "no pocket residues" in got["skipped"].lower()

def test_no_overlapping_cavity_is_skipped():
    # transferred residues overlap no cavity's lining -> honest skip, not a guessed cavity
    runner = _runner({1: {5, 6}, 2: {7, 8}})
    got = pocket_volume.anchored_descriptors("PDBTEXT", [900, 901], accession="P1", runner=runner)
    assert "skipped" in got

def test_no_cavities_is_skipped():
    runner = lambda _t: ("", {})   # fpocket found nothing
    got = pocket_volume.anchored_descriptors("PDBTEXT", [1, 2], accession="P1", runner=runner)
    assert "skipped" in got
