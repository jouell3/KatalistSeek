import gemmi
from katalistseek.core.pocket import (
    _plddt_by_position, _transfer_positions, PocketResidue, Pocket,
)
from katalistseek.provenance import Provenance, Claim, now_iso


def _pdb(plddts):
    """Synthetic single-chain structure, one CA per residue, b_iso = pLDDT."""
    st = gemmi.Structure()
    model = gemmi.Model("1")
    chain = gemmi.Chain("A")
    for i, b in enumerate(plddts, start=1):
        res = gemmi.Residue()
        res.name = "ALA"
        res.seqid = gemmi.SeqId(str(i))
        atom = gemmi.Atom()
        atom.name = "CA"
        atom.element = gemmi.Element("C")
        atom.pos = gemmi.Position(i * 3.8, 0.0, 0.0)
        atom.b_iso = b
        atom.occ = 1.0
        res.add_atom(atom)
        chain.add_residue(res)
    model.add_chain(chain)
    st.add_model(model)
    return st.make_pdb_string()


def test_plddt_by_position_reads_b_factor():
    text = _pdb([40.0, 90.0, 55.5])
    assert _plddt_by_position(text) == {1: 40.0, 2: 90.0, 3: 55.5}


def test_transfer_positions_maps_through_deletion():
    # template MKTAYIAKQRQ ; target MKTAKQRQ drops template 5,6,7 (YIA)
    mapping, identity = _transfer_positions("MKTAYIAKQRQ", "MKTAKQRQ", [2, 9])
    assert mapping == {2: 2, 9: 6}
    assert identity == 1.0  # all aligned columns identical


def test_transfer_positions_drops_positions_in_deletion():
    mapping, _ = _transfer_positions("MKTAYIAKQRQ", "MKTAKQRQ", [6])  # 6 is in the gap
    assert mapping == {}


def test_dataclasses_construct():
    prov = Provenance("UniProt", "X99999", "http://x", now_iso())
    r = PocketResidue(190, "H", "binding", 88.0, Claim(190, "grounded", prov))
    p = Pocket("X99999", "grounded", [r], None, None, "note")
    assert p.residues[0].amino_acid == "H" and p.tier == "grounded"
