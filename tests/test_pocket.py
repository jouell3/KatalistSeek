import httpx
import gemmi
from katalistseek.core.pocket import (
    _plddt_by_position, _transfer_positions, _note, PocketResidue, Pocket,
    resolve_pocket,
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


# Reuse _pdb() defined above. Target sequence has residues at positions 2 and 3.
_TARGET_SEQ = "MKTAYIAKQR"
_TARGET_PRED = [{
    "entryId": "AF-X99999-F1",
    "cifUrl": "https://alphafold.ebi.ac.uk/files/AF-X99999-F1-model_v6.cif",
    "pdbUrl": "https://alphafold.ebi.ac.uk/files/AF-X99999-F1-model_v6.pdb",
    "uniprotSequence": _TARGET_SEQ, "globalMetricValue": 80.0, "latestVersion": 6,
}]
_TARGET_FEATURES = {"features": [
    {"type": "Binding site", "location": {"start": {"value": 2}, "end": {"value": 3}},
     "ligand": {"name": "substrate"}},
]}
_TARGET_CIF = _pdb([95.0, 60.0, 88.0, 90.0, 90.0, 90.0, 90.0, 90.0, 90.0, 90.0])


def _grounded_handler(req):
    host, path = req.url.host, req.url.path
    if "alphafold.ebi.ac.uk" in host and path.startswith("/api/prediction"):
        return httpx.Response(200, json=_TARGET_PRED)
    if "alphafold.ebi.ac.uk" in host and path.endswith(".cif"):
        return httpx.Response(200, text=_TARGET_CIF)
    if "rest.uniprot.org" in host:
        return httpx.Response(200, json=_TARGET_FEATURES)
    return httpx.Response(404, text="unexpected")


def _client(handler):
    return httpx.Client(transport=httpx.MockTransport(handler))


def test_resolve_pocket_tier1_grounded():
    p = resolve_pocket("X99999", client=_client(_grounded_handler))
    assert p.tier == "grounded"
    assert p.structure is not None and p.structure.label == "grounded"
    assert [r.position for r in p.residues] == [2, 3]
    assert all(r.residue.label == "grounded" for r in p.residues)
    assert p.residues[0].amino_acid == "K"   # _TARGET_SEQ[1]
    assert p.residues[0].plddt == 60.0        # pLDDT at position 2
    # position 2 is below the low-pLDDT flag -> mentioned in the note
    assert "70" in p.note or "uncertain" in p.note.lower()


def test_resolve_pocket_no_structure_is_honest():
    def no_model(req):
        return httpx.Response(404, text="Not Found")
    p = resolve_pocket("X00000", client=_client(no_model))
    assert p.tier == "none"
    assert p.residues == []
    assert "no structure" in p.note.lower() or "404" in p.note


def test_note_grounded_branch():
    """Test _note grounded tier with no template or identity."""
    prov = Provenance("UniProt", "X99999", "http://x", now_iso())
    residues = [PocketResidue(190, "H", "binding", 88.0, Claim(190, "grounded", prov))]
    note = _note("grounded", "X99999", None, residues)
    assert "1 grounded UniProt pocket residue(s) for X99999" in note
    assert "identity" not in note


def test_note_homology_with_identity():
    """Test _note homology tier with valid identity percentage."""
    prov = Provenance("inferred", "X-TARGET", "http://x", now_iso())
    residues = [PocketResidue(42, "E", "binding", 85.0, Claim(42, "inferred", prov))]
    note = _note("homology", "X-TARGET", "X-TEMPLATE", residues, 0.42)
    assert "1 residue(s) inferred by homology to X-TEMPLATE" in note
    assert "42%" in note


def test_note_homology_identity_none():
    """Test _note homology tier with identity=None (Tier-2 latent path) — must not raise."""
    prov = Provenance("inferred", "X-TARGET", "http://x", now_iso())
    residues = [PocketResidue(42, "E", "binding", 85.0, Claim(42, "inferred", prov))]
    note = _note("homology", "X-TARGET", "X-TEMPLATE", residues, None)
    assert "1 residue(s) inferred by homology to X-TEMPLATE" in note
    assert "unknown" in note


def test_note_low_plddt_flag():
    """Test _note flags low-confidence (pLDDT<70) residues in both tiers."""
    prov = Provenance("UniProt", "X99999", "http://x", now_iso())
    # One residue with high pLDDT, one with low
    residues = [
        PocketResidue(1, "M", "binding", 95.0, Claim(1, "grounded", prov)),
        PocketResidue(2, "K", "binding", 50.0, Claim(2, "grounded", prov)),
    ]
    note = _note("grounded", "X99999", None, residues)
    assert "[2]" in note  # position 2 in the low-pLDDT list
    assert "AlphaFold-uncertain" in note
