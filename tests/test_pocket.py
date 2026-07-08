import httpx
import gemmi
from katalistseek.core.pocket import (
    _plddt_by_position, _transfer_positions, _note, PocketResidue, Pocket,
    resolve_pocket, select_template, group_candidates_by_ec,
    resolve_representative_pockets,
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


# --- Tier 2 fixtures ---
# Target X-TARGET has NO annotations; template X-TMPL has grounded binding residues.
# Template seq has an extra 'YIA' vs target so we exercise the gap path.
_TMPL_SEQ = "MKTAYIAKQRQ"
_TARG2_SEQ = "MKTAKQRQ"
_PRED_FOR = {
    "X-TARGET": [{"entryId": "AF-X-TARGET-F1",
                  "cifUrl": "https://alphafold.ebi.ac.uk/files/AF-X-TARGET-F1-model_v6.cif",
                  "uniprotSequence": _TARG2_SEQ, "globalMetricValue": 75.0, "latestVersion": 6}],
    "X-TMPL": [{"entryId": "AF-X-TMPL-F1",
                "cifUrl": "https://alphafold.ebi.ac.uk/files/AF-X-TMPL-F1-model_v6.cif",
                "uniprotSequence": _TMPL_SEQ, "globalMetricValue": 90.0, "latestVersion": 6}],
}
_TMPL_FEATURES = {"features": [
    {"type": "Binding site", "location": {"start": {"value": 2}, "end": {"value": 2}},
     "ligand": {"name": "substrate"}},   # template K2 -> target K2
    {"type": "Binding site", "location": {"start": {"value": 9}, "end": {"value": 9}},
     "ligand": {"name": "substrate"}},   # template Q9 -> target Q6
]}
_CIF8 = _pdb([90.0] * 8)


def _acc_from_prediction_path(path):
    # /api/prediction/X-TARGET  -> X-TARGET
    return path.rsplit("/", 1)[-1]


def _homology_handler(req):
    host, path = req.url.host, req.url.path
    if "alphafold.ebi.ac.uk" in host and path.startswith("/api/prediction"):
        return httpx.Response(200, json=_PRED_FOR[_acc_from_prediction_path(path)])
    if "alphafold.ebi.ac.uk" in host and path.endswith(".cif"):
        return httpx.Response(200, text=_CIF8)
    if "rest.uniprot.org" in host:
        acc = path.rsplit("/", 1)[-1]
        if acc == "X-TMPL":
            return httpx.Response(200, json=_TMPL_FEATURES)
        return httpx.Response(200, json={"features": []})   # target has none
    return httpx.Response(404, text="unexpected")


def test_resolve_pocket_tier2_homology_transfer():
    p = resolve_pocket("X-TARGET", template="X-TMPL", client=_client(_homology_handler))
    assert p.tier == "homology"
    assert p.template_accession == "X-TMPL"
    assert [r.position for r in p.residues] == [2, 6]   # transferred to target numbering
    assert all(r.residue.label == "inferred" for r in p.residues)
    # inferred residues cite the TEMPLATE's UniProt provenance
    assert all(r.residue.provenance.record_id == "X-TMPL" for r in p.residues)
    assert p.residues[0].amino_acid == "K"   # _TARG2_SEQ[1]


def test_resolve_pocket_tier2_weak_alignment_stops():
    def weak_handler(req):
        host, path = req.url.host, req.url.path
        if "alphafold.ebi.ac.uk" in host and path.startswith("/api/prediction"):
            acc = _acc_from_prediction_path(path)
            seq = "MKTAYIAKQRQ" if acc == "X-TMPL" else "PWCDEFGHILN"  # no similarity
            return httpx.Response(200, json=[{"entryId": f"AF-{acc}-F1",
                "cifUrl": f"https://alphafold.ebi.ac.uk/files/AF-{acc}-F1-model_v6.cif",
                "uniprotSequence": seq, "globalMetricValue": 80.0, "latestVersion": 6}])
        if "alphafold.ebi.ac.uk" in host and path.endswith(".cif"):
            return httpx.Response(200, text=_CIF8)
        if "rest.uniprot.org" in host:
            acc = path.rsplit("/", 1)[-1]
            return httpx.Response(200, json=_TMPL_FEATURES if acc == "X-TMPL" else {"features": []})
        return httpx.Response(404, text="unexpected")
    p = resolve_pocket("X-TARGET", template="X-TMPL", client=_client(weak_handler))
    assert p.tier == "none"
    assert p.residues == []
    assert "weak" in p.note.lower() or "refus" in p.note.lower()


def test_resolve_pocket_tier2_no_template_stops():
    def no_tmpl_handler(req):
        host, path = req.url.host, req.url.path
        if "alphafold.ebi.ac.uk" in host and path.startswith("/api/prediction"):
            return httpx.Response(200, json=_PRED_FOR["X-TARGET"])
        if "alphafold.ebi.ac.uk" in host and path.endswith(".cif"):
            return httpx.Response(200, text=_CIF8)
        if "rest.uniprot.org" in host:
            return httpx.Response(200, json={"features": []})
        return httpx.Response(404, text="unexpected")
    p = resolve_pocket("X-TARGET", client=_client(no_tmpl_handler))   # no template, no candidates
    assert p.tier == "none"
    assert p.residues == []
    assert "template" in p.note.lower() or "geometr" in p.note.lower()


def _cand(acc, ec, reviewed):
    prov = Provenance("UniProt", acc, "http://x", now_iso())
    return {"accession": Claim(acc, "grounded", prov),
            "ec": Claim(ec, "grounded", prov) if ec else None, "reviewed": reviewed}


def test_select_template_prefers_same_ec_reviewed():
    cands = [
        _cand("TARGET", "5.5.1.6", False),
        _cand("OTHER", "1.1.1.1", True),
        _cand("GOOD", "5.5.1.6", True),
    ]
    assert select_template("TARGET", cands) == "GOOD"


def test_select_template_none_without_candidates():
    assert select_template("TARGET", None) is None


def test_resolve_pocket_tier2_all_positions_in_gaps():
    """Test Tier 2 when template's annotated positions all fall in target gaps.

    Template: MKTAYIAKQRQ with binding positions at 5,6,7 (Y,I,A)
    Target:   MKTAKQRQ     (deletes positions 5,6,7 in the alignment)

    This passes the identity cutoff (7/11 = 0.636 > 0.30) but yields
    zero transferrable residues, triggering Finding 1's guard."""
    def all_gaps_handler(req):
        host, path = req.url.host, req.url.path
        if "alphafold.ebi.ac.uk" in host and path.startswith("/api/prediction"):
            acc = _acc_from_prediction_path(path)
            if acc == "X-TMPL-GAPS":
                pred = [{"entryId": "AF-X-TMPL-GAPS-F1",
                         "cifUrl": "https://alphafold.ebi.ac.uk/files/AF-X-TMPL-GAPS-F1-model_v6.cif",
                         "uniprotSequence": "MKTAYIAKQRQ", "globalMetricValue": 90.0, "latestVersion": 6}]
            elif acc == "X-TARGET-GAPS":
                pred = [{"entryId": "AF-X-TARGET-GAPS-F1",
                         "cifUrl": "https://alphafold.ebi.ac.uk/files/AF-X-TARGET-GAPS-F1-model_v6.cif",
                         "uniprotSequence": "MKTAKQRQ", "globalMetricValue": 75.0, "latestVersion": 6}]
            else:
                return httpx.Response(404, text="unexpected acc")
            return httpx.Response(200, json=pred)
        if "alphafold.ebi.ac.uk" in host and path.endswith(".cif"):
            return httpx.Response(200, text=_CIF8)
        if "rest.uniprot.org" in host:
            acc = path.rsplit("/", 1)[-1]
            if acc == "X-TMPL-GAPS":
                # Template has annotated positions 5, 6, 7 — all in the gap
                return httpx.Response(200, json={"features": [
                    {"type": "Binding site", "location": {"start": {"value": 5}, "end": {"value": 5}},
                     "ligand": {"name": "substrate"}},
                    {"type": "Binding site", "location": {"start": {"value": 6}, "end": {"value": 6}},
                     "ligand": {"name": "substrate"}},
                    {"type": "Binding site", "location": {"start": {"value": 7}, "end": {"value": 7}},
                     "ligand": {"name": "substrate"}},
                ]})
            else:
                return httpx.Response(200, json={"features": []})
        return httpx.Response(404, text="unexpected")

    p = resolve_pocket("X-TARGET-GAPS", template="X-TMPL-GAPS", client=_client(all_gaps_handler))
    assert p.tier == "none", f"Expected tier='none', got tier='{p.tier}'"
    assert p.residues == [], f"Expected empty residues, got {p.residues}"
    assert "gap" in p.note.lower(), f"Expected 'gap' in note, got: {p.note}"
    assert "transfer" in p.note.lower(), f"Expected 'transfer' in note, got: {p.note}"


def test_pocketresidue_to_dict():
    prov = Provenance("UniProt", "X99999", "http://u/X99999", now_iso())
    r = PocketResidue(190, "H", "binding", 88.5, Claim(190, "grounded", prov))
    d = r.to_dict()
    assert d["position"] == 190 and d["amino_acid"] == "H" and d["role"] == "binding"
    assert d["plddt"] == 88.5
    assert d["residue"]["value"] == 190 and d["residue"]["label"] == "grounded"
    assert d["residue"]["provenance"]["record_id"] == "X99999"


def test_pocket_to_dict_grounded():
    prov = Provenance("UniProt", "X99999", "http://u/X99999", now_iso())
    afprov = Provenance("AlphaFold", "X99999", "http://af/X99999", now_iso())
    r = PocketResidue(190, "H", "binding", 88.5, Claim(190, "grounded", prov))
    p = Pocket("X99999", "grounded", [r], Claim("AF-X99999-F1", "grounded", afprov), None, "note")
    d = p.to_dict()
    assert d["accession"] == "X99999" and d["tier"] == "grounded" and d["note"] == "note"
    assert d["template_accession"] is None
    assert d["structure"]["provenance"]["source"] == "AlphaFold"
    assert d["residues"][0]["position"] == 190


def test_pocket_to_dict_none_structure():
    d = Pocket("X00000", "none", [], None, None, "no structure").to_dict()
    assert d["structure"] is None and d["residues"] == [] and d["tier"] == "none"


# --- group_candidates_by_ec and resolve_representative_pockets ---


def _raw_cand(acc, ec, reviewed, name):
    prov = Provenance("UniProt", acc, f"http://u/{acc}", now_iso())
    return {"accession": Claim(acc, "grounded", prov),
            "ec": Claim(ec, "grounded", prov) if ec else None,
            "reaction_ec": None, "reviewed": reviewed, "protein_name": name}


def test_group_candidates_by_ec_reviewed_representative():
    cands = [_raw_cand("A1", "5.5.1.6", False, "CHI-a"),
             _raw_cand("A2", "5.5.1.6", True, "CHI-b"),
             _raw_cand("G1", "3.2.1.108", True, "glyc")]
    by_ec = {g["ec"]: g for g in group_candidates_by_ec(cands)}
    assert set(by_ec) == {"5.5.1.6", "3.2.1.108"}
    assert by_ec["5.5.1.6"]["representative"] == "A2"   # reviewed preferred
    assert len(by_ec["5.5.1.6"]["members"]) == 2


def test_resolve_representative_pockets_one_per_ec():
    cands = [_raw_cand("A1", "5.5.1.6", True, "CHI"),
             _raw_cand("A2", "5.5.1.6", False, "CHI-b"),
             _raw_cand("G1", "3.2.1.108", True, "glyc")]
    calls = []
    def fake_resolver(acc, client=None):
        calls.append(acc)
        return Pocket(acc, "grounded", [], None, None, "ok")
    out = resolve_representative_pockets(cands, resolver=fake_resolver)
    # ONE resolve per EC class (2 classes) — not per candidate (3)
    assert sorted(calls) == ["A1", "G1"]
    by_ec = {g["ec"]: g for g in out}
    assert by_ec["5.5.1.6"]["pocket"].accession == "A1"
    assert [m["accession"] for m in by_ec["5.5.1.6"]["members"]] == ["A1", "A2"]
    assert by_ec["5.5.1.6"]["protein_name"] == "CHI"


def test_group_candidates_by_ec_reaction_ec_fallback_and_no_ec():
    """Test reaction_ec fallback when ec is None, and grouping with no EC."""
    prov = Provenance("UniProt", "R1", "http://u/R1", now_iso())
    # R1 has ec=None but reaction_ec set
    r1 = {"accession": Claim("R1", "grounded", prov),
          "ec": None,
          "reaction_ec": Claim("1.1.1.1", "grounded", prov),
          "reviewed": True, "protein_name": "r"}
    # N1 has both ec and reaction_ec as None
    n1 = {"accession": Claim("N1", "grounded", prov),
          "ec": None,
          "reaction_ec": None,
          "reviewed": False, "protein_name": "n"}
    by_ec = {g["ec"]: g for g in group_candidates_by_ec([r1, n1])}
    assert "1.1.1.1" in by_ec, "reaction_ec fallback should group under EC 1.1.1.1"
    assert "(no EC)" in by_ec, "candidate with no ec/reaction_ec should group under (no EC)"
    assert by_ec["1.1.1.1"]["representative"] == "R1"
    assert by_ec["(no EC)"]["representative"] == "N1"
