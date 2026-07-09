import pytest
import httpx
from katalistseek.core.modes import run_mode1
from katalistseek.provenance import Claim
from katalistseek.core.pocket import Pocket

_PROP = {"PropertyTable": {"Properties": [{
    "CID": 99999, "SMILES": "CCO", "CanonicalSMILES": "CCO", "IUPACName": "t",
    "MolecularFormula": "C2H6O", "MolecularWeight": "46.07", "InChIKey": "FAKEKEY-TESTONLY-N"}]}}
_UNICHEM = {"sources": [{"shortName": "chebi", "compoundId": "99999"}]}
_RHEA_PRODUCES = {"results": [{"id": "11111", "equation": "A = target",
    "htmlequation": '<span data-molid="chebi:88888"></span> = <span data-molid="chebi:99999"></span>'}]}
_RHEA_EMPTY = {"results": []}
_UNIPROT = {"results": [{"primaryAccession": "X99999",
    "proteinDescription": {"recommendedName": {"fullName": {"value": "test enzyme"},
                                               "ecNumbers": [{"value": "9.9.9.9"}]}},
    "organism": {"scientificName": "Testus organismus"},
    "entryType": "UniProtKB reviewed (Swiss-Prot)"}]}


def _make_handler(rhea_search, coconut_hit=True, coconut_error=False):
    def handler(req):
        host, path = req.url.host, req.url.path
        if "pubchem" in host:
            return httpx.Response(200, json=_PROP)
        if "coconut" in host:
            if path.endswith("/search"):
                if coconut_error:
                    return httpx.Response(500, text="service unavailable")
                data = [{"identifier": "CNP0TEST", "name": "t"}] if coconut_hit else []
                return httpx.Response(200, json={"data": {"data": data}})
            return httpx.Response(200, json={"name": "t", "about": {"taxonomicRange": []}, "citation": []})
        if "unichem" in host or "unichem" in path:
            return httpx.Response(200, json=_UNICHEM)
        if "rhea-db.org" in host:
            return httpx.Response(200, json=rhea_search)
        if "uniprot.org" in host:
            return httpx.Response(200, json=_UNIPROT)
        return httpx.Response(404, text="unexpected")
    return handler


def _client(handler):
    return httpx.Client(transport=httpx.MockTransport(handler))


def test_mode1_grounds_candidates_end_to_end():
    out = run_mode1("test-compound", client=_client(_make_handler(_RHEA_PRODUCES)))
    assert out["grounded"] is True
    assert isinstance(out["smiles"], Claim) and out["smiles"].value == "CCO"
    assert out["natural_signal"]["label"] == "natural"
    assert len(out["candidates"]) == 1
    cand = out["candidates"][0]
    assert cand["accession"].value == "X99999"
    assert cand["accession"].provenance.source == "UniProt"
    assert cand["rhea_id"] == "RHEA:11111"
    assert cand["reaction_equation"] == "A = target"


def test_mode1_refuses_when_rhea_has_no_producing_reaction():
    out = run_mode1("test-compound", client=_client(_make_handler(_RHEA_EMPTY)))
    assert out["grounded"] is False
    assert out["candidates"] == []
    assert "could not ground" in out["message"].lower()


def test_mode1_np_gate_off_by_default_does_not_block_on_miss():
    # NP miss + a producing reaction -> still grounded (gate is off by default).
    out = run_mode1("test-compound", client=_client(_make_handler(_RHEA_PRODUCES, coconut_hit=False)))
    assert out["natural_signal"]["label"] == "not-natural"
    assert out["grounded"] is True


def test_mode1_np_gate_on_blocks_on_miss():
    out = run_mode1("test-compound", gate_on_natural=True,
                    client=_client(_make_handler(_RHEA_PRODUCES, coconut_hit=False)))
    assert out["grounded"] is False
    assert "natural" in out["message"].lower()


def test_mode1_coconut_error_gate_off_proceeds_to_rhea():
    """COCONUT HTTP 500 + gate off -> pipeline still reaches Rhea and is grounded;
    np_note records that the NP signal was unavailable."""
    out = run_mode1("test-compound",
                    client=_client(_make_handler(_RHEA_PRODUCES, coconut_error=True)))
    assert out["grounded"] is True
    assert "np_note" in out
    assert "unavailable" in out["np_note"].lower()


def test_mode1_coconut_error_gate_on_fails_loudly():
    """COCONUT HTTP 500 + gate on -> grounded=False; message explains gate cannot be
    evaluated rather than silently passing through as if the molecule were confirmed natural."""
    out = run_mode1("test-compound", gate_on_natural=True,
                    client=_client(_make_handler(_RHEA_PRODUCES, coconut_error=True)))
    assert out["grounded"] is False
    msg = out["message"].lower()
    assert "unavailable" in msg or "cannot" in msg


def test_mode1_result_carries_rhea_matches():
    """Successful run must expose rhea_matches (a list) so the analogue tab can reuse them."""
    out = run_mode1("test-compound", client=_client(_make_handler(_RHEA_PRODUCES)))
    assert "rhea_matches" in out
    assert isinstance(out["rhea_matches"], list)
    assert len(out["rhea_matches"]) >= 1


def test_mode1_refuses_when_name_unresolved():
    def handler(req):
        return httpx.Response(200, json={"PropertyTable": {"Properties": []}})
    out = run_mode1("nonexistent", client=_client(handler))
    assert out["grounded"] is False
    assert out["smiles"] is None


# ---------------------------------------------------------------------------
# EC bridge tests
# ---------------------------------------------------------------------------
_RHEA_PRODUCES_NOENZ = {"results": [{"id": "11111", "equation": "A = target",
    "htmlequation": '<span data-molid="chebi:88888"></span> = <span data-molid="chebi:99999"></span>'}]}
_UNIPROT_EMPTY = {"results": []}
_UNIPROT_BY_EC = {"results": [{"primaryAccession": "E11111",
    "proteinDescription": {"recommendedName": {"fullName": {"value": "test isomerase"},
                                               "ecNumbers": [{"value": "9.9.9.9"}]}},
    "organism": {"scientificName": "Testus organismus"},
    "entryType": "UniProtKB reviewed (Swiss-Prot)"}]}


def _bridge_handler(req):
    host, path = req.url.host, req.url.path
    p = req.url.params
    if "pubchem" in host:
        return httpx.Response(200, json=_PROP)
    if "coconut" in host:
        if path.endswith("/search"):
            return httpx.Response(200, json={"data": {"data": [{"identifier": "CNP0TEST", "name": "t"}]}})
        return httpx.Response(200, json={"name": "t", "about": {"taxonomicRange": []}, "citation": []})
    if "unichem" in path:
        return httpx.Response(200, json=_UNICHEM)
    if "rhea-db.org" in host:
        if p.get("format") == "tsv":
            num = (p.get("query") or "").split(":")[-1]
            return httpx.Response(200, text=f"Reaction identifier\tEC number\nRHEA:{num}\tEC:9.9.9.9\n")
        return httpx.Response(200, json=_RHEA_PRODUCES_NOENZ)
    if "uniprot.org" in host:
        q = p.get("query") or ""
        if "rhea:" in q:
            return httpx.Response(200, json=_UNIPROT_EMPTY)       # no enzyme annotated to the reaction
        if "ec:" in q:
            return httpx.Response(200, json=_UNIPROT_BY_EC)       # but one catalyzes the EC
    return httpx.Response(404, text="unexpected")


def test_mode1_ec_bridge_surfaces_enzyme_when_reaction_has_none():
    out = run_mode1("test-compound", client=httpx.Client(transport=httpx.MockTransport(_bridge_handler)))
    assert out["grounded"] is True
    assert len(out["candidates"]) == 1
    cand = out["candidates"][0]
    assert cand["accession"].value == "E11111"
    assert cand["grounding"] == "ec"                    # honestly labeled: found via EC, not reaction xref
    assert cand["reaction_ec"].value == "9.9.9.9"
    assert cand["reaction_ec"].provenance.source == "Rhea"


def _dedup_handler(req):
    """Both rhea-xref and ec-query return the same accession E11111."""
    host, path = req.url.host, req.url.path
    p = req.url.params
    if "pubchem" in host:
        return httpx.Response(200, json=_PROP)
    if "coconut" in host:
        if path.endswith("/search"):
            return httpx.Response(200, json={"data": {"data": [{"identifier": "CNP0TEST", "name": "t"}]}})
        return httpx.Response(200, json={"name": "t", "about": {"taxonomicRange": []}, "citation": []})
    if "unichem" in path:
        return httpx.Response(200, json=_UNICHEM)
    if "rhea-db.org" in host:
        if p.get("format") == "tsv":
            num = (p.get("query") or "").split(":")[-1]
            return httpx.Response(200, text=f"Reaction identifier\tEC number\nRHEA:{num}\tEC:9.9.9.9\n")
        return httpx.Response(200, json=_RHEA_PRODUCES_NOENZ)
    if "uniprot.org" in host:
        # Both rhea: and ec: queries return the same enzyme E11111
        return httpx.Response(200, json=_UNIPROT_BY_EC)
    return httpx.Response(404, text="unexpected")


def test_mode1_dedup_prefers_rhea_reaction_grounding():
    """Same accession from both rhea-xref and EC-query -> appears once, grounding==rhea-reaction."""
    out = run_mode1("test-compound", client=httpx.Client(transport=httpx.MockTransport(_dedup_handler)))
    assert out["grounded"] is True
    assert len(out["candidates"]) == 1
    assert out["candidates"][0]["accession"].value == "E11111"
    assert out["candidates"][0]["grounding"] == "rhea-reaction"


# ---------------------------------------------------------------------------
# EC-bridge retrieval failure tests
# ---------------------------------------------------------------------------

def _ec_bridge_error_handler(req):
    """Producing reaction with EC; rhea-xref returns empty; EC-bridge UniProt call raises."""
    host, path = req.url.host, req.url.path
    p = req.url.params
    if "pubchem" in host:
        return httpx.Response(200, json=_PROP)
    if "coconut" in host:
        if path.endswith("/search"):
            return httpx.Response(200, json={"data": {"data": [{"identifier": "CNP0TEST", "name": "t"}]}})
        return httpx.Response(200, json={"name": "t", "about": {"taxonomicRange": []}, "citation": []})
    if "unichem" in path:
        return httpx.Response(200, json=_UNICHEM)
    if "rhea-db.org" in host:
        if p.get("format") == "tsv":
            return httpx.Response(200, text="Reaction identifier\tEC number\nRHEA:11111\tEC:9.9.9.9\n")
        return httpx.Response(200, json=_RHEA_PRODUCES_NOENZ)
    if "uniprot.org" in host:
        q = p.get("query") or ""
        if "rhea:" in q:
            return httpx.Response(200, json=_UNIPROT_EMPTY)   # no enzyme annotated to the reaction
        if "ec:" in q:
            raise httpx.ConnectError("EC-bridge UniProt lookup failed")  # EC-bridge transport error
    return httpx.Response(404, text="unexpected")


def test_mode1_ec_bridge_error_fails_loud():
    """Producing reaction found, EC-bridge UniProt call errors, no candidates at all:
    must return grounded=False with a fail-loud message — not a confident 'Grounded 0'.
    Must NOT raise."""
    out = run_mode1("test-compound",
                    client=httpx.Client(transport=httpx.MockTransport(_ec_bridge_error_handler)))
    assert out["grounded"] is False
    assert out["candidates"] == []
    msg = out["message"].lower()
    # Must be the retrieval-failure message, not the no-producing-reaction refusal.
    assert "retrieval" in msg or "failed" in msg or "error" in msg
    # Must not look like a successful but empty result.
    assert "could not ground" not in msg


# ---------------------------------------------------------------------------
# with_pockets integration tests
# ---------------------------------------------------------------------------

# The default _make_handler serves uniprot enzyme SEARCH but not entry-features or
# AlphaFold; extend a handler that also serves those so pockets can resolve.
_AF_PRED = [{"entryId": "AF-X99999-F1",
             "cifUrl": "https://alphafold.ebi.ac.uk/files/AF-X99999-F1-model_v6.cif",
             "uniprotSequence": "MKTAYIAKQR", "globalMetricValue": 80.0, "latestVersion": 6}]
_AF_FEATURES = {"features": [
    {"type": "Binding site", "location": {"start": {"value": 2}, "end": {"value": 2}},
     "ligand": {"name": "substrate"}}]}


def _pocket_handler(req):
    host, path = req.url.host, req.url.path
    if "alphafold.ebi.ac.uk" in host and path.startswith("/api/prediction"):
        return httpx.Response(200, json=_AF_PRED)
    if "alphafold.ebi.ac.uk" in host and path.endswith(".cif"):
        # minimal 10-res structure, all high pLDDT
        import gemmi
        st = gemmi.Structure(); m = gemmi.Model("1"); ch = gemmi.Chain("A")
        for i in range(1, 11):
            r = gemmi.Residue(); r.name = "ALA"; r.seqid = gemmi.SeqId(str(i))
            a = gemmi.Atom(); a.name = "CA"; a.element = gemmi.Element("C")
            a.pos = gemmi.Position(i * 3.8, 0, 0); a.b_iso = 90.0; a.occ = 1.0
            r.add_atom(a); ch.add_residue(r)
        m.add_chain(ch); st.add_model(m)
        return httpx.Response(200, text=st.make_pdb_string())
    if "rest.uniprot.org" in host and path.startswith("/uniprotkb/") and "search" not in path:
        return httpx.Response(200, json=_AF_FEATURES)     # entry features
    # fall back to the standard mode-1 handler for pubchem/coconut/unichem/rhea/uniprot-search
    return _make_handler(_RHEA_PRODUCES)(req)


def test_mode1_with_pockets_attaches_grounded_pocket():
    out = run_mode1("test-compound", with_pockets=True,
                    client=_client(_pocket_handler))
    assert out["grounded"] is True
    cand = out["candidates"][0]
    assert isinstance(cand["pocket"], Pocket)
    assert cand["pocket"].tier == "grounded"
    assert [r.position for r in cand["pocket"].residues] == [2]


def test_mode1_without_pockets_has_no_pocket_field():
    out = run_mode1("test-compound", client=_client(_make_handler(_RHEA_PRODUCES)))
    assert out["grounded"] is True
    assert "pocket" not in out["candidates"][0]


def test_mode1_pocket_failure_degrades_not_aborts():
    def af_down(req):
        host, path = req.url.host, req.url.path
        if "alphafold.ebi.ac.uk" in host:
            raise httpx.ConnectError("AlphaFold down")
        return _make_handler(_RHEA_PRODUCES)(req)
    out = run_mode1("test-compound", with_pockets=True, client=_client(af_down))
    assert out["grounded"] is True                 # core result survives
    cand = out["candidates"][0]
    assert cand["pocket"] is None
    assert "pocket_note" in cand and cand["pocket_note"]


def test_mode1_surfaces_enzymeless_producing_reaction():
    # Two producing reactions: RHEA:11111 has a UniProt enzyme; RHEA:22222 carries a grounded
    # EC (4.1.1.58) but NO enzyme anywhere (direct + EC-bridge both empty) — like orsellinate
    # decarboxylase -> orcinol. The enzyme-less one must be surfaced, not silently dropped.
    rhea_search = {"results": [
        {"id": "11111", "equation": "A = target",
         "htmlequation": '<span data-molid="chebi:88888"></span> = <span data-molid="chebi:99999"></span>'},
        {"id": "22222", "equation": "B = target",
         "htmlequation": '<span data-molid="chebi:77777"></span> = <span data-molid="chebi:99999"></span>'}]}

    def handler(req):
        host, path = req.url.host, req.url.path
        if "pubchem" in host:
            return httpx.Response(200, json=_PROP)
        if "coconut" in host:
            if path.endswith("/search"):
                return httpx.Response(200, json={"data": {"data": [{"identifier": "C", "name": "t"}]}})
            return httpx.Response(200, json={"name": "t", "about": {"taxonomicRange": []}, "citation": []})
        if "unichem" in host or "unichem" in path:
            return httpx.Response(200, json=_UNICHEM)
        if "rhea-db.org" in host:
            if req.url.params.get("format") == "tsv":
                num = (req.url.params.get("query") or "").split(":")[-1]
                if num == "22222":
                    return httpx.Response(200, text="Reaction identifier\tEC number\nRHEA:22222\tEC:4.1.1.58\n")
                return httpx.Response(200, text="Reaction identifier\tEC number\n")   # 11111: no EC
            return httpx.Response(200, json=rhea_search)
        if "uniprot.org" in host:
            query = req.url.params.get("query", "")
            if "rhea:11111" in query:                       # only reaction 11111 has an enzyme
                return httpx.Response(200, json=_UNIPROT)
            return httpx.Response(200, json={"results": []})  # rhea:22222 + any ec -> no enzyme
        return httpx.Response(404, text="unexpected")

    out = run_mode1("t", client=_client(handler))
    assert out["grounded"] is True
    assert [c["rhea_id"] for c in out["candidates"]] == ["RHEA:11111"]
    enzymeless = out["enzymeless_reactions"]
    assert [m["rhea_id"] for m in enzymeless] == ["RHEA:22222"]     # surfaced, not dropped
    assert enzymeless[0]["ec"].value == "4.1.1.58"                  # grounded EC carried
    assert enzymeless[0]["equation"] == "B = target"
