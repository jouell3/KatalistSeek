import json
from dataclasses import dataclass
from katalistseek.provenance import Provenance, Claim, now_iso
from katalistseek.serialize import dossier_to_dict, homologues_to_dict, analogues_to_dict, pocket_to_dict
from katalistseek.core.analogues import AnalogueTransformation, Transformation
from katalistseek.core.pocket import PocketResidue, Pocket


def test_provenance_to_dict():
    p = Provenance("PubChem", "CID:99999", "https://x.test/99999", now_iso())
    assert p.to_dict() == {"source": "PubChem", "record_id": "CID:99999",
                           "url": "https://x.test/99999", "retrieved_at": p.retrieved_at}


def test_grounded_claim_to_dict_has_provenance():
    p = Provenance("UniProt", "X99999", "https://x.test/X99999", now_iso())
    d = Claim("X99999", "grounded", p).to_dict()
    assert d["value"] == "X99999" and d["label"] == "grounded"
    assert d["provenance"]["source"] == "UniProt"


def test_inferred_claim_to_dict_null_provenance():
    assert Claim("CCO", "inferred").to_dict()["provenance"] is None


def test_dossier_to_dict_removes_all_claim_objects():
    ts = now_iso()
    dossier = {
        "target": "t",
        "smiles": Claim("CCO", "grounded", Provenance("PubChem", "CID:1", "https://x.test/1", ts)),
        "natural_signal": {"natural": True, "label": "natural",
                           "provenance": Provenance("COCONUT", "COCONUT:1", "https://x.test/c", ts),
                           "organisms": ["Testus organismus"]},
        "candidates": [{
            "accession": Claim("X1", "grounded", Provenance("UniProt", "X1", "https://x.test/X1", ts)),
            "ec": Claim("9.9.9.9", "grounded", Provenance("Rhea", "RHEA:11111", "https://x.test/r", ts)),
            "reaction_ec": None, "organism": "Testus organismus", "reviewed": True,
            "grounding": "ec", "rhea_id": "RHEA:11111", "rhea_url": "https://x.test/r",
            "reaction_equation": "A = t"}],
        "grounded": True, "message": "ok",
    }
    out = dossier_to_dict(dossier)
    json.dumps(out)  # raises if any Claim/Provenance object survived
    assert out["smiles"]["provenance"]["source"] == "PubChem"
    assert out["natural_signal"]["provenance"]["source"] == "COCONUT"
    assert out["candidates"][0]["accession"]["value"] == "X1"
    assert out["candidates"][0]["ec"]["value"] == "9.9.9.9"
    assert out["candidates"][0]["reaction_ec"] is None
    assert out["candidates"][0]["reaction_equation"] == "A = t"


def test_homologues_to_dict_strips_claim_objects():
    prov = Provenance("EBI BLASTp vs UniProtKB", "P1", "u/P1/entry", now_iso())
    hits = [{"accession": Claim("P1", "grounded", prov), "reviewed": True,
             "label": "inferred", "identity": 99.0}]
    out = homologues_to_dict(hits)
    assert out[0]["accession"] == {"value": "P1", "label": "grounded",
                                   "provenance": prov.to_dict()}
    assert out[0]["identity"] == 99.0


def test_analogues_to_dict_strips_claims_and_dataclasses():
    prov = Provenance("COCONUT", "COCONUT:CNP1", "u/CNP1", "t")
    tr = Transformation("either", "oxidation", "loses H2", True,
                        Claim("oxidation", "inferred", None),
                        {"backend": "ollama", "model": "gemma4:31b", "at": "t", "delta_summary": "d"})
    item = AnalogueTransformation(Claim("CNP1", "grounded", prov), "CC=O", "acetaldehyde", None,
                                  ["Zymomonas"], [], {"summary": "d"}, tr, None, "inferred")
    out = analogues_to_dict([item])
    assert out[0]["analogue"] == {"value": "CNP1", "label": "grounded", "provenance": prov.to_dict()}
    assert out[0]["transformation"]["reaction_class"] == "oxidation"
    assert out[0]["transformation"]["claim"]["label"] == "inferred"
    assert out[0]["label"] == "inferred"


def _grounded_pocket():
    prov = Provenance("UniProt", "X99999", "http://u/X99999", now_iso())
    afprov = Provenance("AlphaFold", "X99999", "http://af/X99999", now_iso())
    r = PocketResidue(190, "H", "binding", 88.5, Claim(190, "grounded", prov))
    return Pocket("X99999", "grounded", [r], Claim("AF-X99999-F1", "grounded", afprov), None, "note")


def test_pocket_to_dict_is_pure_dicts_and_json_serializable():
    d = pocket_to_dict(_grounded_pocket())
    assert isinstance(d, dict)
    json.dumps(d)  # no dataclass/Claim remains


def test_convert_recurses_into_pocket_inside_a_structure():
    out = dossier_to_dict({"groups": [{"ec": "5.5.1.6", "pocket": _grounded_pocket()}]})
    assert isinstance(out["groups"][0]["pocket"], dict)
    assert out["groups"][0]["pocket"]["residues"][0]["residue"]["label"] == "grounded"
    json.dumps(out)


from katalistseek.serialize import ranked_to_dict
from katalistseek.core import relevance as _R
from tests.test_relevance_eval import NARINGENIN, _CorrectLLM


def test_ranked_to_dict_leaves_no_claim_objects():
    from katalistseek.provenance import Claim
    ranked = _R.rank_candidates(NARINGENIN, llm=_CorrectLLM())
    d = ranked_to_dict(ranked)
    first = d["reactions"][0]
    assert first["relevance"]["tier"] == "on_pathway_biosynthesis"
    assert first["relevance"]["claim"]["label"] == "inferred"            # Claim -> dict
    acc = first["members"][0]["accession"]
    assert isinstance(acc, dict) and acc["label"] == "grounded"          # nested Claim -> dict

    def _no_claims(o):
        assert not isinstance(o, Claim)
        if isinstance(o, dict): [_no_claims(v) for v in o.values()]
        if isinstance(o, list): [_no_claims(v) for v in o]
    _no_claims(d)


def test_discovery_to_dict_serializes_grid_claims():
    from katalistseek.serialize import discovery_to_dict
    from katalistseek.provenance import Claim, Provenance
    grid = [{"analog": Claim("A9", "grounded", Provenance("COCONUT", "A9", "u/A9", "t")),
             "analog_smiles": "c1ccccc1", "analog_name": "a", "core_fraction": 0.8,
             "delta": {"summary": "s"}, "oligomer": {"drop": False, "reason": None,
             "size_ratio": 1.1, "core_repeats": 1}, "grounded": False, "chebi_ids": []}]
    out = discovery_to_dict({"target": "x", "routes": [], "substrate_only": [], "grid": grid,
                             "refused": False, "message": "m"})
    entry = out["grid"][0]
    assert entry["analog"] == {"value": "A9", "label": "grounded",
        "provenance": {"source": "COCONUT", "record_id": "A9", "url": "u/A9", "retrieved_at": "t"}}
    assert entry["grounded"] is False and entry["oligomer"]["drop"] is False   # plain dicts, no Claim leak


def test_discovery_to_dict_carries_grounded_substrate():
    from katalistseek.serialize import discovery_to_dict
    from katalistseek.core.discovery import TransferVerdict
    from katalistseek.provenance import Claim, Provenance
    sub_prov = Provenance("Rhea", "Rhea:release-1", "https://ftp.expasy.org/x", "t")
    v = TransferVerdict(
        feasible="plausible", confidence="medium", rationale="room", pocket_features="cleft",
        substrate_smiles="c1ccccc1",
        substrate=Claim("c1ccccc1", "grounded", sub_prov),
        claim=Claim("plausible", "inferred", None),
        reasoning={"backend": "ollama", "model": "stub", "at": "t"})
    survivor = {"analog": Claim("A1", "grounded", Provenance("COCONUT", "A1", "u", "t")),
                "classes": [{"ec": "5.5.1.6", "representative": "E1", "verdict": v}]}
    out = discovery_to_dict({"target": "x", "survivors": [survivor], "grid": [],
                             "substrate_only": [], "implausible": [], "refused": False,
                             "message": "m", "reasoning_error": None, "relevance_error": None})
    dv = out["survivors"][0]["classes"][0]["verdict"]
    assert dv["substrate_smiles"] == "c1ccccc1"
    assert dv["substrate"]["label"] == "grounded"
    assert dv["substrate"]["provenance"]["source"] == "Rhea"   # provenance survived serialization
    assert dv["claim"]["label"] == "inferred"                   # the judgment stays inferred
