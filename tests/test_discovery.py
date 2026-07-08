from katalistseek.core.modes import build_candidates
from katalistseek.provenance import Claim, Provenance


def _prov(x): return Provenance("Rhea", x, f"https://www.rhea-db.org/rhea/{x}", "t")
def _acc(a): return Claim(a, "grounded", Provenance("UniProt", a, f"u/{a}", "t"))
def _enz(a, ec=None, reviewed=True, org="Escherichia coli"):
    return {"accession": _acc(a), "protein_name": "P", "ec": (Claim(ec, "grounded", _prov("1")) if ec else None),
            "organism": org, "reviewed": reviewed}


def test_build_candidates_rhea_reaction_and_ec_bridge(monkeypatch):
    import katalistseek.core.modes as M
    monkeypatch.setattr(M, "enzymes_by_ec", lambda ec, client=None: [_enz("BRIDGE1", ec="5.5.1.6")])
    producing = [{"rhea_id": "RHEA:1", "rhea_url": "u/1", "equation": "a = b", "direction": "produces",
                  "ec": Claim("5.5.1.6", "grounded", _prov("1")), "enzymes": [_enz("DIRECT1")]}]
    cands, errors = build_candidates(producing, client=None)
    assert errors == []
    groundings = {c["accession"].value: c["grounding"] for c in cands}
    assert groundings == {"DIRECT1": "rhea-reaction", "BRIDGE1": "ec"}  # both paths, deduped


def test_build_candidates_records_ec_bridge_error(monkeypatch):
    import katalistseek.core.modes as M
    def boom(ec, client=None): raise RuntimeError("uniprot down")
    monkeypatch.setattr(M, "enzymes_by_ec", boom)
    producing = [{"rhea_id": "RHEA:2", "rhea_url": "u/2", "equation": "a = b", "direction": "produces",
                  "ec": Claim("1.1.1.1", "grounded", _prov("2")), "enzymes": []}]
    cands, errors = build_candidates(producing, client=None)
    assert cands == [] and len(errors) == 1 and "1.1.1.1" in errors[0]
