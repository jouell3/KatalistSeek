from katalistseek.core import discovery as D
from katalistseek.core.pocket import Pocket, PocketResidue
from katalistseek.provenance import Claim, Provenance

class _LLM:
    backend = "fake"; model = "fake"
    def respond(self, *a, **k):
        return {"content": [{"type": "tool_use",
                "input": {"results": [{"index": 0, "feasible": "plausible", "confidence": "high",
                                       "rationale": "fits", "pocket_features": "volume 310"}]}}]}

def _grounded_pocket():
    # The wiring guard requires BOTH grounded residues AND a structure with a provenance url,
    # so the test pocket must carry both — otherwise geometry is (correctly) skipped.
    prov = Provenance("AlphaFold", "X", "https://alphafold.example/x.cif", "2026-07-11T00:00:00Z")
    res = PocketResidue(59, "T", "binding", 95.0, Claim(59, "grounded", prov))
    return Pocket("X", "grounded", [res], Claim("model", "grounded", prov), None, "n")

def test_geometry_resolved_for_survivor_before_fit(monkeypatch):
    seen = {}
    def fake_geo(pocket, structure_text, runner=None):
        seen["called"] = True
        seen["structure_text"] = structure_text
        return pocket   # geometry attach is exercised in Task 4; here we assert it is CALLED
    # The wiring must re-resolve the prediction (pk.structure's url is the ENTRY PAGE, not a
    # downloadable file) and fetch the PDB — assert exactly that path, so the entry-page-url bug
    # and the CIF-vs-PDB bug cannot silently regress.
    monkeypatch.setattr(D, "fetch_prediction",
                        lambda acc, client=None: {"pdb_url": f"https://af.example/{acc}.pdb"})
    def fake_fetch_structure(url, client=None):
        seen["fetched_url"] = url
        return "PDBTEXT"
    monkeypatch.setattr(D, "fetch_structure", fake_fetch_structure)
    monkeypatch.setattr(D, "resolve_pocket_geometry", fake_geo)
    sub_prov = Provenance("Rhea", "r", "https://rhea.example/x", "2026-07-11T00:00:00Z")
    classes = [{"representative": "X", "pocket": _grounded_pocket(),
                "substrate": {"smiles": "CCO", "provenance": sub_prov}}]
    route = {"analog_smiles": "CCO", "delta": {"summary": "d"},
             "candidates_for_transfer": [], "candidates": [], "producing": []}
    monkeypatch.setattr(D, "resolve_representative_pockets", lambda *a, **k: classes)
    monkeypatch.setattr(D, "_compat_for_class", lambda *a, **k: {"signal_verdict": "compatible"})
    D._reason_one_survivor(route, "TARGET", llm=_LLM(), client=None, index={},
                           resolve=D.resolve_representative_pockets, compat=lambda *a, **k: {})
    assert seen.get("called"), "resolve_pocket_geometry must run for a survivor with a grounded pocket"
    assert seen.get("fetched_url") == "https://af.example/X.pdb", "must fetch the PDB url, not the entry page"
    assert seen.get("structure_text") == "PDBTEXT"
