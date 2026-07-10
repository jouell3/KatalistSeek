import json
from katalistseek.benchmark import corpus as K


def test_csv_cols_shape():
    assert K.CSV_COLS[:3] == ["analogue_id", "analogue_smiles", "analogue_name"]
    assert "role" in K.DETERMINISTIC_COLS and "bucket" in K.DETERMINISTIC_COLS
    assert "routeB_one_step" in K.LLM_COLS and K.CSV_COLS[-1] == "notes"


def test_load_manifest(tmp_path):
    p = tmp_path / "corpus.json"
    p.write_text(json.dumps({"molecules": [
        {"name": "pinocembrin", "smiles": "C1...", "natural": True, "grounded_target": False,
         "refused": False, "analogues": [{"id": "CNP1", "smiles": "c1ccccc1", "name": "naringenin"}]}]}))
    mols = K.load_manifest(str(p))
    assert len(mols) == 1 and mols[0].name == "pinocembrin"
    assert mols[0].grounded_target is False
    assert mols[0].analogues[0]["id"] == "CNP1"


def test_dump_then_load_truth_roundtrip(tmp_path):
    p = str(tmp_path / "x.truth.csv")
    rows = [{"analogue_id": "CNP1", "analogue_smiles": "c1ccccc1", "analogue_name": "naringenin",
             "oligomer_drop": False, "grounded": True, "appears_as_product": True,
             "appears_as_substrate": False, "role": "product_sibling", "bucket": "product_homologue",
             "relevance_tier": "on_pathway_biosynthesis", "transfer_feasible": "plausible",
             "routeB_one_step": "", "notes": "money shot"}]
    K.dump_truth(p, rows)
    back = K.load_truth(p)
    assert back[0]["role"] == "product_sibling"
    assert back[0]["bucket"] == "product_homologue"
    assert back[0]["notes"] == "money shot"
    # all schema columns present even if a source row omitted one
    assert set(back[0].keys()) == set(K.CSV_COLS)


def test_dump_truth_fills_missing_cells(tmp_path):
    p = str(tmp_path / "y.truth.csv")
    K.dump_truth(p, [{"analogue_id": "CNP2"}])       # sparse row
    back = K.load_truth(p)
    assert back[0]["analogue_id"] == "CNP2" and back[0]["role"] == ""
