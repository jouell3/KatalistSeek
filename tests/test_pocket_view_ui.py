from streamlit.testing.v1 import AppTest


def test_render_pocket_shows_residue_table_and_note():
    def script():
        from katalistseek.views import pocket
        pk = {"tier": "grounded",
              "structure": {"provenance": {"record_id": "AF-P41088-F1",
                                           "url": "https://alphafold.ebi.ac.uk/entry/P41088"}},
              "template_accession": None,
              "residues": [{"position": 59, "amino_acid": "T", "role": "binding", "plddt": 98.0,
                            "residue": {"label": "Thr59", "provenance": {"url": "u"}}}],
              "note": "grounded from UniProt"}
        pocket.render_pocket(pk)
    at = AppTest.from_function(script).run()
    assert not at.exception
    flat = " ".join(str(d.value) for d in at.get("dataframe"))
    assert "59" in flat and "binding" in flat          # residue table rendered
    assert any("grounded from UniProt" in c.value for c in at.caption)   # note rendered
