from streamlit.testing.v1 import AppTest
from katalistseek import ui_jobs as _uij

def setup_function(_): _uij._JOBS.clear()
def teardown_function(_): _uij._JOBS.clear()

def _rank_result():
    return {"reactions": [{"rhea_id": "RHEA:1", "ec": "5.5.1.6",
                           "members": [{"accession": {"value": "P41088"}, "reviewed": True,
                                        "protein_name": "Chalcone isomerase"}],
                           "relevance": {"tier": "on_pathway_biosynthesis"}}],
            "ranking_error": None}

def test_branch_expander_renders_with_done_blast():
    def script():
        import streamlit as st
        from katalistseek import ui_jobs
        st.session_state["dossier_raw"] = {"smiles": "x"}
        sid = ui_jobs.session_id()
        ui_jobs._JOBS[(sid, "rank")] = {"status": "done", "target": "T",
            "result": st.session_state["_rank"], "progress": {"done": 1, "total": 1}, "error": None}
        ui_jobs._JOBS[(sid, "blast::RHEA:1")] = {"status": "done", "target": "P41088",
            "result": {"hits": [{"accession": {"value": "Q1", "provenance": {"url": "u"}},
                                 "reviewed": True, "identity": 88.0, "evalue": 1e-40,
                                 "protein_name": "CHI", "organism": "X"}], "err": None},
            "progress": {"done": 1, "total": 1}, "error": None}
        # Hermeticity: hits non-empty + err None means render_seed_family also starts the new
        # substrate-scope job — seed it done-empty so no real network call fires in this test.
        ui_jobs._JOBS[(sid, "substrate::RHEA:1")] = {"status": "done", "target": "P41088",
            "progress": {"done": 1, "total": 1}, "error": None,
            "result": {"rows": [], "seed_rhea": [], "skipped": [], "err": None}}
        from katalistseek.views import homologues
        homologues.render()
    at = AppTest.from_function(script)
    at.session_state["_rank"] = _rank_result()
    at = at.run()
    assert not at.exception
    text = " ".join(e.value for e in at.markdown) + " ".join(e.label for e in at.get("expander"))
    assert "Chalcone isomerase" in text          # branch banner shows the seed enzyme name

def test_failed_branch_shows_error_not_zero_homologues():
    # A branch whose BLAST failed (worker records the failure in result["err"] with status "done")
    # must read "⚠ failed" + the message in its own expander — never "0 homologue(s)".
    def script():
        import streamlit as st
        from katalistseek import ui_jobs
        st.session_state["dossier_raw"] = {"smiles": "x"}
        sid = ui_jobs.session_id()
        ui_jobs._JOBS[(sid, "rank")] = {"status": "done", "target": "T",
            "result": st.session_state["_rank"], "progress": {"done": 1, "total": 1}, "error": None}
        ui_jobs._JOBS[(sid, "blast::RHEA:1")] = {"status": "done", "target": "P41088",
            "result": {"hits": [], "err": "Swiss-Prot search error: network unreachable"},
            "progress": {"done": 1, "total": 1}, "error": None}
        from katalistseek.views import homologues
        homologues.render()
    at = AppTest.from_function(script)
    at.session_state["_rank"] = _rank_result()
    at = at.run()
    assert not at.exception
    labels = " ".join(e.label for e in at.get("expander"))
    warns = " ".join(w.value for w in at.warning)
    assert "failed" in labels and "0 homologue" not in labels   # banner shows failure, not "0"
    assert "network unreachable" in warns                       # the error message is surfaced


def test_rank_absent_shows_warning():
    def script():
        import streamlit as st
        st.session_state["dossier_raw"] = {"smiles": "x"}
        from katalistseek.views import homologues
        homologues.render()
    at = AppTest.from_function(script).run()
    assert not at.exception
    assert any("Rank the reactions" in w.value for w in at.warning)

def test_rank_running_shows_progress_message():
    def script():
        import streamlit as st
        from katalistseek import ui_jobs
        st.session_state["dossier_raw"] = {"smiles": "x"}
        ui_jobs._JOBS[(ui_jobs.session_id(), "rank")] = {"status": "running", "target": "T",
            "result": None, "progress": {"done": 0, "total": 1}, "error": None}
        from katalistseek.views import homologues
        # The rank-running branch spins then st.rerun()s until the job resolves; since this
        # seeded job never resolves, stub st.rerun to a no-op so the script completes after
        # rendering the spinner once instead of looping to the AppTest timeout.
        st.rerun = lambda: None
        homologues.render()
    at = AppTest.from_function(script).run()
    assert not at.exception   # renders the "being ranked" spinner path without error


def _rank_result_family():
    # seed + 6 members >=50% -> gate OPEN
    members = [{"accession": {"value": f"M{i}"}, "reviewed": True, "identity": 70.0 - i,
                "protein_name": f"ortholog {i}", "organism": f"org {i}"} for i in range(6)]
    return {"reactions": [{"rhea_id": "RHEA:9", "ec": "4.1.2.65",
                           "members": [{"accession": {"value": "SEED"}, "reviewed": True,
                                        "protein_name": "Vanillin synthase"}],
                           "relevance": {"tier": "on_pathway_biosynthesis"}}],
            "ranking_error": None}

def _seed_branch_blast_hits():
    seed = {"accession": {"value": "SEED", "provenance": {"url": "u"}}, "reviewed": True,
            "identity": 100.0, "evalue": 0.0, "protein_name": "Vanillin synthase", "organism": "Glechoma"}
    fam = [{"accession": {"value": f"M{i}", "provenance": {"url": "u"}}, "reviewed": True,
            "identity": 70.0 - i, "evalue": 1e-50, "protein_name": f"ortholog {i}",
            "organism": f"org {i}"} for i in range(6)]
    return [seed] + fam

def test_gate_shut_hides_family_buttons():
    def script():
        import streamlit as st
        from katalistseek import ui_jobs
        st.session_state["dossier_raw"] = {"smiles": "x"}
        sid = ui_jobs.session_id()
        ui_jobs._JOBS[(sid, "rank")] = {"status": "done", "target": "T",
            "result": st.session_state["_rank"], "progress": {"done": 1, "total": 1}, "error": None}
        # BLAST hits: seed + only distant relatives (<50%) -> gate SHUT
        hits = [{"accession": {"value": "SEED", "provenance": {"url": "u"}}, "reviewed": True,
                 "identity": 100.0, "evalue": 0.0, "protein_name": "VAO", "organism": "Penicillium"},
                {"accession": {"value": "D1", "provenance": {"url": "u"}}, "reviewed": True,
                 "identity": 33.0, "evalue": 1e-30, "protein_name": "cresol dh", "organism": "Pseudomonas"}]
        ui_jobs._JOBS[(sid, "blast::RHEA:9")] = {"status": "done", "target": "SEED",
            "result": {"hits": hits, "err": None}, "progress": {"done": 1, "total": 1}, "error": None}
        # Hermeticity: substrate-scope section runs independently of the coherence gate.
        ui_jobs._JOBS[(sid, "substrate::RHEA:9")] = {"status": "done", "target": "SEED",
            "progress": {"done": 1, "total": 1}, "error": None,
            "result": {"rows": [], "seed_rhea": [], "skipped": [], "err": None}}
        from katalistseek.views import homologues
        homologues.render()
    at = AppTest.from_function(script)
    r = _rank_result_family(); r["reactions"][0]["rhea_id"] = "RHEA:9"
    at.session_state["_rank"] = r
    at = at.run()
    assert not at.exception
    labels = " ".join(b.label for b in at.button)
    assert "Build family alignment" not in labels          # hard-hidden
    caption = " ".join(m.value for m in at.markdown) + " ".join(c.value for c in at.caption)
    assert "coherent" in caption.lower() or "meaningful" in caption.lower()

def test_gate_open_shows_build_alignment_button():
    def script():
        import streamlit as st
        from katalistseek import ui_jobs
        st.session_state["dossier_raw"] = {"smiles": "x"}
        sid = ui_jobs.session_id()
        ui_jobs._JOBS[(sid, "rank")] = {"status": "done", "target": "T",
            "result": st.session_state["_rank"], "progress": {"done": 1, "total": 1}, "error": None}
        ui_jobs._JOBS[(sid, "blast::RHEA:9")] = {"status": "done", "target": "SEED",
            "result": {"hits": st.session_state["_hits"], "err": None},
            "progress": {"done": 1, "total": 1}, "error": None}
        # Hermeticity: seed a done-empty substrate-scope job so render_seed_family's new section
        # doesn't start a real network call in this test.
        ui_jobs._JOBS[(sid, "substrate::RHEA:9")] = {"status": "done", "target": "SEED",
            "progress": {"done": 1, "total": 1}, "error": None,
            "result": {"rows": [], "seed_rhea": [], "skipped": [], "err": None}}
        from katalistseek.views import homologues
        homologues.render()
    at = AppTest.from_function(script)
    at.session_state["_rank"] = _rank_result_family()
    at.session_state["_hits"] = _seed_branch_blast_hits()
    at = at.run()
    assert not at.exception
    assert any("Build family alignment" in b.label for b in at.button)

def test_msa_done_renders_popover_and_download():
    def script():
        import streamlit as st
        from katalistseek import ui_jobs
        st.session_state["dossier_raw"] = {"smiles": "x"}
        sid = ui_jobs.session_id()
        ui_jobs._JOBS[(sid, "rank")] = {"status": "done", "target": "T",
            "result": st.session_state["_rank"], "progress": {"done": 1, "total": 1}, "error": None}
        ui_jobs._JOBS[(sid, "blast::RHEA:9")] = {"status": "done", "target": "SEED",
            "result": {"hits": st.session_state["_hits"], "err": None},
            "progress": {"done": 1, "total": 1}, "error": None}
        # Hermeticity: seed a done-empty substrate-scope job so render_seed_family's new section
        # doesn't start a real network call in this test.
        ui_jobs._JOBS[(sid, "substrate::RHEA:9")] = {"status": "done", "target": "SEED",
            "progress": {"done": 1, "total": 1}, "error": None,
            "result": {"rows": [], "seed_rhea": [], "skipped": [], "err": None}}
        ui_jobs._JOBS[(sid, "msa::RHEA:9")] = {"status": "done", "target": "SEED",
            "result": {"alignment": {"SEED": "MK-TAY", "M0": "MKQTAY"}, "order": ["SEED", "M0"],
                       "organisms": {"SEED": "(seed)", "M0": "org 0"},
                       "pocket_residues": [{"position": 2, "amino_acid": "K", "role": "binding"}],
                       "raw": "CLUSTAL...", "provenance": {"source": "EBI Clustal Omega"}, "err": None},
            "progress": {"done": 1, "total": 1}, "error": None}
        from katalistseek.views import homologues
        homologues.render()
    at = AppTest.from_function(script)
    at.session_state["_rank"] = _rank_result_family()
    at.session_state["_hits"] = _seed_branch_blast_hits()
    at = at.run()
    assert not at.exception
    text = " ".join(m.value for m in at.markdown)
    assert "K2" in text                                    # pocket residue label rendered
    assert any("alignment" in b.label.lower() for b in at.get("download_button"))


def test_volume_done_renders_descriptor_table():
    def script():
        import streamlit as st
        from katalistseek import ui_jobs
        st.session_state["dossier_raw"] = {"smiles": "x"}
        sid = ui_jobs.session_id()
        ui_jobs._JOBS[(sid, "rank")] = {"status": "done", "target": "T",
            "result": st.session_state["_rank"], "progress": {"done": 1, "total": 1}, "error": None}
        ui_jobs._JOBS[(sid, "blast::RHEA:9")] = {"status": "done", "target": "SEED",
            "result": {"hits": st.session_state["_hits"], "err": None},
            "progress": {"done": 1, "total": 1}, "error": None}
        # Hermeticity: seed a done-empty substrate-scope job so render_seed_family's new section
        # doesn't start a real network call in this test.
        ui_jobs._JOBS[(sid, "substrate::RHEA:9")] = {"status": "done", "target": "SEED",
            "progress": {"done": 1, "total": 1}, "error": None,
            "result": {"rows": [], "seed_rhea": [], "skipped": [], "err": None}}
        ui_jobs._JOBS[(sid, "msa::RHEA:9")] = {"status": "done", "target": "SEED",
            "result": {"alignment": {"SEED": "MK-TAY", "M0": "MKQTAY"}, "order": ["SEED", "M0"],
                       "organisms": {"SEED": "(seed)", "M0": "org 0"},
                       "pocket_residues": [{"position": 2, "amino_acid": "K", "role": "binding"}],
                       "raw": "CLUSTAL...", "provenance": {"source": "EBI Clustal Omega"}, "err": None},
            "progress": {"done": 1, "total": 1}, "error": None}
        ui_jobs._JOBS[(sid, "volume::RHEA:9")] = {"status": "done", "target": "SEED",
            "result": {"seed_row": {"accession": "SEED", "organism": "(seed)",
                                    "descriptors": {"volume": 1400.0, "hydrophobicity": 18.0,
                                                    "polarity": 19.0, "druggability": 0.67,
                                                    "polar_sasa": 150.0, "apolar_sasa": 260.0,
                                                    "residue_overlap": 1, "n_anchor": 1}},
                       "rows": [{"accession": "M0", "organism": "org 0",
                                 "descriptors": {"volume": 1600.0, "hydrophobicity": 16.0,
                                                 "polarity": 20.0, "druggability": 0.55,
                                                 "polar_sasa": 170.0, "apolar_sasa": 280.0,
                                                 "residue_overlap": 1, "n_anchor": 1}}],
                       "err": None},
            "progress": {"done": 2, "total": 2}, "error": None}
        from katalistseek.views import homologues
        homologues.render()
    at = AppTest.from_function(script)
    at.session_state["_rank"] = _rank_result_family()
    at.session_state["_hits"] = _seed_branch_blast_hits()
    at = at.run()
    assert not at.exception
    # the descriptor dataframe is present with both the seed reference row and a member row
    dfs = at.get("dataframe")
    flat = " ".join(str(d.value) for d in dfs)
    assert "1400" in flat and "1600" in flat            # seed reference + member volumes


def test_volume_done_with_skipped_member_renders_without_leaking_numeric():
    def script():
        import streamlit as st
        from katalistseek import ui_jobs
        st.session_state["dossier_raw"] = {"smiles": "x"}
        sid = ui_jobs.session_id()
        ui_jobs._JOBS[(sid, "rank")] = {"status": "done", "target": "T",
            "result": st.session_state["_rank"], "progress": {"done": 1, "total": 1}, "error": None}
        ui_jobs._JOBS[(sid, "blast::RHEA:9")] = {"status": "done", "target": "SEED",
            "result": {"hits": st.session_state["_hits"], "err": None},
            "progress": {"done": 1, "total": 1}, "error": None}
        # Hermeticity: seed a done-empty substrate-scope job so render_seed_family's new section
        # doesn't start a real network call in this test.
        ui_jobs._JOBS[(sid, "substrate::RHEA:9")] = {"status": "done", "target": "SEED",
            "progress": {"done": 1, "total": 1}, "error": None,
            "result": {"rows": [], "seed_rhea": [], "skipped": [], "err": None}}
        ui_jobs._JOBS[(sid, "msa::RHEA:9")] = {"status": "done", "target": "SEED",
            "result": {"alignment": {"SEED": "MK-TAY", "M0": "MKQTAY"}, "order": ["SEED", "M0"],
                       "organisms": {"SEED": "(seed)", "M0": "org 0"},
                       "pocket_residues": [{"position": 2, "amino_acid": "K", "role": "binding"}],
                       "raw": "CLUSTAL...", "provenance": {"source": "EBI Clustal Omega"}, "err": None},
            "progress": {"done": 1, "total": 1}, "error": None}
        ui_jobs._JOBS[(sid, "volume::RHEA:9")] = {"status": "done", "target": "SEED",
            "result": {"seed_row": {"accession": "SEED", "organism": "(seed)",
                                    "descriptors": {"volume": 1400.0, "hydrophobicity": 18.0,
                                                    "polarity": 19.0, "druggability": 0.67,
                                                    "polar_sasa": 150.0, "apolar_sasa": 260.0,
                                                    "residue_overlap": 1, "n_anchor": 1}},
                       "rows": [{"accession": "M0", "organism": "org 0",
                                 "descriptors": {"skipped": "no AlphaFold model (no entry)"}}],
                       "err": None},
            "progress": {"done": 2, "total": 2}, "error": None}
        from katalistseek.views import homologues
        homologues.render()
    at = AppTest.from_function(script)
    at.session_state["_rank"] = _rank_result_family()
    at.session_state["_hits"] = _seed_branch_blast_hits()
    at = at.run()
    assert not at.exception
    dfs = at.get("dataframe")
    flat = " ".join(str(d.value) for d in dfs)
    assert "1400" in flat                                # seed row still renders numerically
    assert "no AlphaFold" not in flat                     # skip reason not leaked into the table
    captions = " ".join(c.value for c in at.caption)
    assert "Skipped:" in captions and "no AlphaFold model" in captions


def test_summary_popover_shows_generate_when_no_job():
    def script():
        import streamlit as st
        from katalistseek import ui_jobs

        def _msa_done_job(sid, ui_jobs):
            ui_jobs._JOBS[(sid, "msa::RHEA:9")] = {"status": "done", "target": "SEED",
                "result": {"alignment": {"SEED": "MK-TAY", "M0": "MKQTAY"}, "order": ["SEED", "M0"],
                           "organisms": {"SEED": "(seed)", "M0": "org 0"},
                           "pocket_residues": [{"position": 2, "amino_acid": "K", "role": "binding"}],
                           "raw": "CLUSTAL...", "provenance": {"source": "EBI Clustal Omega"}, "err": None},
                "progress": {"done": 1, "total": 1}, "error": None}

        def _volume_done_job(sid, ui_jobs):
            ui_jobs._JOBS[(sid, "volume::RHEA:9")] = {"status": "done", "target": "SEED",
                "result": {"seed_row": {"accession": "SEED", "organism": "(seed)",
                                        "descriptors": {"volume": 1400.0, "hydrophobicity": 18.0,
                                                        "polarity": 19.0, "druggability": 0.67,
                                                        "polar_sasa": 150.0, "apolar_sasa": 260.0,
                                                        "residue_overlap": 1, "n_anchor": 1}},
                           "rows": [{"accession": "M0", "organism": "org 0",
                                     "descriptors": {"volume": 1600.0, "hydrophobicity": 16.0,
                                                     "polarity": 20.0, "druggability": 0.55,
                                                     "polar_sasa": 170.0, "apolar_sasa": 280.0,
                                                     "residue_overlap": 1, "n_anchor": 1}}],
                           "err": None},
                "progress": {"done": 2, "total": 2}, "error": None}

        st.session_state["dossier_raw"] = {"smiles": "x"}
        st.session_state["target_name"] = "vanillin"
        sid = ui_jobs.session_id()
        ui_jobs._JOBS[(sid, "rank")] = {"status": "done", "target": "T",
            "result": st.session_state["_rank"], "progress": {"done": 1, "total": 1}, "error": None}
        ui_jobs._JOBS[(sid, "blast::RHEA:9")] = {"status": "done", "target": "SEED",
            "result": {"hits": st.session_state["_hits"], "err": None},
            "progress": {"done": 1, "total": 1}, "error": None}
        # Hermeticity: seed a done-empty substrate-scope job so render_seed_family's new section
        # doesn't start a real network call in this test.
        ui_jobs._JOBS[(sid, "substrate::RHEA:9")] = {"status": "done", "target": "SEED",
            "progress": {"done": 1, "total": 1}, "error": None,
            "result": {"rows": [], "seed_rhea": [], "skipped": [], "err": None}}
        _msa_done_job(sid, ui_jobs); _volume_done_job(sid, ui_jobs)
        from katalistseek.views import homologues
        homologues.render()
    at = AppTest.from_function(script)
    at.session_state["_rank"] = _rank_result_family()
    at.session_state["_hits"] = _seed_branch_blast_hits()
    at = at.run()
    assert not at.exception
    text = " ".join(m.value for m in at.markdown) + " ".join(c.value for c in at.caption)
    assert "plain-language reading" in text          # Generate prompt shown in the popover
    assert any("Generate" in b.label for b in at.button)


def test_summary_done_renders_sections_model_and_caveat():
    def script():
        import streamlit as st
        from katalistseek import ui_jobs

        def _msa_done_job(sid, ui_jobs):
            ui_jobs._JOBS[(sid, "msa::RHEA:9")] = {"status": "done", "target": "SEED",
                "result": {"alignment": {"SEED": "MK-TAY", "M0": "MKQTAY"}, "order": ["SEED", "M0"],
                           "organisms": {"SEED": "(seed)", "M0": "org 0"},
                           "pocket_residues": [{"position": 2, "amino_acid": "K", "role": "binding"}],
                           "raw": "CLUSTAL...", "provenance": {"source": "EBI Clustal Omega"}, "err": None},
                "progress": {"done": 1, "total": 1}, "error": None}

        def _volume_done_job(sid, ui_jobs):
            ui_jobs._JOBS[(sid, "volume::RHEA:9")] = {"status": "done", "target": "SEED",
                "result": {"seed_row": {"accession": "SEED", "organism": "(seed)",
                                        "descriptors": {"volume": 1400.0, "hydrophobicity": 18.0,
                                                        "polarity": 19.0, "druggability": 0.67,
                                                        "polar_sasa": 150.0, "apolar_sasa": 260.0,
                                                        "residue_overlap": 1, "n_anchor": 1}},
                           "rows": [{"accession": "M0", "organism": "org 0",
                                     "descriptors": {"volume": 1600.0, "hydrophobicity": 16.0,
                                                     "polarity": 20.0, "druggability": 0.55,
                                                     "polar_sasa": 170.0, "apolar_sasa": 280.0,
                                                     "residue_overlap": 1, "n_anchor": 1}}],
                           "err": None},
                "progress": {"done": 2, "total": 2}, "error": None}

        st.session_state["dossier_raw"] = {"smiles": "x"}
        st.session_state["target_name"] = "vanillin"
        sid = ui_jobs.session_id()
        ui_jobs._JOBS[(sid, "rank")] = {"status": "done", "target": "T",
            "result": st.session_state["_rank"], "progress": {"done": 1, "total": 1}, "error": None}
        ui_jobs._JOBS[(sid, "blast::RHEA:9")] = {"status": "done", "target": "SEED",
            "result": {"hits": st.session_state["_hits"], "err": None},
            "progress": {"done": 1, "total": 1}, "error": None}
        # Hermeticity: seed a done-empty substrate-scope job so render_seed_family's new section
        # doesn't start a real network call in this test.
        ui_jobs._JOBS[(sid, "substrate::RHEA:9")] = {"status": "done", "target": "SEED",
            "progress": {"done": 1, "total": 1}, "error": None,
            "result": {"rows": [], "seed_rhea": [], "skipped": [], "err": None}}
        _msa_done_job(sid, ui_jobs); _volume_done_job(sid, ui_jobs)
        ui_jobs._JOBS[(sid, "pocket_summary::RHEA:9")] = {"status": "done", "target": "local",
            "result": {"ok": True, "model": "qwen3.6:35b", "metrics_meaning": "Volume is size.",
                       "family_reading": "M0 pocket is larger.", "where_to_look": "Try M0 first."},
            "progress": {"done": 1, "total": 1}, "error": None}
        from katalistseek.views import homologues
        homologues.render()
    at = AppTest.from_function(script)
    at.session_state["_rank"] = _rank_result_family()
    at.session_state["_hits"] = _seed_branch_blast_hits()
    at = at.run()
    assert not at.exception
    text = " ".join(m.value for m in at.markdown) + " ".join(c.value for c in at.caption)
    assert "Interpretation by qwen3.6:35b" in text
    assert "What these numbers mean" in text and "Where to look first" in text
    assert "experimentally validated" in text          # the caveat


def test_summary_cloud_second_opinion_shows_both_models():
    def script():
        import streamlit as st
        from katalistseek import ui_jobs

        def _msa_done_job(sid, ui_jobs):
            ui_jobs._JOBS[(sid, "msa::RHEA:9")] = {"status": "done", "target": "SEED",
                "result": {"alignment": {"SEED": "MK-TAY", "M0": "MKQTAY"}, "order": ["SEED", "M0"],
                           "organisms": {"SEED": "(seed)", "M0": "org 0"},
                           "pocket_residues": [{"position": 2, "amino_acid": "K", "role": "binding"}],
                           "raw": "CLUSTAL...", "provenance": {"source": "EBI Clustal Omega"}, "err": None},
                "progress": {"done": 1, "total": 1}, "error": None}

        def _volume_done_job(sid, ui_jobs):
            ui_jobs._JOBS[(sid, "volume::RHEA:9")] = {"status": "done", "target": "SEED",
                "result": {"seed_row": {"accession": "SEED", "organism": "(seed)",
                                        "descriptors": {"volume": 1400.0, "hydrophobicity": 18.0,
                                                        "polarity": 19.0, "druggability": 0.67,
                                                        "polar_sasa": 150.0, "apolar_sasa": 260.0,
                                                        "residue_overlap": 1, "n_anchor": 1}},
                           "rows": [{"accession": "M0", "organism": "org 0",
                                     "descriptors": {"volume": 1600.0, "hydrophobicity": 16.0,
                                                     "polarity": 20.0, "druggability": 0.55,
                                                     "polar_sasa": 170.0, "apolar_sasa": 280.0,
                                                     "residue_overlap": 1, "n_anchor": 1}}],
                           "err": None},
                "progress": {"done": 2, "total": 2}, "error": None}

        st.session_state["dossier_raw"] = {"smiles": "x"}
        st.session_state["target_name"] = "vanillin"
        sid = ui_jobs.session_id()
        ui_jobs._JOBS[(sid, "rank")] = {"status": "done", "target": "T",
            "result": st.session_state["_rank"], "progress": {"done": 1, "total": 1}, "error": None}
        ui_jobs._JOBS[(sid, "blast::RHEA:9")] = {"status": "done", "target": "SEED",
            "result": {"hits": st.session_state["_hits"], "err": None},
            "progress": {"done": 1, "total": 1}, "error": None}
        # Hermeticity: seed a done-empty substrate-scope job so render_seed_family's new section
        # doesn't start a real network call in this test.
        ui_jobs._JOBS[(sid, "substrate::RHEA:9")] = {"status": "done", "target": "SEED",
            "progress": {"done": 1, "total": 1}, "error": None,
            "result": {"rows": [], "seed_rhea": [], "skipped": [], "err": None}}
        _msa_done_job(sid, ui_jobs); _volume_done_job(sid, ui_jobs)
        ui_jobs._JOBS[(sid, "pocket_summary::RHEA:9")] = {"status": "done", "target": "local",
            "result": {"ok": True, "model": "qwen3.6:35b", "metrics_meaning": "a",
                       "family_reading": "b", "where_to_look": "c"},
            "progress": {"done": 1, "total": 1}, "error": None}
        ui_jobs._JOBS[(sid, "pocket_summary_cloud::RHEA:9")] = {"status": "done", "target": "cloud",
            "result": {"ok": True, "model": "claude-haiku-4-5", "metrics_meaning": "a2",
                       "family_reading": "b2", "where_to_look": "c2"},
            "progress": {"done": 1, "total": 1}, "error": None}
        from katalistseek.views import homologues
        homologues.render()
    at = AppTest.from_function(script)
    at.session_state["_rank"] = _rank_result_family()
    at.session_state["_hits"] = _seed_branch_blast_hits()
    at = at.run()
    assert not at.exception
    text = " ".join(m.value for m in at.markdown)
    assert "Interpretation by qwen3.6:35b" in text and "Interpretation by claude-haiku-4-5" in text


def test_summary_popover_suppressed_when_all_rows_skipped():
    # The gate at the end of _render_volume_section only offers the interpretation popover when
    # at least one row has real descriptors. When every row (seed + orthologs) was skipped for
    # lack of an AlphaFold model, the popover must not be offered at all.
    def script():
        import streamlit as st
        from katalistseek import ui_jobs

        def _msa_done_job(sid, ui_jobs):
            ui_jobs._JOBS[(sid, "msa::RHEA:9")] = {"status": "done", "target": "SEED",
                "result": {"alignment": {"SEED": "MK-TAY", "M0": "MKQTAY"}, "order": ["SEED", "M0"],
                           "organisms": {"SEED": "(seed)", "M0": "org 0"},
                           "pocket_residues": [{"position": 2, "amino_acid": "K", "role": "binding"}],
                           "raw": "CLUSTAL...", "provenance": {"source": "EBI Clustal Omega"}, "err": None},
                "progress": {"done": 1, "total": 1}, "error": None}

        def _volume_done_job(sid, ui_jobs):
            ui_jobs._JOBS[(sid, "volume::RHEA:9")] = {"status": "done", "target": "SEED",
                "result": {"seed_row": {"accession": "SEED", "organism": "(seed)",
                                        "descriptors": {"skipped": "no AlphaFold model (SEED)"}},
                           "rows": [{"accession": "M0", "organism": "org 0",
                                     "descriptors": {"skipped": "no AlphaFold model (M0)"}}],
                           "err": None},
                "progress": {"done": 2, "total": 2}, "error": None}

        st.session_state["dossier_raw"] = {"smiles": "x"}
        st.session_state["target_name"] = "vanillin"
        sid = ui_jobs.session_id()
        ui_jobs._JOBS[(sid, "rank")] = {"status": "done", "target": "T",
            "result": st.session_state["_rank"], "progress": {"done": 1, "total": 1}, "error": None}
        ui_jobs._JOBS[(sid, "blast::RHEA:9")] = {"status": "done", "target": "SEED",
            "result": {"hits": st.session_state["_hits"], "err": None},
            "progress": {"done": 1, "total": 1}, "error": None}
        # Hermeticity: seed a done-empty substrate-scope job so render_seed_family's new section
        # doesn't start a real network call in this test.
        ui_jobs._JOBS[(sid, "substrate::RHEA:9")] = {"status": "done", "target": "SEED",
            "progress": {"done": 1, "total": 1}, "error": None,
            "result": {"rows": [], "seed_rhea": [], "skipped": [], "err": None}}
        _msa_done_job(sid, ui_jobs); _volume_done_job(sid, ui_jobs)
        from katalistseek.views import homologues
        homologues.render()
    at = AppTest.from_function(script)
    at.session_state["_rank"] = _rank_result_family()
    at.session_state["_hits"] = _seed_branch_blast_hits()
    at = at.run()
    assert not at.exception
    text = " ".join(m.value for m in at.markdown) + " ".join(c.value for c in at.caption)
    assert "plain-language reading" not in text
    assert not any("Generate" in b.label for b in at.button if "sum" in (b.key or ""))
    assert "Interpretation of this information" not in text
    popover_labels = [p.proto.popover.label for p in at.get("popover")]
    assert "Interpretation of this information" not in popover_labels


def test_generate_translates_ui_backend_to_engine_for_make_llm(monkeypatch):
    # REGRESSION: the header stores backend as "local"/"cloud", but make_llm only accepts
    # "ollama"/"anthropic" (else ValueError). The popover must translate the UI label to the
    # engine name before handing it to the worker — like mode1.py/discovery.py do — otherwise
    # clicking Generate raises "Interpretation unavailable (ValueError)". Here backend="cloud"
    # must reach the worker as "anthropic".
    from katalistseek import workers as _w, ui_jobs as _uij
    cap = {}

    def _rec(handle, backend, table_rows, context):
        cap["backend"] = backend

    def _sync_start(name, target, worker, **k):
        class _H:
            def set_result(self, *a, **k): pass
            def set_progress(self, *a, **k): pass
        worker(_H())

    monkeypatch.setattr(_w, "pocket_summary_worker", _rec)
    monkeypatch.setattr(_uij, "start_job", _sync_start)

    def script():
        import streamlit as st
        from katalistseek import ui_jobs

        def _msa_done_job(sid, ui_jobs):
            ui_jobs._JOBS[(sid, "msa::RHEA:9")] = {"status": "done", "target": "SEED",
                "result": {"alignment": {"SEED": "MK-TAY", "M0": "MKQTAY"}, "order": ["SEED", "M0"],
                           "organisms": {"SEED": "(seed)", "M0": "org 0"},
                           "pocket_residues": [{"position": 2, "amino_acid": "K", "role": "binding"}],
                           "raw": "CLUSTAL...", "provenance": {"source": "EBI Clustal Omega"}, "err": None},
                "progress": {"done": 1, "total": 1}, "error": None}

        def _volume_done_job(sid, ui_jobs):
            ui_jobs._JOBS[(sid, "volume::RHEA:9")] = {"status": "done", "target": "SEED",
                "result": {"seed_row": {"accession": "SEED", "organism": "(seed)",
                                        "descriptors": {"volume": 1400.0, "hydrophobicity": 18.0,
                                                        "polarity": 19.0, "druggability": 0.67,
                                                        "polar_sasa": 150.0, "apolar_sasa": 260.0,
                                                        "residue_overlap": 1, "n_anchor": 1}},
                           "rows": [{"accession": "M0", "organism": "org 0",
                                     "descriptors": {"volume": 1600.0, "hydrophobicity": 16.0,
                                                     "polarity": 20.0, "druggability": 0.55,
                                                     "polar_sasa": 170.0, "apolar_sasa": 280.0,
                                                     "residue_overlap": 1, "n_anchor": 1}}],
                           "err": None},
                "progress": {"done": 2, "total": 2}, "error": None}

        st.session_state["backend"] = "cloud"
        st.session_state["dossier_raw"] = {"smiles": "x"}
        st.session_state["target_name"] = "vanillin"
        sid = ui_jobs.session_id()
        ui_jobs._JOBS[(sid, "rank")] = {"status": "done", "target": "T",
            "result": st.session_state["_rank"], "progress": {"done": 1, "total": 1}, "error": None}
        ui_jobs._JOBS[(sid, "blast::RHEA:9")] = {"status": "done", "target": "SEED",
            "result": {"hits": st.session_state["_hits"], "err": None},
            "progress": {"done": 1, "total": 1}, "error": None}
        # Hermeticity: seed a done-empty substrate-scope job so render_seed_family's new section
        # doesn't start a real network call in this test.
        ui_jobs._JOBS[(sid, "substrate::RHEA:9")] = {"status": "done", "target": "SEED",
            "progress": {"done": 1, "total": 1}, "error": None,
            "result": {"rows": [], "seed_rhea": [], "skipped": [], "err": None}}
        _msa_done_job(sid, ui_jobs); _volume_done_job(sid, ui_jobs)
        from katalistseek.views import homologues
        homologues.render()

    at = AppTest.from_function(script)
    at.session_state["_rank"] = _rank_result_family()
    at.session_state["_hits"] = _seed_branch_blast_hits()
    at = at.run()
    assert not at.exception
    gen = [b for b in at.button if (b.key or "").startswith("gen_sum")]
    assert gen, "Generate button not found"
    gen[0].click().run()
    assert cap.get("backend") == "anthropic"   # engine name make_llm accepts, NOT the UI label "cloud"


def _seed_summary_scaffold_src():
    # Source for the seed helpers, inlined into each AppTest script() (AppTest.from_function only
    # execs the passed function's own source, so module-level helpers are invisible in the closure).
    pass


def test_summary_running_shows_spinner_outside_popover():
    # While the summary job runs, a spinner is shown OUTSIDE the popover and the section polls
    # (st.rerun) so the finished result gets rendered into the popover. Stub st.rerun so the poll
    # doesn't loop to the AppTest timeout.
    def script():
        import streamlit as st
        from katalistseek import ui_jobs
        st.rerun = lambda: None
        st.session_state["dossier_raw"] = {"smiles": "x"}
        st.session_state["target_name"] = "vanillin"
        sid = ui_jobs.session_id()
        ui_jobs._JOBS[(sid, "rank")] = {"status": "done", "target": "T",
            "result": st.session_state["_rank"], "progress": {"done": 1, "total": 1}, "error": None}
        ui_jobs._JOBS[(sid, "blast::RHEA:9")] = {"status": "done", "target": "SEED",
            "result": {"hits": st.session_state["_hits"], "err": None},
            "progress": {"done": 1, "total": 1}, "error": None}
        # Hermeticity: seed a done-empty substrate-scope job so render_seed_family's new section
        # doesn't start a real network call in this test.
        ui_jobs._JOBS[(sid, "substrate::RHEA:9")] = {"status": "done", "target": "SEED",
            "progress": {"done": 1, "total": 1}, "error": None,
            "result": {"rows": [], "seed_rhea": [], "skipped": [], "err": None}}
        ui_jobs._JOBS[(sid, "msa::RHEA:9")] = {"status": "done", "target": "SEED",
            "result": {"alignment": {"SEED": "MK-TAY", "M0": "MKQTAY"}, "order": ["SEED", "M0"],
                       "organisms": {"SEED": "(seed)", "M0": "org 0"},
                       "pocket_residues": [{"position": 2, "amino_acid": "K", "role": "binding"}],
                       "raw": "CLUSTAL...", "provenance": {"source": "EBI Clustal Omega"}, "err": None},
            "progress": {"done": 1, "total": 1}, "error": None}
        ui_jobs._JOBS[(sid, "volume::RHEA:9")] = {"status": "done", "target": "SEED",
            "result": {"seed_row": {"accession": "SEED", "organism": "(seed)",
                                    "descriptors": {"volume": 1400.0, "hydrophobicity": 18.0,
                                                    "polarity": 19.0, "druggability": 0.67,
                                                    "polar_sasa": 150.0, "apolar_sasa": 260.0,
                                                    "residue_overlap": 1, "n_anchor": 1}},
                       "rows": [{"accession": "M0", "organism": "org 0",
                                 "descriptors": {"volume": 1600.0, "hydrophobicity": 16.0,
                                                 "polarity": 20.0, "druggability": 0.55,
                                                 "polar_sasa": 170.0, "apolar_sasa": 280.0,
                                                 "residue_overlap": 1, "n_anchor": 1}}], "err": None},
            "progress": {"done": 2, "total": 2}, "error": None}
        ui_jobs._JOBS[(sid, "pocket_summary::RHEA:9")] = {"status": "running", "target": "local",
            "result": None, "progress": {"done": 0, "total": 1}, "error": None}
        from katalistseek.views import homologues
        homologues.render()
    at = AppTest.from_function(script)
    at.session_state["_rank"] = _rank_result_family()
    at.session_state["_hits"] = _seed_branch_blast_hits()
    at = at.run()
    assert not at.exception   # the outside spinner + poll path renders without error


def test_summary_done_shows_reopen_guidance():
    # When the summary job is done, a guidance caption OUTSIDE the popover nudges the user to
    # reopen the popover to read the result (the result itself stays inside the popover).
    def script():
        import streamlit as st
        from katalistseek import ui_jobs
        st.session_state["dossier_raw"] = {"smiles": "x"}
        st.session_state["target_name"] = "vanillin"
        sid = ui_jobs.session_id()
        ui_jobs._JOBS[(sid, "rank")] = {"status": "done", "target": "T",
            "result": st.session_state["_rank"], "progress": {"done": 1, "total": 1}, "error": None}
        ui_jobs._JOBS[(sid, "blast::RHEA:9")] = {"status": "done", "target": "SEED",
            "result": {"hits": st.session_state["_hits"], "err": None},
            "progress": {"done": 1, "total": 1}, "error": None}
        # Hermeticity: seed a done-empty substrate-scope job so render_seed_family's new section
        # doesn't start a real network call in this test.
        ui_jobs._JOBS[(sid, "substrate::RHEA:9")] = {"status": "done", "target": "SEED",
            "progress": {"done": 1, "total": 1}, "error": None,
            "result": {"rows": [], "seed_rhea": [], "skipped": [], "err": None}}
        ui_jobs._JOBS[(sid, "msa::RHEA:9")] = {"status": "done", "target": "SEED",
            "result": {"alignment": {"SEED": "MK-TAY", "M0": "MKQTAY"}, "order": ["SEED", "M0"],
                       "organisms": {"SEED": "(seed)", "M0": "org 0"},
                       "pocket_residues": [{"position": 2, "amino_acid": "K", "role": "binding"}],
                       "raw": "CLUSTAL...", "provenance": {"source": "EBI Clustal Omega"}, "err": None},
            "progress": {"done": 1, "total": 1}, "error": None}
        ui_jobs._JOBS[(sid, "volume::RHEA:9")] = {"status": "done", "target": "SEED",
            "result": {"seed_row": {"accession": "SEED", "organism": "(seed)",
                                    "descriptors": {"volume": 1400.0, "hydrophobicity": 18.0,
                                                    "polarity": 19.0, "druggability": 0.67,
                                                    "polar_sasa": 150.0, "apolar_sasa": 260.0,
                                                    "residue_overlap": 1, "n_anchor": 1}},
                       "rows": [{"accession": "M0", "organism": "org 0",
                                 "descriptors": {"volume": 1600.0, "hydrophobicity": 16.0,
                                                 "polarity": 20.0, "druggability": 0.55,
                                                 "polar_sasa": 170.0, "apolar_sasa": 280.0,
                                                 "residue_overlap": 1, "n_anchor": 1}}], "err": None},
            "progress": {"done": 2, "total": 2}, "error": None}
        ui_jobs._JOBS[(sid, "pocket_summary::RHEA:9")] = {"status": "done", "target": "local",
            "result": {"ok": True, "model": "qwen3.6:35b", "metrics_meaning": "m",
                       "family_reading": "f", "where_to_look": "w"},
            "progress": {"done": 1, "total": 1}, "error": None}
        from katalistseek.views import homologues
        homologues.render()
    at = AppTest.from_function(script)
    at.session_state["_rank"] = _rank_result_family()
    at.session_state["_hits"] = _seed_branch_blast_hits()
    at = at.run()
    assert not at.exception
    captions = " ".join(c.value for c in at.caption)
    assert "Interpretation ready" in captions and "reopen" in captions.lower()


def test_interpretation_target_is_none_for_enzyme_branch():
    from katalistseek.views.homologues import _interpretation_target
    assert _interpretation_target("enzyme:P41088", "naringenin") is None   # Mode 2: no target
    assert _interpretation_target("RHEA:9", "naringenin") == "naringenin"   # Mode 1: keep target
    assert _interpretation_target(None, "x") == "x"


def test_mode1_coherent_branch_shows_literature_search_gated():
    # Coherent family (seed + 6 members >=50%) -> the branch renders the literature search section
    # with a Search button, and fires NO Europe PMC job until it is clicked.
    def script():
        import streamlit as st
        from katalistseek import ui_jobs
        st.session_state["dossier_raw"] = {"smiles": "x"}
        sid = ui_jobs.session_id()
        ui_jobs._JOBS[(sid, "rank")] = {"status": "done", "target": "T",
            "result": st.session_state["_rank"], "progress": {"done": 1, "total": 1}, "error": None}
        ui_jobs._JOBS[(sid, "blast::RHEA:9")] = {"status": "done", "target": "SEED",
            "result": {"hits": st.session_state["_hits"], "err": None},
            "progress": {"done": 1, "total": 1}, "error": None}
        ui_jobs._JOBS[(sid, "substrate::RHEA:9")] = {"status": "done", "target": "SEED",
            "progress": {"done": 1, "total": 1}, "error": None,
            "result": {"rows": [], "seed_rhea": [], "skipped": [], "err": None}}
        from katalistseek.views import homologues
        homologues.render()
    at = AppTest.from_function(script)
    at.session_state["_rank"] = _rank_result_family()
    at.session_state["_hits"] = _seed_branch_blast_hits()
    at = at.run()
    assert not at.exception
    text = " ".join(m.value for m in at.markdown)
    assert "Search the literature (Europe PMC)" in text            # section present in the branch
    assert any((b.key or "") == "litbtn_RHEA:9" for b in at.button)   # button present, gated
    assert not any("litsearch::RHEA:9" in k[1] for k in _uij._JOBS)   # no search fired on load


def test_mode1_incoherent_branch_has_no_literature_search():
    # Gate SHUT (seed + only a distant <50% relative) -> no literature search section at all.
    def script():
        import streamlit as st
        from katalistseek import ui_jobs
        st.session_state["dossier_raw"] = {"smiles": "x"}
        sid = ui_jobs.session_id()
        ui_jobs._JOBS[(sid, "rank")] = {"status": "done", "target": "T",
            "result": st.session_state["_rank"], "progress": {"done": 1, "total": 1}, "error": None}
        hits = [{"accession": {"value": "SEED", "provenance": {"url": "u"}}, "reviewed": True,
                 "identity": 100.0, "evalue": 0.0, "protein_name": "VAO", "organism": "Penicillium"},
                {"accession": {"value": "D1", "provenance": {"url": "u"}}, "reviewed": True,
                 "identity": 33.0, "evalue": 1e-30, "protein_name": "cresol dh", "organism": "Pseudomonas"}]
        ui_jobs._JOBS[(sid, "blast::RHEA:9")] = {"status": "done", "target": "SEED",
            "result": {"hits": hits, "err": None}, "progress": {"done": 1, "total": 1}, "error": None}
        ui_jobs._JOBS[(sid, "substrate::RHEA:9")] = {"status": "done", "target": "SEED",
            "progress": {"done": 1, "total": 1}, "error": None,
            "result": {"rows": [], "seed_rhea": [], "skipped": [], "err": None}}
        from katalistseek.views import homologues
        homologues.render()
    at = AppTest.from_function(script)
    r = _rank_result_family(); r["reactions"][0]["rhea_id"] = "RHEA:9"
    at.session_state["_rank"] = r
    at = at.run()
    assert not at.exception
    text = " ".join(m.value for m in at.markdown)
    assert "Search the literature (Europe PMC)" not in text


def test_conservation_popover_colors_and_count_row():
    # A pocket residue where one member conserves the seed's centre and one diverges: expect a green
    # centre (conserved) + a red centre (divergent) span and a "/ 2" conserved-count over 2 members.
    def script():
        from katalistseek.views import homologues
        msa = {"alignment": {"SEED": "MK-TAY", "M0": "MKQTAY", "M1": "MRQTAY"},
               "order": ["SEED", "M0", "M1"],
               "organisms": {"SEED": "(seed)", "M0": "org0", "M1": "org1"},
               "pocket_residues": [{"position": 2, "amino_acid": "K", "role": "binding"}]}
        homologues._render_conservation_popover(msa)
    at = AppTest.from_function(script).run()
    assert not at.exception
    md = " ".join(m.value for m in at.markdown)
    assert "#1a7f37" in md and "#cf222e" in md      # a conserved (green) + a divergent (red) centre
    assert "/ 2" in md                               # conserved-count row over 2 non-seed members
    assert "conserved" in md.lower()


def test_conservation_popover_escapes_organism_html():
    # An organism string containing HTML must be escaped, not rendered raw, inside the unsafe-HTML table.
    def script():
        from katalistseek.views import homologues
        msa = {"alignment": {"SEED": "MK-TAY", "M0": "MKQTAY"},
               "order": ["SEED", "M0"],
               "organisms": {"SEED": "(seed)", "M0": "<script>x</script>"},
               "pocket_residues": [{"position": 2, "amino_acid": "K", "role": "binding"}]}
        homologues._render_conservation_popover(msa)
    at = AppTest.from_function(script).run()
    assert not at.exception
    md = " ".join(m.value for m in at.markdown)
    assert "<script>x</script>" not in md          # raw tag must NOT appear
    assert "&lt;script&gt;x&lt;/script&gt;" in md   # escaped form appears instead


def test_fmt_window_isolates_and_sizes_centre():
    from katalistseek.views.homologues import _fmt_window
    out = _fmt_window("ABCDE", 2, True)          # centre index 2 = 'C', conserved -> green
    assert "font-size:1.2em" in out and "margin:0 4px" in out   # centre bigger + gap
    assert "font-size:0.8em" in out                              # flanks smaller
    assert "#1a7f37" in out                                      # still colored (conserved green)
