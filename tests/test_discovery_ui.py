import pytest
from streamlit.testing.v1 import AppTest
from katalistseek import ui_jobs as _uij
from katalistseek.ui import positive_control_badge


@pytest.fixture(autouse=True)
def _clear_jobs():
    # AppTest runs all share session_id "default"; the ui_jobs registry is a module global,
    # so jobs from one test would leak into the next. Clear before and after each test.
    _uij._JOBS.clear()
    yield
    _uij._JOBS.clear()


def _seeded_app(fetch_result):
    """Run the discovery view headlessly with a seeded fetch job + target."""
    def script():
        import types
        import streamlit as st
        from katalistseek import ui_jobs
        # seed target + a completed fetch job in the module-global registry.
        # dossier_raw["smiles"] is a Claim-like object (has .value), matching how
        # header.py populates it and how render() reads raw["smiles"].value.
        st.session_state["dossier_raw"] = {"smiles": types.SimpleNamespace(value="Oc1ccc(cc1)C1CC(=O)c2c(O)cc(O)cc2O1")}
        ui_jobs._JOBS[(ui_jobs.session_id(), "discovery_fetch")] = {
            "status": "done", "target": "Oc1ccc(cc1)C1CC(=O)c2c(O)cc(O)cc2O1",
            "result": st.session_state["_fetch"], "progress": {"done": 1, "total": 1}, "error": None}
        from katalistseek.views import discovery
        discovery.render()
    at = AppTest.from_function(script)
    at.session_state["_fetch"] = fetch_result
    return at.run()


def _route(cid="A1", producing=True):
    # verdict carries feasible/confidence/rationale/pocket_features/reasoning — the
    # required fields real serialized discovery data always includes (see model.py /
    # test_discovery.py). The flow-card body reads them, so the fixture must supply them.
    r = {"analog": {"value": cid, "label": "grounded", "provenance": {"url": "u"}},
         "analog_smiles": "c1ccccc1", "analog_name": cid, "core_fraction": 0.9,
         "delta": {"summary": "s", "mcs_smarts": "", "analogue_only": ["O"], "target_only": []},
         "producing": [{"rhea_id": "RHEA:9"}] if producing else [], "candidates": [],
         "classes": [{"verdict": {"feasible": "plausible", "confidence": "high",
                                  "rationale": "room", "pocket_features": "cleft",
                                  "substrate_smiles": "CCO", "reasoning": {"model": "stub"}},
                      "ec": "5.5.1.6", "protein_name": "Chalcone isomerase",
                      "members": [{"accession": "P41088", "protein_name": "CHI1", "reviewed": True}]}],
         "demoted_classes": []}
    return r


def test_processed_banner_renders_without_error_and_shows_name():
    at = _seeded_app({"routes": [_route("naringenin")], "substrate_only": [], "grid": [],
                      "refused": False, "message": "1 auto route"})
    assert not at.exception
    text = " ".join(el.value for el in at.markdown) + " ".join(str(e.label) for e in at.expander)
    assert "naringenin" in text          # the per-molecule banner is present by name
    assert "Chalcone isomerase" in text  # grounded protein_name is shown next to the EC
    assert "rhea-db.org/rhea?query=ec:5.5.1.6" in text     # EC links to its Rhea page
    assert "uniprot.org/uniprotkb/P41088/entry" in text    # ortholog accession links to UniProt


def test_reasoned_card_shows_grounded_reaction_and_second_opinion():
    # The reasoned card (not just the pending preview) must surface the grounded Rhea reaction
    # string so a human can judge the transformation, AND offer a cloud second opinion even when
    # the deterministic gate and LLM agree (the universal "dig deeper" affordance).
    route = _route("reactmol")
    route["classes"][0]["reaction_equation"] = "a chalcone = a flavanone"
    at = _seeded_app({"routes": [route], "substrate_only": [], "grid": [],
                      "refused": False, "message": "1 auto route"})
    assert not at.exception
    captions = " ".join(el.value for el in at.caption)
    assert "a chalcone = a flavanone" in captions   # grounded reaction shown on the REASONED card
    # cloud second-opinion button present even with no disagreement (universal "dig deeper")
    assert any("second opinion" in (b.label or "").lower() for b in at.button)


def _verdict_class(name, acc, ec, feasible, rationale):
    return {"verdict": {"feasible": feasible, "confidence": "high", "rationale": rationale,
                        "pocket_features": "cleft", "substrate_smiles": "CCO", "reasoning": {"model": "stub"}},
            "ec": ec, "protein_name": name,
            "members": [{"accession": acc, "protein_name": name, "reviewed": True}]}


def test_multiple_reactions_each_get_an_expander_ranked_plausible_first():
    # >1 reaction for an analog: each reaction gets its OWN expander (foldable), ranked best-first
    # (plausible before unlikely) even when listed unlikely-first. The analogue itself is no longer
    # an expander — it's an always-visible section.
    route = _route("multimol")
    route["classes"] = [_verdict_class("Unlikely enzyme", "Q11111", "1.1.1.1", "unlikely", "UNLIK_RAT"),
                        _verdict_class("Plausible enzyme", "P41088", "5.5.1.6", "plausible", "PLAUS_RAT")]
    at = _seeded_app({"routes": [route], "substrate_only": [], "grid": [],
                      "refused": False, "message": "1 auto route"})
    assert not at.exception
    rxn_labels = [e.label for e in at.expander if "enzyme" in (e.label or "").lower()]
    assert rxn_labels == ["plausible · Plausible enzyme", "unlikely · Unlikely enzyme"]  # ranked, one each
    md = " ".join(m.value for m in at.markdown)
    assert "PLAUS_RAT" in md and "UNLIK_RAT" in md          # both reactions' reasoning rendered


def test_bucket_caps_analogue_sections_with_show_more():
    # A bucket longer than the cap shows only the first _BUCKET_CAP analogue sections plus a
    # 'show N more' control; clicking it reveals the rest.
    from katalistseek.views.discovery import _BUCKET_CAP
    # distinct analog_smiles per section (real analogues differ) -> unique widget keys.
    # Cap applies to reasoned buckets, so seed the Product homologue bucket.
    routes = [dict(_route(f"mol{i}"), analog_smiles="C" * (i + 1) + "O") for i in range(_BUCKET_CAP + 2)]
    at = _seeded_app_reasoned({"target": "x", "refused": False, "message": "m",
                               "reasoning_error": None, "relevance_error": None,
                               "product_homologue": routes, "substrate_homologue": [], "grid": []})
    assert not at.exception
    mds = " ".join(el.value for el in at.markdown)
    assert "mol0" in mds and f"mol{_BUCKET_CAP - 1}" in mds       # first cap shown
    assert f"mol{_BUCKET_CAP}" not in mds                          # beyond the cap hidden
    more = [b for b in at.button if "show 2 more" in (b.label or "")]
    assert more, "expected a 'show 2 more analogues' button"
    at2 = more[0].click().run()
    mds2 = " ".join(el.value for el in at2.markdown)
    assert f"mol{_BUCKET_CAP + 1}" in mds2                         # revealed after click


def test_demoted_class_shows_name_and_links_too():
    # demoted_classes (split_route_by_relevance) carries protein_name per-member only, not at
    # the class top level — the view must look it up via the representative accession.
    route = _route("demotedmol")
    route["classes"] = []
    route["demoted_classes"] = [{"ec": "1.1.1.1", "representative": "Q12345",
                                 "members": [{"accession": "Q12345", "protein_name": "Some dehydrogenase",
                                             "reviewed": True}],
                                 "relevance": {"tier": "unclear"}, "note": "incidental release"}]
    at = _seeded_app({"routes": [route], "substrate_only": [], "grid": [],
                      "refused": False, "message": "1 auto route"})
    assert not at.exception
    text = " ".join(el.value for el in at.markdown)
    assert "Some dehydrogenase" in text
    assert "rhea-db.org/rhea?query=ec:1.1.1.1" in text
    assert "uniprot.org/uniprotkb/Q12345/entry" in text


def test_ec_missing_shows_placeholder_without_broken_link():
    route = _route("noec")
    route["classes"][0]["ec"] = None
    route["classes"][0]["protein_name"] = None
    at = _seeded_app({"routes": [route], "substrate_only": [], "grid": [],
                      "refused": False, "message": "1 auto route"})
    assert not at.exception
    text = " ".join(el.value for el in at.markdown)
    assert "EC —" in text
    assert "(unnamed enzyme)" in text
    assert "rhea-db.org" not in text


def test_reaction_incompatible_class_shows_note_and_signals():
    # A class demoted by the reaction-compatibility filter carries verdict=None + a note +
    # reaction_compat.signals — the flow card must render it (not silently skip it, which is
    # what happens to a plain substrate-unresolvable class with no reaction_compat).
    route = _route("incompatmol")
    route["classes"] = [{"verdict": None, "ec": "2.1.1.1", "protein_name": "O-methyltransferase",
                          "members": [{"accession": "P99999", "protein_name": "OMT1", "reviewed": True}],
                          "note": "reaction-incompatible: methylates the 4'-OH, target lacks it",
                          "reaction_compat": {"signal_verdict": "incompatible", "compatible": "incompatible",
                                              "confidence": "high", "disagrees": False, "backend": "ollama",
                                              "rationale": "methylates the 4'-OH, target lacks it",
                                              "signals": {"reaction_centre_overlap": False,
                                                          "delta_direction_peak": True}}}]
    at = _seeded_app({"routes": [route], "substrate_only": [], "grid": [],
                      "refused": False, "message": "1 auto route"})
    assert not at.exception
    text = " ".join(el.value for el in at.markdown)
    captions = " ".join(el.value for el in at.caption)
    assert "reaction-incompatible" in text
    assert "O-methyltransferase" in text
    assert "reaction-incompatible: methylates the 4'-OH, target lacks it" in captions
    assert "reaction-centre overlap: False" in captions
    assert "Δ-direction peak: True" in captions
    # the LLM's advisory verdict + rationale are surfaced in the Model reasoning popover (markdown,
    # green because it agrees with the gate); the rationale label is bold.
    assert "local model: incompatible — agrees with the signals" in text
    assert "local model rationale:" in text
    assert "methylates the 4'-OH, target lacks it" in text


def test_demoted_class_surfaces_llm_disagreement():
    # A signal-demoted class whose advisory LLM DISAGREES (thinks it could work) shows an amber
    # dissent + a second-opinion nudge — the deterministic note is not the only voice.
    route = _route("dissentmol")
    route["classes"] = [{"verdict": None, "ec": "1.14.14.81", "protein_name": "Flavonoid hydroxylase",
                          "members": [{"accession": "P00001", "protein_name": "F3H", "reviewed": True}],
                          "note": "reaction-incompatible (deterministic): size-direction conflict",
                          "substrate": {"smiles": "CCO"},
                          "reaction_compat": {"signal_verdict": "incompatible", "compatible": "compatible",
                                              "disagrees": True, "backend": "ollama",
                                              "rationale": "the change is distal to the site",
                                              "signals": {"reaction_centre_overlap": True,
                                                          "delta_direction_peak": True}}}]
    at = _seeded_app({"routes": [route], "substrate_only": [], "grid": [],
                      "refused": False, "message": "1 auto route"})
    assert not at.exception
    text = " ".join(el.value for el in at.markdown)
    assert "disagrees with the signals" in text.lower()
    assert "the change is distal to the site" in text


def test_flow_card_badges_advisory_disagreement_on_passed_class():
    # A class that PASSED the deterministic gate (signal_verdict compatible) but whose advisory
    # LLM dissents (disagrees True) shows an amber "local model disagrees" badge + the local
    # model's reasoning, nudging the user to a second opinion.
    route = _route("disagreemol")
    route["classes"][0]["reaction_compat"] = {
        "signal_verdict": "compatible", "compatible": "incompatible", "disagrees": True,
        "backend": "ollama", "reasoning": "the methoxy sits on the reacting hydroxyl",
        "rationale": "reaction would strip it",
        "signals": {"reaction_centre_overlap": False, "delta_direction_peak": False}}
    at = _seeded_app({"routes": [route], "substrate_only": [], "grid": [],
                      "refused": False, "message": "1 auto route"})
    assert not at.exception
    text = " ".join(el.value for el in at.markdown)
    assert "disagrees with the signals" in text.lower()
    assert any("second opinion" in (b.label or "").lower() for b in at.button)
    assert "the methoxy sits on the reacting hydroxyl" in text


def test_cloud_primary_read_labels_as_cloud_model_no_cloud_nudge():
    # When the reasoning ran on the cloud backend, the read is labelled "cloud model" (not
    # "local model"), and a dissent does NOT push a cloud second opinion (it's already cloud).
    route = _route("cloudmol")
    route["classes"][0]["reaction_compat"] = {
        "signal_verdict": "compatible", "compatible": "incompatible", "disagrees": True,
        "backend": "anthropic", "rationale": "reaction would strip it",
        "signals": {"reaction_centre_overlap": False, "delta_direction_peak": False}}
    at = _seeded_app({"routes": [route], "substrate_only": [], "grid": [],
                      "refused": False, "message": "1 auto route"})
    assert not at.exception
    text = " ".join(el.value for el in at.markdown).lower()
    caps = " ".join(el.value for el in at.caption).lower()
    assert "cloud model:" in text and "local model" not in text     # labelled by actual backend
    assert "a cloud second opinion may help" not in caps            # already cloud -> no such nudge
    assert not any("second opinion" in (b.label or "").lower() for b in at.button)  # button hidden


def test_substrate_unresolvable_class_still_skipped_without_reaction_compat():
    # Pre-existing behavior for verdict=None with no reaction_compat (or not "incompatible")
    # must be unchanged: nothing rendered for that class.
    route = _route("unresolvedmol")
    route["classes"] = [{"verdict": None, "ec": "3.1.1.1", "protein_name": "Some hydrolase",
                          "members": [{"accession": "Q88888", "protein_name": "HYD1", "reviewed": True}],
                          "note": "substrate-space fit check unavailable "
                                  "(native substrate not resolvable to a concrete structure)"}]
    at = _seeded_app({"routes": [route], "substrate_only": [], "grid": [],
                      "refused": False, "message": "1 auto route"})
    assert not at.exception
    text = " ".join(el.value for el in at.markdown)
    assert "Some hydrolase" not in text
    assert "reaction-incompatible" not in text


def _grid_entry(cid, smiles="c1ccccc1"):
    return {"analog": {"value": cid, "label": "grounded", "provenance": {"url": "u"}},
            "analog_smiles": smiles, "analog_name": cid, "core_fraction": 0.7,
            "delta": {"analogue_only": [], "target_only": ["O"], "mcs_smarts": ""},
            "oligomer": {"drop": False}, "grounded": False, "chebi_ids": []}


def test_grid_renders_tiles_and_show_count_caption():
    grid = [_grid_entry(f"cand{i}") for i in range(8)]
    at = _seeded_app({"routes": [], "substrate_only": [], "grid": grid,
                      "refused": False, "message": "8 in grid"})
    assert not at.exception
    blob = " ".join(el.value for el in at.markdown) + " ".join(el.value for el in at.caption)
    assert "cand0" in blob                      # first tile rendered
    assert "of 8" in blob                        # "showing N of 8" caption present


def _seeded_app_reasoned(reason_result):
    """Run the discovery view with a completed fetch AND reason job seeded."""
    def script():
        import types
        import streamlit as st
        from katalistseek import ui_jobs
        tgt = "Oc1ccc(cc1)C1CC(=O)c2c(O)cc(O)cc2O1"
        st.session_state["dossier_raw"] = {"smiles": types.SimpleNamespace(value=tgt)}
        sid = ui_jobs.session_id()
        ui_jobs._JOBS[(sid, "discovery_fetch")] = {
            "status": "done", "target": tgt,
            "result": {"routes": [], "substrate_only": [], "grid": [], "refused": False, "message": "m"},
            "progress": {"done": 1, "total": 1}, "error": None}
        ui_jobs._JOBS[(sid, "discovery_reason")] = {
            "status": "done", "target": tgt, "result": st.session_state["_reason"],
            "progress": {"done": 2, "total": 2}, "error": None}
        from katalistseek.views import discovery
        discovery.render()
    at = AppTest.from_function(script)
    at.session_state["_reason"] = reason_result
    return at.run()


def test_reasoned_view_shows_two_labelled_buckets():
    reason = {
        "target": "x", "refused": False, "message": "m", "reasoning_error": None, "relevance_error": None,
        "product_homologue": [_route("ENZ", producing=True)],
        "substrate_homologue": [dict(_route("SUBH", producing=False), classes=[])],
        "grid": [_grid_entry("G1")]}
    at = _seeded_app_reasoned(reason)
    assert not at.exception
    subs = " ".join(el.value for el in at.subheader)
    mds = " ".join(el.value for el in at.markdown)
    assert "Product homologue" in subs
    assert "Substrate homologue" in subs
    assert "Other candidates" in subs                        # grid still present
    assert "ENZ" in mds and "SUBH" in mds                    # each bucket's analogue section rendered
    captions = " ".join(el.value for el in at.caption)
    assert "documented reaction produces this analog" in captions  # Route-A framing, not analog->target


def test_ondemand_run_promotes_grid_candidate_into_bucket():
    # A done discovery_run:: job returns a survivor -> the candidate is promoted into bucket 1
    # and removed from the grid (even with no main reason job present).
    grid_entry = _grid_entry("PROMO", smiles="CCO")
    promo = dict(_route("PROMO", producing=True), analog_smiles="CCO")

    def script():
        import types
        import streamlit as st
        from katalistseek import ui_jobs
        tgt = "Oc1ccc(cc1)C1CC(=O)c2c(O)cc(O)cc2O1"
        st.session_state["dossier_raw"] = {"smiles": types.SimpleNamespace(value=tgt)}
        sid = ui_jobs.session_id()
        ui_jobs._JOBS[(sid, "discovery_fetch")] = {
            "status": "done", "target": tgt,
            "result": {"routes": [], "substrate_only": [], "grid": [st.session_state["_grid"]],
                       "refused": False, "message": "m"},
            "progress": {"done": 1, "total": 1}, "error": None}
        ui_jobs._JOBS[(sid, "discovery_run::CCO")] = {
            "status": "done", "target": "CCO",
            "result": {"product_homologue": [st.session_state["_promo"]], "substrate_homologue": [],
                       "grid": []},
            "progress": {"done": 2, "total": 2}, "error": None}
        from katalistseek.views import discovery
        discovery.render()
    at = AppTest.from_function(script)
    at.session_state["_grid"] = grid_entry
    at.session_state["_promo"] = promo
    at = at.run()
    assert not at.exception
    subs = " ".join(el.value for el in at.subheader)
    mds = " ".join(el.value for el in at.markdown)
    assert "Product homologue" in subs                  # bucket shown purely from an on-demand promotion
    assert "PROMO" in mds                                # promoted analogue section present
    assert "Other candidates" not in subs                # promoted -> removed from the grid (grid now empty)


def test_second_opinion_result_renders_when_job_done():
    # A completed cloud second-opinion job for a class renders its verdict + reasoning (advisory).
    def script():
        import types
        import streamlit as st
        from katalistseek import ui_jobs
        st.session_state["dossier_raw"] = {"smiles": types.SimpleNamespace(value="Oc1ccc(cc1)C1CC(=O)c2c(O)cc(O)cc2O1")}
        sid = ui_jobs.session_id()
        ui_jobs._JOBS[(sid, "discovery_fetch")] = {
            "status": "done", "target": "T", "result": st.session_state["_fetch"],
            "progress": {"done": 1, "total": 1}, "error": None}
        ui_jobs._JOBS[(sid, "second_opinion::5.5.1.6::c1ccccc1")] = {
            "status": "done", "target": "x", "progress": {"done": 1, "total": 1}, "error": None,
            "result": {"ok": True, "model": "claude-x", "compatible": "compatible",
                       "rationale": "cloud says fine", "reasoning": "the OMe is distal to the reaction site"}}
        from katalistseek.views import discovery
        discovery.render()
    at = AppTest.from_function(script)
    at.session_state["_fetch"] = {"routes": [_route("secondop")], "substrate_only": [], "grid": [],
                                  "refused": False, "message": "1 auto route"}
    at.run()
    assert not at.exception
    text = " ".join(el.value for el in at.markdown)
    captions = " ".join(el.value for el in at.caption)
    assert "cloud second opinion (claude-x)" in text
    assert "cloud says fine" in text
    assert "the OMe is distal to the reaction site" in captions


def test_pending_route_shows_grounded_reaction_and_enzymes_instantly():
    # Before reasoning completes (no classes yet), the card must show the grounded Rhea reaction +
    # EC + enzyme names from the fetch candidates — not wait for the LLM.
    route = _route("pendingmol")
    del route["classes"]    # fetch-only route: reasoning has not run, so no classes key yet
    route["candidates"] = [
        {"accession": {"value": "P41088", "label": "grounded"}, "protein_name": "Chalcone isomerase",
         "ec": {"value": "5.5.1.6", "label": "grounded"}, "reaction_ec": {"value": "5.5.1.6", "label": "grounded"},
         "reaction_equation": "a chalcone = a flavanone", "reviewed": True, "rhea_id": "RHEA:9"}]
    at = _seeded_app({"routes": [route], "substrate_only": [], "grid": [],
                      "refused": False, "message": "1 auto route"})
    assert not at.exception
    text = " ".join(el.value for el in at.markdown)
    captions = " ".join(el.value for el in at.caption)
    assert "Chalcone isomerase" in text                     # grounded enzyme name, instant
    assert "rhea-db.org/rhea?query=ec:5.5.1.6" in text       # EC linked, grounded
    assert "a chalcone = a flavanone" in captions            # grounded reaction equation
    assert "reasoning about substrate fit" in captions       # background-LLM spinner caption


def test_pending_route_shows_deterministic_gate_verdict_instantly():
    # The free deterministic gate verdict (computed at fetch) must show in the pending card —
    # NOT wait for the slow LLM reason job.
    route = _route("gatemol")
    del route["classes"]    # pending: reasoning not run
    route["gate"] = [{"ec": "1.14.14.81", "protein_name": "Flavonoid 3',5'-hydroxylase",
                      "reaction_equation": "(2S)-naringenin + O2 = (S)-eriodictyol",
                      "signal_verdict": "incompatible",
                      "signals": {"reaction_centre_overlap": True, "delta_direction_peak": True},
                      "note": "reaction-incompatible (deterministic): size-direction conflict"}]
    at = _seeded_app({"routes": [route], "substrate_only": [], "grid": [],
                      "refused": False, "message": "1 auto route"})
    assert not at.exception
    text = " ".join(el.value for el in at.markdown)
    captions = " ".join(el.value for el in at.caption)
    assert "reaction-incompatible" in text                          # verdict shown INSTANTLY, pre-LLM
    assert "Flavonoid 3',5'-hydroxylase" in text                     # in the reaction expander (same layout)
    assert "size-direction conflict" in captions                    # note in the deterministic popover
    assert "reaction-centre overlap: True" in captions
    assert "(2S)-naringenin + O2 = (S)-eriodictyol" in captions     # grounded reaction popover


def test_positive_control_badge():
    assert positive_control_badge({"fits": True, "rationale": "x"})[0].startswith("native substrate fits")
    assert "not solid" in positive_control_badge({"fits": False, "rationale": "x"})[0]
    assert positive_control_badge(None)[0] == ""


def test_discovery_card_shows_measured_geometry_and_positive_control():
    # Measured fpocket geometry + the native-substrate positive control render INLINE on the
    # discovery card's reasoning band (moved here from the Pocket page, where they had no reaction/
    # enzyme/verdict context). End-to-end proof that _render_measured_pocket + the control badge fire.
    route = _route("naringenin")
    cls = route["classes"][0]
    cls["verdict"]["positive_control"] = {"fits": True, "rationale": "native fits"}
    cls["pocket"] = {"tier": "grounded", "residues": [],
                     "geometry": {"volume": 570.0, "hydrophobicity": 47.0, "polarity": 7.0,
                                  "polar_sasa": 50.0, "apolar_sasa": 105.0, "druggability": 0.77,
                                  "n_lining_residues": 15, "residue_overlap": 4,
                                  "geometry": {"value": "s", "label": "grounded",
                                               "provenance": {"source": "fpocket (computed)",
                                                              "record_id": "P41088",
                                                              "url": "https://alphafold.example/x"}}}}
    at = _seeded_app({"routes": [route], "substrate_only": [], "grid": [],
                      "refused": False, "message": "1 auto route"})
    assert not at.exception
    text = " ".join(el.value for el in at.markdown)
    assert "570" in text                                      # measured volume in the Pocket analysis popover
    assert "predicted to fit within the pocket" in text       # positive-control line rendered
