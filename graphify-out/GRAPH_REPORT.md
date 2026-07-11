# Graph Report - .  (2026-07-11)

## Corpus Check
- 86 files · ~0 words
- Verdict: corpus is large enough that graph structure adds value.

## Summary
- 1030 nodes · 2026 edges · 52 communities (51 shown, 1 thin omitted)
- Extraction: 100% EXTRACTED · 0% INFERRED · 0% AMBIGUOUS · INFERRED: 6 edges (avg confidence: 0.8)
- Token cost: 0 input · 0 output

## Community Hubs (Navigation)
- [[_COMMUNITY_Community 0|Community 0]]
- [[_COMMUNITY_Community 1|Community 1]]
- [[_COMMUNITY_Community 2|Community 2]]
- [[_COMMUNITY_Community 3|Community 3]]
- [[_COMMUNITY_Community 4|Community 4]]
- [[_COMMUNITY_Community 5|Community 5]]
- [[_COMMUNITY_Community 6|Community 6]]
- [[_COMMUNITY_Community 7|Community 7]]
- [[_COMMUNITY_Community 8|Community 8]]
- [[_COMMUNITY_Community 9|Community 9]]
- [[_COMMUNITY_Community 10|Community 10]]
- [[_COMMUNITY_Community 11|Community 11]]
- [[_COMMUNITY_Community 12|Community 12]]
- [[_COMMUNITY_Community 13|Community 13]]
- [[_COMMUNITY_Community 14|Community 14]]
- [[_COMMUNITY_Community 15|Community 15]]
- [[_COMMUNITY_Community 16|Community 16]]
- [[_COMMUNITY_Community 17|Community 17]]
- [[_COMMUNITY_Community 18|Community 18]]
- [[_COMMUNITY_Community 19|Community 19]]
- [[_COMMUNITY_Community 20|Community 20]]
- [[_COMMUNITY_Community 21|Community 21]]
- [[_COMMUNITY_Community 22|Community 22]]
- [[_COMMUNITY_Community 23|Community 23]]
- [[_COMMUNITY_Community 24|Community 24]]
- [[_COMMUNITY_Community 25|Community 25]]
- [[_COMMUNITY_Community 26|Community 26]]
- [[_COMMUNITY_Community 27|Community 27]]
- [[_COMMUNITY_Community 28|Community 28]]
- [[_COMMUNITY_Community 29|Community 29]]
- [[_COMMUNITY_Community 30|Community 30]]
- [[_COMMUNITY_Community 31|Community 31]]
- [[_COMMUNITY_Community 32|Community 32]]
- [[_COMMUNITY_Community 33|Community 33]]
- [[_COMMUNITY_Community 34|Community 34]]
- [[_COMMUNITY_Community 35|Community 35]]
- [[_COMMUNITY_Community 36|Community 36]]
- [[_COMMUNITY_Community 37|Community 37]]
- [[_COMMUNITY_Community 38|Community 38]]
- [[_COMMUNITY_Community 39|Community 39]]
- [[_COMMUNITY_Community 40|Community 40]]
- [[_COMMUNITY_Community 41|Community 41]]
- [[_COMMUNITY_Community 44|Community 44]]
- [[_COMMUNITY_Community 45|Community 45]]
- [[_COMMUNITY_Community 46|Community 46]]

## God Nodes (most connected - your core abstractions)
1. `Claim` - 78 edges
2. `Provenance` - 72 edges
3. `now_iso()` - 33 edges
4. `run_mode1()` - 24 edges
5. `resolve_pocket()` - 22 edges
6. `_reason_one_survivor()` - 16 edges
7. `_route()` - 16 edges
8. `Pocket` - 15 edges
9. `_seeded_app()` - 15 edges
10. `similar_molecules()` - 14 edges

## Surprising Connections (you probably didn't know these)
- `test_pocket_to_dict_none_structure()` --calls--> `Pocket`  [EXTRACTED]
  tests/test_pocket.py → katalistseek/core/pocket.py
- `test_now_iso_is_nonempty_string()` --calls--> `now_iso()`  [EXTRACTED]
  tests/test_provenance.py → katalistseek/provenance.py
- `test_grounded_claim_requires_provenance()` --calls--> `Claim`  [EXTRACTED]
  tests/test_provenance.py → katalistseek/provenance.py
- `test_inferred_and_unknown_allow_no_provenance()` --calls--> `Claim`  [EXTRACTED]
  tests/test_provenance.py → katalistseek/provenance.py
- `test_inferred_claim_to_dict_null_provenance()` --calls--> `Claim`  [EXTRACTED]
  tests/test_serialize.py → katalistseek/provenance.py

## Import Cycles
- None detected.

## Communities (52 total, 1 thin omitted)

### Community 0 - "Community 0"
Cohesion: 0.05
Nodes (62): rank_route_reactions(), Tier each route's producing reactions via the existing rank_candidates (reused, _analog(), _cand2(), _CompatLLM, _delta(), _entry(), _fake_resolver() (+54 more)

### Community 1 - "Community 1"
Cohesion: 0.06
Nodes (50): build_client(), Cassette, CassetteMiss, _key(), Record/replay httpx transport for the discovery pipeline's DB fetches. The casse, No recorded response for a request during replay., Return (httpx.Client, Cassette). mode='record' delegates misses to the network a, _RecordTransport (+42 more)

### Community 2 - "Community 2"
Cohesion: 0.06
Nodes (51): chebi_variants(), _direction(), _enzymes_for_rhea(), query_rhea(), Rhea client: molecule (SMILES) -> curated reactions that produce/consume it -> E, Given resolved ChEBI ids (a molecule's connectivity forms), return     {molecule, All ChEBI ids sharing this molecule's InChIKey connectivity (neutral + charged, The EC number the Rhea reaction is annotated with (reaction-level), grounded to (+43 more)

### Community 3 - "Community 3"
Cohesion: 0.07
Nodes (47): name_to_smiles(), PubChem client: resolve a chemical name to a grounded SMILES Claim., _acc_value(), Mode 1: 'How do I make [target]?' -> grounded candidate enzymes that produce it., Pick the accession to BLAST from a Mode-1 result: a reviewed candidate     beari, run_mode1(), seed_from_mode1(), Client (+39 more)

### Community 4 - "Community 4"
Cohesion: 0.06
Nodes (48): Claim, fetch_prediction(), fetch_structure(), AlphaFold model metadata for one UniProt accession.      Success -> {structure:, Download the model CIF text for one AlphaFold entry., _plddt_by_position(), Construct one PocketResidue from position, role, and grounded provenance claim., Default homology-template heuristic: the best annotated same-EC candidate     (m (+40 more)

### Community 5 - "Community 5"
Cohesion: 0.06
Nodes (41): FpocketCavity, parse_info(), Thin fpocket wrapper: an AlphaFold CIF -> measured cavity descriptors.  fpocket, fpocket info.txt -> [ {normalized_key: float}, ... ] one dict per pocket., Real runner: write the structure to a temp dir, run fpocket, return (info_text,, {pocket_index: {residue positions}} from each pocket*_atm.pdb (col 23-26)., _read_lining_positions(), run_fpocket() (+33 more)

### Community 6 - "Community 6"
Cohesion: 0.07
Nodes (45): _atoms_outside_mcs(), delta_direction_peak(), delta_highlight_atoms(), _heavy(), _mcs_query(), _mol(), net_atom_change(), oligomer_verdict() (+37 more)

### Community 7 - "Community 7"
Cohesion: 0.10
Nodes (39): blast_status(), fetch_homologues(), find_homologues(), merge_homologues(), _parse_blast_json(), EBI BLASTp homologue expansion. Submit a seed sequence to the EBI Job Dispatcher, Union of two search phases, deduped by accession. `primary` (Swiss-Prot,     rev, Pure: EBI ncbiblast JSON -> provenance-wrapped homologue candidates.     Accessi (+31 more)

### Community 8 - "Community 8"
Cohesion: 0.13
Nodes (23): Molecule, _Cas, _Client, CLI wiring tests: lock the bootstrap-vs-regression cassette modes. --generate mu, test_cmd_generate_tops_up_in_record_mode_and_saves(), test_cmd_scorecard_isolates_per_molecule_errors(), test_cmd_scorecard_uses_replay_or_fetch_and_saves(), _entry() (+15 more)

### Community 9 - "Community 9"
Cohesion: 0.12
Nodes (25): chebi_smiles(), _iri(), ChEBI client: resolve a ChEBI id to ChEBI's own SMILES (via OLS4). For drawing s, Client, _clean(), _htmlequation(), parse_participants(), Client (+17 more)

### Community 10 - "Community 10"
Cohesion: 0.14
Nodes (24): _compat_for_class(), gate_route(), _match_for_class(), _pocket_geometry_summary(), _pocket_residue_summary(), _positive_control_one(), _positive_control_prompt(), Novel-molecule discovery: when a target isn't grounded in Rhea, bridge to the cl (+16 more)

### Community 11 - "Community 11"
Cohesion: 0.19
Nodes (23): _grid_entry(), Run the discovery view headlessly with a seeded fetch job + target., Run the discovery view with a completed fetch AND reason job seeded., _route(), _seeded_app(), _seeded_app_reasoned(), test_demoted_class_shows_name_and_links_too(), test_demoted_class_surfaces_llm_disagreement() (+15 more)

### Community 12 - "Community 12"
Cohesion: 0.12
Nodes (22): draw_molecule(), draw_reaction(), grounded_badge_text(), grounding_badge(), headline_verdict(), natural_signal_badge(), pocket_tier_badge(), Pure render helpers for the Streamlit UI. No Streamlit import here -- these are (+14 more)

### Community 13 - "Community 13"
Cohesion: 0.12
Nodes (22): _note(), PocketResidue, Human-readable provenance summary. Flags low-confidence (pLDDT<70) residues., Provenance, A handle to the exact record that produced a fact., _fake_substrate(), test_classify_and_reason_emits_after_relevance_before_slow_reasoning(), test_classify_and_reason_flags_substrate_homologue() (+14 more)

### Community 14 - "Community 14"
Cohesion: 0.13
Nodes (17): _badge_legend(), _one_rule_callout(), page_help_expander(), _pages_guide(), Streamlit-aware renderers for onboarding copy. Pulls pure data from katalistseek, The full 'Start here' body, top to bottom. This page hides the shared target/Run, A collapsed 'How to read this page' expander for one working page. No-op-safe: a, render_landing() (+9 more)

### Community 15 - "Community 15"
Cohesion: 0.11
Nodes (15): _client(), AnthropicLLM.respond raises RuntimeError when stop_reason == 'max_tokens'., AnthropicLLM.respond passes the given max_tokens (or self.max_tokens) to create., tool_choice=<name> forces the structured call so the model cannot emit a runaway, OllamaLLM.respond request body must include think=False by default., OllamaLLM.respond passes max_tokens as options.num_predict when provided., OllamaLLM.respond always caps num_ctx; num_predict only when max_tokens is passe, test_anthropic_forces_tool_choice_when_given() (+7 more)

### Community 16 - "Community 16"
Cohesion: 0.15
Nodes (18): _parse_chebi_smiles(), Parse `rhea-chebi-smiles.tsv` text (tab-separated `CHEBI:<id>\\t<SMILES>`, no, _built_index(), _fake_downloads(), Download the REAL Rhea bulk file and prove the index resolves naringenin as a, Route the bulk-tsv and release-properties URLs to canned responses., test_build_index_fails_loud_on_download_error(), test_build_index_stores_chebi_smiles_reverse_map() (+10 more)

### Community 17 - "Community 17"
Cohesion: 0.13
Nodes (15): One-class-at-a-time reaction-outcome check (its own prompt/tool, distinct from R, reaction_compatibility(), AnthropicLLM, make_llm(), _messages_to_ollama(), _normalize_ollama(), OllamaLLM, Swappable reasoning backend, ported in shape from EnzymeCopilot/enzymecopilot/ba (+7 more)

### Community 18 - "Community 18"
Cohesion: 0.12
Nodes (10): _grounded_pocket(), _LLM, test_geometry_resolved_for_survivor_before_fit(), _Handle, Verify discover_routes failure (early exception) is caught and stored with reaso, test_analogue_reason_worker_fills_transformations(), test_blast_worker_merges_hits(), test_discovery_reason_worker_catches_discover_routes_failure() (+2 more)

### Community 19 - "Community 19"
Cohesion: 0.15
Nodes (19): analogue_transformations(), AnalogueTransformation, classify_analogues(), _classify_batch_results(), fetch_analogues(), _prompt(), Analogue-transformation orchestrator: COCONUT similar NPs -> RDKit deltas -> ONE, Call the model for one batch, retrying on an empty / no-tool-call / all-malforme (+11 more)

### Community 20 - "Community 20"
Cohesion: 0.14
Nodes (18): analog->target heavy-atom change: atoms the target gains (target_only) as +N SYM, size_delta_label(), test_size_delta_label_gains_and_losses(), _bucket(), _claim_val(), _collect_promotions(), _ec_link(), _grounded_preview() (+10 more)

### Community 21 - "Community 21"
Cohesion: 0.13
Nodes (12): _fake_similar(), _FakeLLM, _FlakyLLM, Returns an empty (no tool_use) response `empties` times, then a valid tool call, A tool call whose results mix garbage (a bare string) with a valid dict must ski, test_analogue_transformations_still_composes(), test_classify_analogues_yields_indexed_transformations(), test_classify_raises_after_exhausting_retries() (+4 more)

### Community 22 - "Community 22"
Cohesion: 0.14
Nodes (17): build_index(), load_index(), _parse_release(), Local Rhea/ChEBI index: replaces the per-analog UniChem SMILES->ChEBI bottleneck, Parse Rhea `rhea-release.properties` (`k=v` lines) -> {number, date}., Download the Rhea ChEBI-SMILES bulk file + release properties, build the     {co, Load the cached index JSON, or None if it hasn't been built yet., Instant local resolve: query SMILES -> connectivity block -> ChEBI ids that are (+9 more)

### Community 23 - "Community 23"
Cohesion: 0.17
Nodes (15): _prompt(), rank_candidates(), _rank_reactions(), Reaction-relevance reasoning (money-shot layer 1). Collapse grounded Mode-1 cand, Collapse candidates by rhea_id into indexed reactions. Pure — no LLM., One batched call, retrying on empty/no-tool-call/all-malformed. Returns     {ind, Reason per reaction, propagate the verdict to candidates, order by tier.     Fai, ReactionRelevance (+7 more)

### Community 24 - "Community 24"
Cohesion: 0.17
Nodes (11): Any, clear_job(), get_job(), JobHandle, jobs_by_prefix(), Background job registry for the Streamlit UI. A module-global dict (survives rer, All this session's jobs whose name starts with `prefix`, as {name: state-copy}., Forget one job for this session so it can be started fresh (e.g. a per-analog re (+3 more)

### Community 25 - "Community 25"
Cohesion: 0.17
Nodes (15): now_iso(), Current UTC time, ISO-8601. Stamped onto a Provenance at fetch time., Test reaction_ec fallback when ec is None, and grouping with no EC., _raw_cand(), test_group_candidates_by_ec_reaction_ec_fallback_and_no_ec(), test_group_candidates_by_ec_reviewed_representative(), _grounded_pocket(), test_convert_recurses_into_pocket_inside_a_structure() (+7 more)

### Community 26 - "Community 26"
Cohesion: 0.14
Nodes (14): positive_control_badge(), (text, color) for the native-substrate positive control; ('', '') when absent., (label, color) for a transfer-feasibility verdict; unknown degrades to neutral., transfer_feasibility_badge(), test_positive_control_badge(), test_transfer_feasibility_badge_covers_enums_and_unknown(), _band(), _class_card() (+6 more)

### Community 27 - "Community 27"
Cohesion: 0.24
Nodes (11): build_candidates(), Build Mode-1 candidates from producing-direction Rhea matches: direct     rhea-r, Claim, One surfaced fact + how we know it. grounded => provenance is mandatory., _acc(), _enz(), _prov(), test_build_candidates_records_ec_bridge_error() (+3 more)

### Community 28 - "Community 28"
Cohesion: 0.17
Nodes (13): draw_molecule_highlighted(), 2D structure with the given atom indices highlighted (the structural delta). Non, (label, color) for a relevance tier; unknown tiers degrade to a neutral badge., relevance_tier_badge(), test_relevance_tier_badge_covers_all_tiers_and_unknown(), _class_headline(), _class_visible(), _flow_card() (+5 more)

### Community 29 - "Community 29"
Cohesion: 0.24
Nodes (9): _c(), _FakeRankLLM, _naringenin_result(), test_rank_falls_back_to_raw_order_on_llm_failure_dropping_nothing(), test_rank_puts_biosynthesis_reaction_above_hydrolysis(), test_rank_raises_are_caught_after_exhausting_attempts(), test_rank_retries_past_empty_then_skips_missing_index(), test_reactions_from_result_collapses_by_rhea_id_with_indices() (+1 more)

### Community 30 - "Community 30"
Cohesion: 0.17
Nodes (12): Retrieve ONE analog's producing reactions from Rhea and build surrogate-enzyme, run_one_route(), TransferVerdict, discovery_to_dict(), Deep-convert a run_discovery result so the UI/job sees only plain dicts., discovery_fetch_worker(), discovery_reason_worker(), discovery_run_one_worker() (+4 more)

### Community 31 - "Community 31"
Cohesion: 0.27
Nodes (10): claim_link_md(), A serialized claim dict -> Markdown. [value](url) when grounded with a url,, test_claim_link_md(), _depiction(), Mode 1 view: grounded candidate dossier, grouped by producing reaction. Filters, Render one producing-reaction and its candidate cards. `relevance` is a serializ, A curated producing reaction with a grounded EC but NO UniProt enzyme sequence —, render() (+2 more)

### Community 32 - "Community 32"
Cohesion: 0.29
Nodes (8): _client(), _hit(), test_blast_status_returns_raw_status(), test_find_homologues_reports_terminal_error_status(), test_find_homologues_sync_stitches_submit_status_result(), test_merge_dedupes_by_accession_keeping_reviewed(), test_seq_from_accession_strips_fasta_header(), test_submit_blast_posts_form_and_returns_job_id()

### Community 33 - "Community 33"
Cohesion: 0.20
Nodes (10): _best_feasible_rank(), classify_analog_role(), classify_and_reason(), _demoted_note(), Deterministic role classifier (NO LLM, NO network). Decides whether an analogue, Stage 2 — resolve a representative pocket per class for SURVIVORS ONLY, resolve, Partition a route's candidates into relevant (on_pathway/peripheral) vs demoted, Deterministic role classification (NO triage LLM) of ALL auto analogs into two b (+2 more)

### Community 34 - "Community 34"
Cohesion: 0.36
Nodes (8): _fake_substrate(), _p(), Discovery eval (deterministic, third case of the honesty harness): a novel targe, _Router, _setup(), test_discovery_bridges_novel_target_to_cited_hypothesis(), test_discovery_demotes_incidental_reaction(), test_discovery_ungrounded_analog_goes_to_grid_not_refused()

### Community 35 - "Community 35"
Cohesion: 0.22
Nodes (3): _all_copy_strings(), Every human-facing string in guide.py, flattened, for the ONE-RULE guard., test_no_biological_identifier_in_copy()

### Community 36 - "Community 36"
Cohesion: 0.22
Nodes (6): AlphaFold DB client: predicted structure + model handle as grounded provenance., The provenance keystone. A grounded Claim cannot exist without a Provenance hand, ranked_to_dict(), Serialize a Mode-1 dossier (holding Claim/Provenance objects) into plain, JSON-a, Deep-convert a rank_candidates result so the UI/job sees only plain dicts., test_ranked_to_dict_leaves_no_claim_objects()

### Community 37 - "Community 37"
Cohesion: 0.25
Nodes (6): test_cli_rank_prints_tiers_biosynthesis_first(), _cand(), _CorrectLLM, Money-shot eval (deterministic half of the 2-case honesty harness): given the na, test_naringenin_isomerization_ranks_above_hydrolysis(), test_rank_worker_sets_serialized_result()

### Community 38 - "Community 38"
Cohesion: 0.39
Nodes (5): _fake_upstream(), test_error_response_not_recorded(), test_key_includes_post_body(), test_record_then_replay_roundtrip(), test_replay_or_fetch_serves_cached_and_fetches_on_miss()

### Community 39 - "Community 39"
Cohesion: 0.32
Nodes (6): _prov(), test_grounded_claim_requires_provenance(), test_grounded_claim_with_provenance_ok(), test_inferred_and_unknown_allow_no_provenance(), test_invalid_label_raises(), test_now_iso_is_nonempty_string()

### Community 40 - "Community 40"
Cohesion: 0.52
Nodes (6): _apply_positive_control(), Attach the control result; if the control FAILED (native substrate does not fit), test_control_fail_caps_confidence_to_low(), test_control_none_leaves_verdict_untouched(), test_control_pass_keeps_confidence(), _verdict()

### Community 41 - "Community 41"
Cohesion: 0.52
Nodes (6): _row(), test_deterministic_drift_flags_changed_cell(), test_deterministic_drift_none_when_matching(), test_llm_breadth_averages_over_runs(), test_llm_breadth_skips_unadjudicated_truth(), test_render_report_is_markdown()

### Community 44 - "Community 44"
Cohesion: 0.50
Nodes (3): page_by_key(), Onboarding copy as pure data — the single source of truth for the 'Start here' l, The PAGES entry whose 'key' == key. Raises KeyError if none — callers pass a kno

### Community 45 - "Community 45"
Cohesion: 0.50
Nodes (4): _ortholog_links(), A UniProt accession as a clickable link to its entry page (grounded identifier,, Comma-joined clickable UniProt links for each ortholog accession, capped to `cap, _uniprot_link()

## Knowledge Gaps
- **7 isolated node(s):** `Client`, `Client`, `Client`, `Client`, `Client` (+2 more)
  These have ≤1 connection - possible missing edges or undocumented components.
- **1 thin communities (<3 nodes) omitted from report** — run `graphify query` to explore isolated nodes.

## Suggested Questions
_Questions this graph is uniquely positioned to answer:_

- **Why does `Claim` connect `Community 27` to `Community 0`, `Community 2`, `Community 3`, `Community 4`, `Community 5`, `Community 7`, `Community 8`, `Community 10`, `Community 13`, `Community 18`, `Community 19`, `Community 21`, `Community 23`, `Community 25`, `Community 29`, `Community 30`, `Community 32`, `Community 34`, `Community 36`, `Community 37`, `Community 39`, `Community 40`?**
  _High betweenness centrality (0.187) - this node is a cross-community bridge._
- **Why does `Provenance` connect `Community 13` to `Community 0`, `Community 2`, `Community 3`, `Community 4`, `Community 5`, `Community 7`, `Community 8`, `Community 10`, `Community 18`, `Community 19`, `Community 21`, `Community 22`, `Community 25`, `Community 27`, `Community 29`, `Community 30`, `Community 32`, `Community 34`, `Community 36`, `Community 37`, `Community 39`?**
  _High betweenness centrality (0.150) - this node is a cross-community bridge._
- **Why does `run_mode1()` connect `Community 3` to `Community 2`, `Community 4`, `Community 7`, `Community 23`, `Community 27`?**
  _High betweenness centrality (0.065) - this node is a cross-community bridge._
- **What connects `Discovery benchmark corpus: cached DB cassettes + ground-truth scorecard. Consum`, `Benchmark CLI.   --record <mol>     record/refresh a molecule's DB cassette (LIV`, `Record/replay httpx transport for the discovery pipeline's DB fetches. The casse` to the rest of the system?**
  _211 weakly-connected nodes found - possible documentation gaps or missing edges._
- **Should `Community 0` be split into smaller, more focused modules?**
  _Cohesion score 0.05094905094905095 - nodes in this community are weakly interconnected._
- **Should `Community 1` be split into smaller, more focused modules?**
  _Cohesion score 0.056051587301587304 - nodes in this community are weakly interconnected._
- **Should `Community 2` be split into smaller, more focused modules?**
  _Cohesion score 0.06170598911070781 - nodes in this community are weakly interconnected._