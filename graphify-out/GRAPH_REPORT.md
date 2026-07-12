# Graph Report - .  (2026-07-12)

## Corpus Check
- 11 files · ~218,637 words
- Verdict: corpus is large enough that graph structure adds value.

## Summary
- 1027 nodes · 2040 edges · 51 communities (49 shown, 2 thin omitted)
- Extraction: 100% EXTRACTED · 0% INFERRED · 0% AMBIGUOUS · INFERRED: 9 edges (avg confidence: 0.7)
- Token cost: 35,000 input · 4,000 output

## Community Hubs (Navigation)
- [[_COMMUNITY_AlphaFold Pocket Resolution|AlphaFold Pocket Resolution]]
- [[_COMMUNITY_Benchmark Cassette Harness|Benchmark Cassette Harness]]
- [[_COMMUNITY_BLAST Homologue Expansion|BLAST Homologue Expansion]]
- [[_COMMUNITY_Reaction-Relevance Ranking|Reaction-Relevance Ranking]]
- [[_COMMUNITY_fpocket Pocket Geometry|fpocket Pocket Geometry]]
- [[_COMMUNITY_Analogue Transformation|Analogue Transformation]]
- [[_COMMUNITY_Provenance & Claims|Provenance & Claims]]
- [[_COMMUNITY_RDKit Structural Delta|RDKit Structural Delta]]
- [[_COMMUNITY_Rhea Reaction Client|Rhea Reaction Client]]
- [[_COMMUNITY_Mode-1 Orchestration|Mode-1 Orchestration]]
- [[_COMMUNITY_Discovery Route Resolution|Discovery Route Resolution]]
- [[_COMMUNITY_Discovery Engine|Discovery Engine]]
- [[_COMMUNITY_Benchmark CLI Tests|Benchmark CLI Tests]]
- [[_COMMUNITY_UniProt Enzyme Client|UniProt Enzyme Client]]
- [[_COMMUNITY_Discovery View Tests|Discovery View Tests]]
- [[_COMMUNITY_Delta Depiction & Buckets|Delta Depiction & Buckets]]
- [[_COMMUNITY_UI Render Helpers|UI Render Helpers]]
- [[_COMMUNITY_Discovery Eval Harness|Discovery Eval Harness]]
- [[_COMMUNITY_LLM Backends (AnthropicOllama)|LLM Backends (Anthropic/Ollama)]]
- [[_COMMUNITY_Rhea Bulk Index|Rhea Bulk Index]]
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
- [[_COMMUNITY_Community 41|Community 41]]
- [[_COMMUNITY_Community 43|Community 43]]
- [[_COMMUNITY_Community 44|Community 44]]
- [[_COMMUNITY_Community 45|Community 45]]

## God Nodes (most connected - your core abstractions)
1. `Claim` - 81 edges
2. `Provenance` - 75 edges
3. `now_iso()` - 35 edges
4. `run_mode1()` - 25 edges
5. `resolve_pocket()` - 22 edges
6. `_route()` - 18 edges
7. `_reason_one_survivor()` - 16 edges
8. `_analogue_section()` - 16 edges
9. `_seeded_app()` - 16 edges
10. `similar_molecules()` - 15 edges

## Surprising Connections (you probably didn't know these)
- `test_pocket_to_dict_none_structure()` --calls--> `Pocket`  [EXTRACTED]
  tests/test_pocket.py → katalistseek/core/pocket.py
- `test_now_iso_is_nonempty_string()` --calls--> `now_iso()`  [EXTRACTED]
  tests/test_provenance.py → katalistseek/provenance.py
- `_Handle` --uses--> `Provenance`  [INFERRED]
  tests/test_workers.py → katalistseek/provenance.py
- `test_grounded_claim_requires_provenance()` --calls--> `Claim`  [EXTRACTED]
  tests/test_provenance.py → katalistseek/provenance.py
- `test_inferred_and_unknown_allow_no_provenance()` --calls--> `Claim`  [EXTRACTED]
  tests/test_provenance.py → katalistseek/provenance.py

## Import Cycles
- None detected.

## Hyperedges (group relationships)
- **Mode 1 grounded core loop** — readme_pubchem, readme_coconut, readme_rhea, readme_uniprot, readme_blast, readme_alphafold [EXTRACTED 1.00]
- **Discovery novel-molecule flow** — readme_discovery, readme_analog_bridge, readme_two_stage_reasoning, readme_fit_discrimination [EXTRACTED 1.00]
- **Homologue ortholog-family analysis** — readme_family_coherence_gate, readme_conservation_popover, readme_per_ortholog_pocket_descriptors, readme_clustal_omega, readme_fpocket [EXTRACTED 1.00]

## Communities (51 total, 2 thin omitted)

### Community 0 - "AlphaFold Pocket Resolution"
Cohesion: 0.06
Nodes (54): Claim, fetch_prediction(), fetch_structure(), AlphaFold DB client: predicted structure + model handle as grounded provenance., AlphaFold model metadata for one UniProt accession.      Success -> {structure:, Download the model CIF text for one AlphaFold entry., _plddt_by_position(), Construct one PocketResidue from position, role, and grounded provenance claim. (+46 more)

### Community 1 - "Benchmark Cassette Harness"
Cohesion: 0.06
Nodes (40): build_client(), Cassette, CassetteMiss, _key(), Record/replay httpx transport for the discovery pipeline's DB fetches. The casse, No recorded response for a request during replay., Return (httpx.Client, Cassette). mode='record' delegates misses to the network a, _RecordTransport (+32 more)

### Community 2 - "BLAST Homologue Expansion"
Cohesion: 0.07
Nodes (48): blast_status(), fetch_homologues(), find_homologues(), merge_homologues(), _parse_blast_json(), EBI BLASTp homologue expansion. Submit a seed sequence to the EBI Job Dispatcher, Union of two search phases, deduped by accession. `primary` (Swiss-Prot,     rev, Pure: EBI ncbiblast JSON -> provenance-wrapped homologue candidates.     Accessi (+40 more)

### Community 3 - "Reaction-Relevance Ranking"
Cohesion: 0.06
Nodes (34): _prompt(), rank_candidates(), _rank_reactions(), Reaction-relevance reasoning (money-shot layer 1). Collapse grounded Mode-1 cand, Collapse candidates by rhea_id into indexed reactions. Pure — no LLM., One batched call, retrying on empty/no-tool-call/all-malformed. Returns     {ind, Reason per reaction, propagate the verdict to candidates, order by tier.     Fai, ReactionRelevance (+26 more)

### Community 4 - "fpocket Pocket Geometry"
Cohesion: 0.07
Nodes (40): FpocketCavity, parse_info(), Thin fpocket wrapper: an AlphaFold CIF -> measured cavity descriptors.  fpocket, fpocket info.txt -> [ {normalized_key: float}, ... ] one dict per pocket., Real runner: write the structure to a temp dir, run fpocket, return (info_text,, {pocket_index: {residue positions}} from each pocket*_atm.pdb (col 23-26)., _read_lining_positions(), run_fpocket() (+32 more)

### Community 5 - "Analogue Transformation"
Cohesion: 0.07
Nodes (41): chebi_smiles(), _iri(), ChEBI client: resolve a ChEBI id to ChEBI's own SMILES (via OLS4). For drawing s, analogue_transformations(), AnalogueTransformation, classify_analogues(), _classify_batch_results(), fetch_analogues() (+33 more)

### Community 6 - "Provenance & Claims"
Cohesion: 0.10
Nodes (40): _note(), PocketResidue, Human-readable provenance summary. Flags low-confidence (pLDDT<70) residues., Claim, now_iso(), Provenance, Current UTC time, ISO-8601. Stamped onto a Provenance at fetch time., A handle to the exact record that produced a fact. (+32 more)

### Community 7 - "RDKit Structural Delta"
Cohesion: 0.08
Nodes (40): _atoms_outside_mcs(), delta_direction_peak(), delta_highlight_atoms(), _heavy(), _mcs_query(), _mol(), oligomer_verdict(), Pure RDKit structural delta between two molecules (target vs analogue). Grounds (+32 more)

### Community 8 - "Rhea Reaction Client"
Cohesion: 0.09
Nodes (34): chebi_variants(), _direction(), _enzymes_for_rhea(), query_rhea(), Rhea client: molecule (SMILES) -> curated reactions that produce/consume it -> E, Given resolved ChEBI ids (a molecule's connectivity forms), return     {molecule, All ChEBI ids sharing this molecule's InChIKey connectivity (neutral + charged, The EC number the Rhea reaction is annotated with (reaction-level), grounded to (+26 more)

### Community 9 - "Mode-1 Orchestration"
Cohesion: 0.11
Nodes (33): run_mode1(), Client, dossier_to_dict(), Deep-convert a run_mode1 result so no Claim/Provenance objects remain., _client(), _dedup_handler(), _ec_bridge_error_handler(), _make_handler() (+25 more)

### Community 10 - "Discovery Route Resolution"
Cohesion: 0.11
Nodes (26): _analog(), _delta(), _grounded(), _index_with_smiles(), _producing_route(), What run_one_route returns for a grounded analog (stubbed in discover_routes tes, _route_out(), test_discover_routes_auto_caps_at_top_n() (+18 more)

### Community 11 - "Discovery Engine"
Cohesion: 0.10
Nodes (32): _compat_for_class(), _demoted_note(), gate_route(), _match_for_class(), _pocket_geometry_summary(), _pocket_residue_summary(), _positive_control_one(), _positive_control_prompt() (+24 more)

### Community 12 - "Benchmark CLI Tests"
Cohesion: 0.13
Nodes (23): Molecule, _Cas, _Client, CLI wiring tests: lock the bootstrap-vs-regression cassette modes. --generate mu, test_cmd_generate_tops_up_in_record_mode_and_saves(), test_cmd_scorecard_isolates_per_molecule_errors(), test_cmd_scorecard_uses_replay_or_fetch_and_saves(), _entry() (+15 more)

### Community 13 - "UniProt Enzyme Client"
Cohesion: 0.12
Nodes (24): binding_residues(), enzymes_by_ec(), _parse_enzymes(), UniProt client: enzyme records as grounded Claims., Reviewed UniProt enzymes annotated with this EC number.     Returns [] on empty, Annotated binding/active-site residues for one accession, as grounded Claims., _acc_value(), Mode 1: 'How do I make [target]?' -> grounded candidate enzymes that produce it. (+16 more)

### Community 14 - "Discovery View Tests"
Cohesion: 0.17
Nodes (26): _grid_entry(), Run the discovery view headlessly with a seeded fetch job + target., Run the discovery view with a completed fetch AND reason job seeded., _route(), _seeded_app(), _seeded_app_reasoned(), test_bucket_caps_analogue_sections_with_show_more(), test_cloud_primary_read_labels_as_cloud_model_no_cloud_nudge() (+18 more)

### Community 15 - "Delta Depiction & Buckets"
Cohesion: 0.12
Nodes (24): draw_molecule_highlighted(), 2D structure with the given atom indices highlighted (the structural delta). Non, analog->target heavy-atom change: atoms the target gains (target_only) as +N SYM, size_delta_label(), test_size_delta_label_gains_and_losses(), _analogue_section(), _bucket(), _class_headline() (+16 more)

### Community 16 - "UI Render Helpers"
Cohesion: 0.12
Nodes (22): draw_molecule(), draw_reaction(), grounded_badge_text(), grounding_badge(), headline_verdict(), natural_signal_badge(), pocket_tier_badge(), Pure render helpers for the Streamlit UI. No Streamlit import here -- these are (+14 more)

### Community 17 - "Discovery Eval Harness"
Cohesion: 0.14
Nodes (17): _fake_substrate(), _p(), Discovery eval (deterministic, third case of the honesty harness): a novel targe, _Router, _setup(), test_discovery_bridges_novel_target_to_cited_hypothesis(), test_discovery_demotes_incidental_reaction(), test_discovery_ungrounded_analog_goes_to_grid_not_refused() (+9 more)

### Community 18 - "LLM Backends (Anthropic/Ollama)"
Cohesion: 0.11
Nodes (15): _client(), AnthropicLLM.respond raises RuntimeError when stop_reason == 'max_tokens'., AnthropicLLM.respond passes the given max_tokens (or self.max_tokens) to create., tool_choice=<name> forces the structured call so the model cannot emit a runaway, OllamaLLM.respond request body must include think=False by default., OllamaLLM.respond passes max_tokens as options.num_predict when provided., OllamaLLM.respond always caps num_ctx; num_predict only when max_tokens is passe, test_anthropic_forces_tool_choice_when_given() (+7 more)

### Community 19 - "Rhea Bulk Index"
Cohesion: 0.15
Nodes (18): _parse_chebi_smiles(), Parse `rhea-chebi-smiles.tsv` text (tab-separated `CHEBI:<id>\\t<SMILES>`, no, _built_index(), _fake_downloads(), Download the REAL Rhea bulk file and prove the index resolves naringenin as a, Route the bulk-tsv and release-properties URLs to canned responses., test_build_index_fails_loud_on_download_error(), test_build_index_stores_chebi_smiles_reverse_map() (+10 more)

### Community 20 - "Community 20"
Cohesion: 0.13
Nodes (12): _fake_similar(), _FakeLLM, _FlakyLLM, Returns an empty (no tool_use) response `empties` times, then a valid tool call, A tool call whose results mix garbage (a bare string) with a valid dict must ski, test_analogue_transformations_still_composes(), test_classify_analogues_yields_indexed_transformations(), test_classify_raises_after_exhausting_retries() (+4 more)

### Community 21 - "Community 21"
Cohesion: 0.15
Nodes (16): _fake_resolver(), _FakePocket, _route(), _survivor_with_candidates(), test_transfer_attaches_reaction_compat_signals_to_class(), test_transfer_caps_confidence_low_when_no_pocket(), test_transfer_compat_resolver_receives_substrate_analog_target(), test_transfer_compatible_class_proceeds_to_pocket_reasoning() (+8 more)

### Community 22 - "Community 22"
Cohesion: 0.16
Nodes (17): _best_transfer(), _bucket(), deterministic_cells(), _entry_id(), llm_cells(), Drive the discovery pipeline over the pinned analogues → actual rows. Determinis, Deterministic pre-Route-B bucket (see plan Global Constraints)., The top (first) class's reaction_compat verdict — compatible/incompatible/uncert (+9 more)

### Community 23 - "Community 23"
Cohesion: 0.13
Nodes (17): build_index(), load_index(), _parse_release(), Local Rhea/ChEBI index: replaces the per-analog UniChem SMILES->ChEBI bottleneck, Parse Rhea `rhea-release.properties` (`k=v` lines) -> {number, date}., Download the Rhea ChEBI-SMILES bulk file + release properties, build the     {co, Load the cached index JSON, or None if it hasn't been built yet., Instant local resolve: query SMILES -> connectivity block -> ChEBI ids that are (+9 more)

### Community 24 - "Community 24"
Cohesion: 0.16
Nodes (14): _badge_legend(), _one_rule_callout(), page_help_expander(), _pages_guide(), Streamlit-aware renderers for onboarding copy. Pulls pure data from katalistseek, The full 'Start here' body, top to bottom. This page hides the shared target/Run, A collapsed 'How to read this page' expander for one working page. No-op-safe: a, render_landing() (+6 more)

### Community 25 - "Community 25"
Cohesion: 0.17
Nodes (11): Any, clear_job(), get_job(), JobHandle, jobs_by_prefix(), Background job registry for the Streamlit UI. A module-global dict (survives rer, All this session's jobs whose name starts with `prefix`, as {name: state-copy}., Forget one job for this session so it can be started fresh (e.g. a per-analog re (+3 more)

### Community 26 - "Community 26"
Cohesion: 0.15
Nodes (12): rank_route_reactions(), Tier each route's producing reactions via the existing rank_candidates (reused, _cand2(), _RelevanceLLM, _route2(), test_match_for_class_maps_rep_to_producing_reaction(), test_match_for_class_none_when_rep_absent(), test_rank_route_reactions_attaches_tiers_by_rhea_id() (+4 more)

### Community 27 - "Community 27"
Cohesion: 0.20
Nodes (13): claim_link_md(), A serialized claim dict -> Markdown. [value](url) when grounded with a url,, (label, color) for a relevance tier; unknown tiers degrade to a neutral badge., relevance_tier_badge(), test_claim_link_md(), test_relevance_tier_badge_covers_all_tiers_and_unknown(), _depiction(), Mode 1 view: grounded candidate dossier, grouped by producing reaction. Filters (+5 more)

### Community 28 - "Community 28"
Cohesion: 0.35
Nodes (10): branches_from_rank(), Derive per-reaction BLAST branches from a ranked Mode-1 result. Pure — no I/O. O, [{rhea_id, ec, seed_accession, protein_name, tier}] in the ranked result's order, _mem(), _rxn(), test_all_tiers_includes_incidental_and_unclear(), test_empty_input(), test_keeps_tier1_and_tier2_and_orders_them() (+2 more)

### Community 29 - "Community 29"
Cohesion: 0.18
Nodes (11): positive_control_badge(), (text, color) for the native-substrate positive control; ('', '') when absent., (label, color) for a transfer-feasibility verdict; unknown degrades to neutral., transfer_feasibility_badge(), test_transfer_feasibility_badge_covers_enums_and_unknown(), Measured fpocket descriptors for a reasoned class; renders NOTHING when geometry, The body of ONE reaction's expander: a compact grounded-identity line, then the, Advisory, on-demand cloud second opinion for one class — never touches the gate (+3 more)

### Community 30 - "Community 30"
Cohesion: 0.29
Nodes (8): _client(), _hit(), test_blast_status_returns_raw_status(), test_find_homologues_reports_terminal_error_status(), test_find_homologues_sync_stitches_submit_status_result(), test_merge_dedupes_by_accession_keeping_reviewed(), test_seq_from_accession_strips_fasta_header(), test_submit_blast_posts_form_and_returns_job_id()

### Community 31 - "Community 31"
Cohesion: 0.22
Nodes (3): _all_copy_strings(), Every human-facing string in guide.py, flattened, for the ONE-RULE guard., test_no_biological_identifier_in_copy()

### Community 32 - "Community 32"
Cohesion: 0.22
Nodes (10): _band_label(), _claim_val(), _ec_link(), _gate_expander(), _grounded_preview(), Colored, icon-led label for a band's popover button., Pending reaction: ONE expander mirroring the reasoned layout — the GROUNDED and, Pending state: render each grounded reaction as its own expander (same layout as (+2 more)

### Community 33 - "Community 33"
Cohesion: 0.28
Nodes (9): build_candidates(), Build Mode-1 candidates from producing-direction Rhea matches: direct     rhea-r, _acc(), _enz(), _prov(), test_build_candidates_records_ec_bridge_error(), test_build_candidates_rhea_reaction_and_ec_bridge(), test_gate_route_computes_deterministic_verdict_per_ec() (+1 more)

### Community 34 - "Community 34"
Cohesion: 0.39
Nodes (5): _fake_upstream(), test_error_response_not_recorded(), test_key_includes_post_body(), test_record_then_replay_roundtrip(), test_replay_or_fetch_serves_cached_and_fetches_on_miss()

### Community 35 - "Community 35"
Cohesion: 0.32
Nodes (6): _prov(), test_grounded_claim_requires_provenance(), test_grounded_claim_with_provenance_ok(), test_inferred_and_unknown_allow_no_provenance(), test_invalid_label_raises(), test_now_iso_is_nonempty_string()

### Community 36 - "Community 36"
Cohesion: 0.52
Nodes (6): _apply_positive_control(), Attach the control result; if the control FAILED (native substrate does not fit), test_control_fail_caps_confidence_to_low(), test_control_none_leaves_verdict_untouched(), test_control_pass_keeps_confidence(), _verdict()

### Community 37 - "Community 37"
Cohesion: 0.29
Nodes (7): _best_feasible_rank(), classify_analog_role(), classify_and_reason(), Deterministic role classifier (NO LLM, NO network). Decides whether an analogue, Deterministic role classification (NO triage LLM) of ALL auto analogs into two b, Compose FETCH -> deterministic role routing -> substrate-space transfer (Route A, run_discovery()

### Community 38 - "Community 38"
Cohesion: 0.29
Nodes (7): One-class-at-a-time reaction-outcome check (its own prompt/tool, distinct from R, reaction_compatibility(), net_atom_change(), Honest net atom-count change (by element) going from one molecule to another — N, test_net_atom_change_reports_rearrangement_for_isomerisation(), test_net_atom_change_reports_removed_oxygen(), test_net_atom_change_unparseable_is_safe_not_raise()

### Community 39 - "Community 39"
Cohesion: 0.52
Nodes (6): _row(), test_deterministic_drift_flags_changed_cell(), test_deterministic_drift_none_when_matching(), test_llm_breadth_averages_over_runs(), test_llm_breadth_skips_unadjudicated_truth(), test_render_report_is_markdown()

### Community 41 - "Community 41"
Cohesion: 0.47
Nodes (6): _entry(), _matches(), test_run_one_route_live_fallback_when_ids_none(), test_run_one_route_none_when_ungroundable(), test_run_one_route_substrate_only_when_only_consumed(), test_run_one_route_uses_local_ids_without_unichem()

### Community 43 - "Community 43"
Cohesion: 0.50
Nodes (3): page_by_key(), Onboarding copy as pure data — the single source of truth for the 'Start here' l, The PAGES entry whose 'key' == key. Raises KeyError if none — callers pass a kno

## Knowledge Gaps
- **7 isolated node(s):** `Client`, `Client`, `Client`, `Client`, `Client` (+2 more)
  These have ≤1 connection - possible missing edges or undocumented components.
- **2 thin communities (<3 nodes) omitted from report** — run `graphify query` to explore isolated nodes.

## Suggested Questions
_Questions this graph is uniquely positioned to answer:_

- **Why does `Claim` connect `Provenance & Claims` to `AlphaFold Pocket Resolution`, `BLAST Homologue Expansion`, `Reaction-Relevance Ranking`, `fpocket Pocket Geometry`, `Analogue Transformation`, `Rhea Reaction Client`, `Discovery Route Resolution`, `Discovery Engine`, `Benchmark CLI Tests`, `UniProt Enzyme Client`, `Discovery Eval Harness`, `Community 20`, `Community 21`, `Community 26`, `Community 30`, `Community 33`, `Community 35`, `Community 36`, `Community 41`?**
  _High betweenness centrality (0.187) - this node is a cross-community bridge._
- **Why does `Provenance` connect `Provenance & Claims` to `AlphaFold Pocket Resolution`, `BLAST Homologue Expansion`, `Reaction-Relevance Ranking`, `fpocket Pocket Geometry`, `Analogue Transformation`, `Rhea Reaction Client`, `Discovery Route Resolution`, `Discovery Engine`, `Benchmark CLI Tests`, `UniProt Enzyme Client`, `Discovery Eval Harness`, `Community 20`, `Community 21`, `Community 23`, `Community 26`, `Community 30`, `Community 33`, `Community 35`, `Community 41`?**
  _High betweenness centrality (0.173) - this node is a cross-community bridge._
- **Why does `delta_highlight_atoms()` connect `RDKit Structural Delta` to `Delta Depiction & Buckets`?**
  _High betweenness centrality (0.142) - this node is a cross-community bridge._
- **What connects `Discovery benchmark corpus: cached DB cassettes + ground-truth scorecard. Consum`, `Benchmark CLI.   --record <mol>     record/refresh a molecule's DB cassette (LIV`, `Record/replay httpx transport for the discovery pipeline's DB fetches. The casse` to the rest of the system?**
  _205 weakly-connected nodes found - possible documentation gaps or missing edges._
- **Should `AlphaFold Pocket Resolution` be split into smaller, more focused modules?**
  _Cohesion score 0.055523085914669784 - nodes in this community are weakly interconnected._
- **Should `Benchmark Cassette Harness` be split into smaller, more focused modules?**
  _Cohesion score 0.06390977443609022 - nodes in this community are weakly interconnected._
- **Should `BLAST Homologue Expansion` be split into smaller, more focused modules?**
  _Cohesion score 0.07207792207792207 - nodes in this community are weakly interconnected._