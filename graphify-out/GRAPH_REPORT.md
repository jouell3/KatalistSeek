# Graph Report - .  (2026-07-09)

## Corpus Check
- 19 files · ~37,983 words
- Verdict: corpus is large enough that graph structure adds value.

## Summary
- 397 nodes · 901 edges · 19 communities
- Extraction: 99% EXTRACTED · 1% INFERRED · 0% AMBIGUOUS · INFERRED: 9 edges (avg confidence: 0.5)
- Token cost: 40,673 input · 0 output

## Community Hubs (Navigation)
- [[_COMMUNITY_Pocket Fit-Discrimination|Pocket Fit-Discrimination]]
- [[_COMMUNITY_Provenance & Claims Core|Provenance & Claims Core]]
- [[_COMMUNITY_Rhea Reaction & PubChem Retrieval|Rhea Reaction & PubChem Retrieval]]
- [[_COMMUNITY_BLAST Homologues & HTTP Clients|BLAST Homologues & HTTP Clients]]
- [[_COMMUNITY_ChEBI & Analogue Transformation|ChEBI & Analogue Transformation]]
- [[_COMMUNITY_Mode-1 Pipeline Tests|Mode-1 Pipeline Tests]]
- [[_COMMUNITY_UI Background Jobs|UI Background Jobs]]
- [[_COMMUNITY_Reaction-Relevance Reasoning|Reaction-Relevance Reasoning]]
- [[_COMMUNITY_Reaction Depiction|Reaction Depiction]]
- [[_COMMUNITY_AlphaFold Structure Fetch|AlphaFold Structure Fetch]]
- [[_COMMUNITY_Analogue Classification Tests|Analogue Classification Tests]]
- [[_COMMUNITY_UniProt Enzyme Retrieval|UniProt Enzyme Retrieval]]
- [[_COMMUNITY_COCONUT Natural-Product Gate|COCONUT Natural-Product Gate]]
- [[_COMMUNITY_BLAST Client Tests|BLAST Client Tests]]
- [[_COMMUNITY_ChEBI Connectivity Variants|ChEBI Connectivity Variants]]

## God Nodes (most connected - your core abstractions)
1. `Claim` - 67 edges
2. `Provenance` - 52 edges
3. `now_iso()` - 40 edges
4. `resolve_pocket()` - 23 edges
5. `get_json()` - 22 edges
6. `fetch_prediction()` - 15 edges
7. `similar_molecules()` - 15 edges
8. `chebi_smiles()` - 14 edges
9. `query_rhea()` - 14 edges
10. `is_natural_product()` - 13 edges

## Surprising Connections (you probably didn't know these)
- `test_live_resolve_pocket_is_grounded_for_annotated_entry()` --calls--> `resolve_pocket()`  [EXTRACTED]
  tests/test_alphafold_live.py → katalistseek/core/pocket.py
- `_FakeLLM` --uses--> `Provenance`  [INFERRED]
  tests/test_analogues.py → katalistseek/provenance.py
- `_FlakyLLM` --uses--> `Provenance`  [INFERRED]
  tests/test_analogues.py → katalistseek/provenance.py
- `_FakeRankLLM` --uses--> `Provenance`  [INFERRED]
  tests/test_relevance.py → katalistseek/provenance.py
- `_FakeLLM` --uses--> `Claim`  [INFERRED]
  tests/test_analogues.py → katalistseek/provenance.py

## Import Cycles
- None detected.

## Hyperedges (group relationships)
- **Mode 1 core loop pipeline** — claude_pubchem, claude_natural_product_gate, claude_retro_disconnection, claude_rhea, claude_homologue_expansion, claude_fit_discrimination_layer [EXTRACTED 1.00]
- **Discovery engine flow (analog-bridge to pocket reasoning)** — claude_analog_bridge, claude_coconut, claude_rhea, claude_two_stage_reasoning, claude_pocket_reasoning [EXTRACTED 1.00]
- **Grounding + provenance + refusal pattern** — claude_one_rule, claude_provenance_handle, claude_provenance_labels, claude_q9sln5_hallucination_trap [EXTRACTED 1.00]

## Communities (19 total, 0 thin omitted)

### Community 0 - "Pocket Fit-Discrimination"
Cohesion: 0.07
Nodes (54): Claim, group_candidates_by_ec(), _note(), Pocket, PocketResidue, Fit-discrimination retrieval: pocket residues per accession, tier-labelled.  Tie, Default homology-template heuristic: the best annotated same-EC candidate     (m, Resolve pocket residues for one accession through the tier cascade.      Tier 1: (+46 more)

### Community 1 - "Provenance & Claims Core"
Cohesion: 0.11
Nodes (31): AlphaFold DB client: predicted structure + model handle as grounded provenance., Claim, now_iso(), Provenance, The provenance keystone. A grounded Claim cannot exist without a Provenance hand, Current UTC time, ISO-8601. Stamped onto a Provenance at fetch time., A handle to the exact record that produced a fact., One surfaced fact + how we know it. grounded => provenance is mandatory. (+23 more)

### Community 2 - "Rhea Reaction & PubChem Retrieval"
Cohesion: 0.11
Nodes (29): name_to_smiles(), _direction(), _enzymes_for_rhea(), query_rhea(), Rhea client: molecule (SMILES) -> curated reactions that produce/consume it -> E, The EC number the Rhea reaction is annotated with (reaction-level), grounded to, reaction_ec(), _reactions_for_chebi() (+21 more)

### Community 3 - "BLAST Homologues & HTTP Clients"
Cohesion: 0.14
Nodes (26): blast_status(), fetch_homologues(), find_homologues(), merge_homologues(), _parse_blast_json(), EBI BLASTp homologue expansion. Submit a seed sequence to the EBI Job Dispatcher, Union of two search phases, deduped by accession. `primary` (Swiss-Prot,     rev, Pure: EBI ncbiblast JSON -> provenance-wrapped homologue candidates.     Accessi (+18 more)

### Community 4 - "ChEBI & Analogue Transformation"
Cohesion: 0.12
Nodes (27): chebi_smiles(), _iri(), ChEBI client: resolve a ChEBI id to ChEBI's own SMILES (via OLS4). For drawing s, _connectivity_block(), analogue_transformations(), AnalogueTransformation, classify_analogues(), _classify_batch_results() (+19 more)

### Community 5 - "Mode-1 Pipeline Tests"
Cohesion: 0.12
Nodes (25): _client(), _dedup_handler(), _ec_bridge_error_handler(), _make_handler(), _pocket_handler(), Successful run must expose rhea_matches (a list) so the analogue tab can reuse t, Both rhea-xref and ec-query return the same accession E11111., Same accession from both rhea-xref and EC-query -> appears once, grounding==rhea (+17 more)

### Community 6 - "UI Background Jobs"
Cohesion: 0.09
Nodes (11): Any, get_job(), JobHandle, Background job registry for the Streamlit UI. A module-global dict (survives rer, reset_jobs(), session_id(), start_job(), Homologues view: read the background BLAST job and render its result. Polls only (+3 more)

### Community 7 - "Reaction-Relevance Reasoning"
Cohesion: 0.13
Nodes (18): _prompt(), rank_candidates(), _rank_reactions(), Reaction-relevance reasoning (money-shot layer 1). Collapse grounded Mode-1 cand, Collapse candidates by rhea_id into indexed reactions. Pure — no LLM., One batched call, retrying on empty/no-tool-call/all-malformed. Returns     {ind, Reason per reaction, propagate the verdict to candidates, order by tier.     Fai, ReactionRelevance (+10 more)

### Community 8 - "Reaction Depiction"
Cohesion: 0.16
Nodes (20): _clean(), _htmlequation(), parse_participants(), Client, Reaction depiction: turn a Rhea reaction into drawable participant SMILES + text, (drawable_smiles, undrawable_names) for one side., reaction_depiction(), _resolve() (+12 more)

### Community 9 - "AlphaFold Structure Fetch"
Cohesion: 0.17
Nodes (19): fetch_prediction(), fetch_structure(), AlphaFold model metadata for one UniProt accession.      Success -> {structure:, Download the model CIF text for one AlphaFold entry., _plddt_by_position(), Residue seqid -> per-residue pLDDT (AlphaFold stores it as the B-factor)., Client, _client() (+11 more)

### Community 10 - "Analogue Classification Tests"
Cohesion: 0.13
Nodes (12): _fake_similar(), _FakeLLM, _FlakyLLM, Returns an empty (no tool_use) response `empties` times, then a valid tool call, A tool call whose results mix garbage (a bare string) with a valid dict must ski, test_analogue_transformations_still_composes(), test_classify_analogues_yields_indexed_transformations(), test_classify_raises_after_exhausting_retries() (+4 more)

### Community 11 - "UniProt Enzyme Retrieval"
Cohesion: 0.22
Nodes (16): binding_residues(), enzymes_by_ec(), UniProt client: enzyme records as grounded Claims., Reviewed UniProt enzymes annotated with this EC number.     Returns [] on empty, Annotated binding/active-site residues for one accession, as grounded Claims., Client, _client(), Network failure must propagate — the caller (modes.py) decides how to handle it. (+8 more)

### Community 12 - "COCONUT Natural-Product Gate"
Cohesion: 0.33
Nodes (13): is_natural_product(), COCONUT Tanimoto-similar natural products, deduped by connectivity (drops the ta, similar_molecules(), Client, _client(), test_hit_returns_natural_signal_with_provenance(), test_hit_with_failing_detail_still_returns_natural(), test_hit_without_identifier_is_error() (+5 more)

### Community 13 - "BLAST Client Tests"
Cohesion: 0.29
Nodes (8): _client(), _hit(), test_blast_status_returns_raw_status(), test_find_homologues_reports_terminal_error_status(), test_find_homologues_sync_stitches_submit_status_result(), test_merge_dedupes_by_accession_keeping_reviewed(), test_seq_from_accession_strips_fasta_header(), test_submit_blast_posts_form_and_returns_job_id()

### Community 14 - "ChEBI Connectivity Variants"
Cohesion: 0.38
Nodes (9): chebi_variants(), All ChEBI ids sharing this molecule's InChIKey connectivity (neutral + charged, Client, _client(), A prefixed 'CHEBI:50202' and a lowercase 'chebi:50202' are the same connectivity, test_chebi_variants_empty_when_no_chebi_match(), test_chebi_variants_empty_when_unparseable(), test_chebi_variants_extracts_all_chebi_sources() (+1 more)

## Knowledge Gaps
- **5 isolated node(s):** `Client`, `Client`, `Client`, `Client`, `Any`
  These have ≤1 connection - possible missing edges or undocumented components.

## Suggested Questions
_Questions this graph is uniquely positioned to answer:_

- **Why does `Claim` connect `Provenance & Claims Core` to `Pocket Fit-Discrimination`, `Rhea Reaction & PubChem Retrieval`, `BLAST Homologues & HTTP Clients`, `ChEBI & Analogue Transformation`, `Mode-1 Pipeline Tests`, `Reaction-Relevance Reasoning`, `AlphaFold Structure Fetch`, `Analogue Classification Tests`, `UniProt Enzyme Retrieval`, `COCONUT Natural-Product Gate`, `BLAST Client Tests`?**
  _High betweenness centrality (0.348) - this node is a cross-community bridge._
- **Why does `get_json()` connect `BLAST Homologues & HTTP Clients` to `Rhea Reaction & PubChem Retrieval`, `ChEBI & Analogue Transformation`, `Reaction Depiction`, `UniProt Enzyme Retrieval`, `COCONUT Natural-Product Gate`?**
  _High betweenness centrality (0.152) - this node is a cross-community bridge._
- **Why does `Provenance` connect `Provenance & Claims Core` to `Pocket Fit-Discrimination`, `Rhea Reaction & PubChem Retrieval`, `BLAST Homologues & HTTP Clients`, `ChEBI & Analogue Transformation`, `Reaction-Relevance Reasoning`, `AlphaFold Structure Fetch`, `Analogue Classification Tests`, `UniProt Enzyme Retrieval`, `COCONUT Natural-Product Gate`, `BLAST Client Tests`?**
  _High betweenness centrality (0.114) - this node is a cross-community bridge._
- **Are the 4 inferred relationships involving `Claim` (e.g. with `_FakeLLM` and `_FlakyLLM`) actually correct?**
  _`Claim` has 4 INFERRED edges - model-reasoned connections that need verification._
- **Are the 4 inferred relationships involving `Provenance` (e.g. with `_FakeLLM` and `_FlakyLLM`) actually correct?**
  _`Provenance` has 4 INFERRED edges - model-reasoned connections that need verification._
- **What connects `AlphaFold DB client: predicted structure + model handle as grounded provenance.`, `AlphaFold model metadata for one UniProt accession.      Success -> {structure:`, `Download the model CIF text for one AlphaFold entry.` to the rest of the system?**
  _78 weakly-connected nodes found - possible documentation gaps or missing edges._
- **Should `Pocket Fit-Discrimination` be split into smaller, more focused modules?**
  _Cohesion score 0.06604324956165984 - nodes in this community are weakly interconnected._