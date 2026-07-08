# Graph Report - .  (2026-07-08)

## Corpus Check
- Corpus is ~22,009 words - fits in a single context window. You may not need a graph.

## Summary
- 227 nodes · 486 edges · 17 communities
- Extraction: 98% EXTRACTED · 2% INFERRED · 0% AMBIGUOUS · INFERRED: 8 edges (avg confidence: 0.84)
- Token cost: 65,000 input · 9,324 output

## Community Hubs (Navigation)
- [[_COMMUNITY_Core Retrieval & Provenance|Core Retrieval & Provenance]]
- [[_COMMUNITY_Mode-1 Orchestration & Honesty|Mode-1 Orchestration & Honesty]]
- [[_COMMUNITY_Streamlit App & Reaction Depiction|Streamlit App & Reaction Depiction]]
- [[_COMMUNITY_UI Render Helpers|UI Render Helpers]]
- [[_COMMUNITY_Rhea Query & EC Annotation|Rhea Query & EC Annotation]]
- [[_COMMUNITY_EC Bridge & Money Shot|EC Bridge & Money Shot]]
- [[_COMMUNITY_COCONUT & HTTP Transport|COCONUT & HTTP Transport]]
- [[_COMMUNITY_ChEBI SMILES Resolution|ChEBI SMILES Resolution]]
- [[_COMMUNITY_ChEBI Variant Matching|ChEBI Variant Matching]]
- [[_COMMUNITY_Natural-Product Gate|Natural-Product Gate]]
- [[_COMMUNITY_PubChem Name-to-SMILES|PubChem Name-to-SMILES]]
- [[_COMMUNITY_Naringenin Reaction (Image)|Naringenin Reaction (Image)]]
- [[_COMMUNITY_Vision & Roadmap Docs|Vision & Roadmap Docs]]

## God Nodes (most connected - your core abstractions)
1. `Claim` - 28 edges
2. `run_mode1()` - 27 edges
3. `Provenance` - 19 edges
4. `get_json()` - 18 edges
5. `now_iso()` - 17 edges
6. `is_natural_product()` - 16 edges
7. `query_rhea()` - 16 edges
8. `enzymes_by_ec()` - 16 edges
9. `name_to_smiles()` - 15 edges
10. `reaction_ec()` - 13 edges

## Surprising Connections (you probably didn't know these)
- `Provenance handle (first-class field)` --implements--> `Claim`  [INFERRED]
  CLAUDE.md → katalistseek/provenance.py
- `Natural-product gate (COCONUT)` --implements--> `is_natural_product()`  [INFERRED]
  CLAUDE.md → katalistseek/clients/coconut.py
- `Mode 1: How do I make this molecule?` --implements--> `run_mode1()`  [INFERRED]
  KatalistSeek_build_spec.md → katalistseek/core/modes.py
- `Task 5: ChEBI resolution` --implements--> `chebi_variants()`  [EXTRACTED]
  .superpowers/sdd/task-5-brief.md → katalistseek/clients/rhea.py
- `EC bridge (reaction EC -> enzymes catalyzing it)` --references--> `reaction_ec()`  [EXTRACTED]
  .superpowers/sdd/task-10-brief.md → katalistseek/clients/rhea.py

## Import Cycles
- None detected.

## Hyperedges (group relationships)
- **Mode-1 core retrieval loop clients** — clients_pubchem_name_to_smiles, clients_coconut_is_natural_product, clients_rhea_query_rhea, clients_uniprot_enzymes_by_ec, core_modes_run_mode1 [EXTRACTED 0.90]
- **SDD build pipeline (Streamlit v0 + Mode-1 spine)** — sdd_task_1, sdd_task_2, sdd_task_3, sdd_task_4, sdd_task_5, sdd_task_6, sdd_task_7, sdd_task_8, sdd_task_9, sdd_task_10 [EXTRACTED 0.90]
- **EC bridge flow (Rhea EC -> UniProt enzymes -> candidates)** — clients_rhea_reaction_ec, clients_uniprot_enzymes_by_ec, core_modes_run_mode1, ec_bridge [EXTRACTED 0.85]

## Communities (17 total, 0 thin omitted)

### Community 0 - "Core Retrieval & Provenance"
Cohesion: 0.11
Nodes (30): PubChem client: resolve a chemical name to a grounded SMILES Claim., _direction(), _enzymes_for_rhea(), Rhea client: molecule (SMILES) -> curated reactions that produce/consume it -> E, _side_chebis(), _parse_enzymes(), UniProt client: enzyme records as grounded Claims., Mode 1: 'How do I make [target]?' -> grounded candidate enzymes that produce it. (+22 more)

### Community 1 - "Mode-1 Orchestration & Honesty"
Cohesion: 0.10
Nodes (32): Provenance handle (first-class field), THE ONE RULE (no unretrieved identifiers), run_mode1(), Honesty control: ethyl ester refusal, Mode 1: How do I make this molecule?, _fmt_claim(), main(), CLI for the Mode-1 grounded spine. Every printed identifier carries its handle. (+24 more)

### Community 2 - "Streamlit App & Reaction Depiction"
Cohesion: 0.16
Nodes (19): _depiction(), KatalistSeek Mode-1 UI. A thin read-only view over run_mode1: it renders the ser, _clean(), _htmlequation(), parse_participants(), Client, Reaction depiction: turn a Rhea reaction into drawable participant SMILES + text, (drawable_smiles, undrawable_names) for one side. (+11 more)

### Community 3 - "UI Render Helpers"
Cohesion: 0.18
Nodes (18): claim_link_md(), draw_molecule(), draw_reaction(), grounding_badge(), natural_signal_badge(), Pure render helpers for the Streamlit UI. No Streamlit import here -- these are, Compose a reaction image reactants >> products from participant SMILES.     None, 2D structure image from a SMILES, or None if RDKit cannot parse it. (+10 more)

### Community 4 - "Rhea Query & EC Annotation"
Cohesion: 0.17
Nodes (16): query_rhea(), The EC number the Rhea reaction is annotated with (reaction-level), grounded to, reaction_ec(), _reactions_for_chebi(), Task 6: Rhea produces-direction query, Task 8: Rhea reaction-level EC, _client(), When reaction_ec raises inside query_rhea, query_rhea returns {"error": ...}. (+8 more)

### Community 5 - "EC Bridge & Money Shot"
Cohesion: 0.20
Nodes (16): Chalcone isomerase (CHI, EC 5.5.1.6), _parse_enzymes (shared UniProt parser), enzymes_by_ec(), Reviewed UniProt enzymes annotated with this EC number.     Returns [] on empty, EC bridge (reaction EC -> enzymes catalyzing it), Client, Naringenin money shot, Task 10: EC bridge into Mode-1 (money shot) (+8 more)

### Community 6 - "COCONUT & HTTP Transport"
Cohesion: 0.28
Nodes (13): COCONUT client: is a molecule a known natural product? Returns a labeled SIGNAL,, get_json(), get_text(), post_form(), post_json(), Client, Shared HTTP helper. One place for tests to inject a transport via `client`., _client() (+5 more)

### Community 7 - "ChEBI SMILES Resolution"
Cohesion: 0.32
Nodes (10): chebi_smiles(), _iri(), ChEBI client: resolve a ChEBI id to ChEBI's own SMILES (via OLS4). For drawing s, Client, _client(), test_chebi_smiles_accepts_bare_number(), test_chebi_smiles_live(), test_chebi_smiles_none_on_http_error() (+2 more)

### Community 8 - "ChEBI Variant Matching"
Cohesion: 0.29
Nodes (11): chebi_variants(), All ChEBI ids sharing this molecule's InChIKey connectivity (neutral + charged, Client, Task 5: ChEBI resolution, Final fail-loud fix wave, _client(), A prefixed 'CHEBI:50202' and a lowercase 'chebi:50202' are the same connectivity, test_chebi_variants_empty_when_no_chebi_match() (+3 more)

### Community 9 - "Natural-Product Gate"
Cohesion: 0.36
Nodes (10): Natural-product gate (COCONUT), _connectivity_block(), is_natural_product(), Client, _client(), test_hit_returns_natural_signal_with_provenance(), test_hit_with_failing_detail_still_returns_natural(), test_hit_without_identifier_is_error() (+2 more)

### Community 10 - "PubChem Name-to-SMILES"
Cohesion: 0.50
Nodes (7): name_to_smiles(), Client, _client(), test_name_to_smiles_error_on_http_failure(), test_name_to_smiles_error_on_no_match(), test_name_to_smiles_live_naringenin(), test_name_to_smiles_returns_grounded_claim()

### Community 11 - "Naringenin Reaction (Image)"
Cohesion: 0.47
Nodes (6): Naringenin Chalcone (substrate), Chalcone Isomerase (EC 5.5.1.6), Naringenin Reaction Spike (Depiction), (2S)-Naringenin (product), Chalcone -> Flavanone Ring-Closure Reaction, (2S) Stereocenter (wedge bond)

### Community 12 - "Vision & Roadmap Docs"
Cohesion: 0.50
Nodes (4): Fit-discrimination layer (pocket vs catalytic residues), CLAUDE.md Operating Instructions, KatalistSeek Build Spec, Mode 2: Substrate scope of an enzyme

## Knowledge Gaps
- **15 isolated node(s):** `Client`, `Client`, `Client`, `Client`, `Client` (+10 more)
  These have ≤1 connection - possible missing edges or undocumented components.

## Suggested Questions
_Questions this graph is uniquely positioned to answer:_

- **Why does `run_mode1()` connect `Mode-1 Orchestration & Honesty` to `Core Retrieval & Provenance`, `Streamlit App & Reaction Depiction`, `Rhea Query & EC Annotation`, `EC Bridge & Money Shot`, `ChEBI Variant Matching`, `Natural-Product Gate`, `PubChem Name-to-SMILES`?**
  _High betweenness centrality (0.264) - this node is a cross-community bridge._
- **Why does `get_json()` connect `COCONUT & HTTP Transport` to `Core Retrieval & Provenance`, `Streamlit App & Reaction Depiction`, `Rhea Query & EC Annotation`, `EC Bridge & Money Shot`, `ChEBI SMILES Resolution`, `Natural-Product Gate`, `PubChem Name-to-SMILES`?**
  _High betweenness centrality (0.155) - this node is a cross-community bridge._
- **Why does `Claim` connect `Core Retrieval & Provenance` to `Mode-1 Orchestration & Honesty`, `PubChem Name-to-SMILES`, `Rhea Query & EC Annotation`, `EC Bridge & Money Shot`?**
  _High betweenness centrality (0.142) - this node is a cross-community bridge._
- **Are the 2 inferred relationships involving `run_mode1()` (e.g. with `THE ONE RULE (no unretrieved identifiers)` and `Mode 1: How do I make this molecule?`) actually correct?**
  _`run_mode1()` has 2 INFERRED edges - model-reasoned connections that need verification._
- **What connects `KatalistSeek Mode-1 UI. A thin read-only view over run_mode1: it renders the ser`, `CLI for the Mode-1 grounded spine. Every printed identifier carries its handle.`, `Client` to the rest of the system?**
  _52 weakly-connected nodes found - possible documentation gaps or missing edges._
- **Should `Core Retrieval & Provenance` be split into smaller, more focused modules?**
  _Cohesion score 0.10685249709639953 - nodes in this community are weakly interconnected._
- **Should `Mode-1 Orchestration & Honesty` be split into smaller, more focused modules?**
  _Cohesion score 0.10420168067226891 - nodes in this community are weakly interconnected._