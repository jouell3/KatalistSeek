# KatalistSeek — Build Spec (Built with Claude: Life Sciences, Jul 7–13)

## Concept (one line)
A grounded, provenance-tagged, interrogable reasoning layer over the fragmented enzyme/reaction databases — it *retrieves and reasons*, it does not *predict*. Differentiation is the reasoning + citations, not a new model.

## Positioning (why this isn't a me-too)
Generation and prediction are **taken**: RetroRules/RetroPath/RetroBioCat/Selenzyme (pathway generation), ESP + SPEPP/EnzyPick (enzyme↔substrate prediction, >90% on-benchmark). We do **not** compete with them — we *consume* them as tools and add the one thing none of them do: a mechanism-aware, host-aware, cited reasoning layer that a scientist can trust and interrogate. Claude is the reasoning/orchestration engine; that is exactly what this hackathon rewards.

## Architectural constraint #1 (non-negotiable)
**Never emit an EC number, accession, or residue that was not returned by a live database call present in the current context.** No identifier from model recall — ever.
- Every biological claim carries a `provenance` handle → the tool call + record that produced it.
- If retrieval fails, the correct behavior is *"retrieval failed"* and stop. Never backfill from memory.
- Rationale, proven in testing: our own tool, run on naringenin, confidently recommended `Q9SLN5` (= Methionine aminopeptidase 1A) as a chalcone isomerase and gave the wrong EC (said 5.2.1.3; CHI is **5.5.1.6**). The error entered the instant the pipeline fell back to recall. This rule *is* the product.

## Entry point (what triggers the agent)
Explicit **mode selection** — the user declares intent; the agent never guesses whether a molecule is a substrate or a product. The same molecule is both in different reactions (naringenin is the *product* of CHI and the *substrate* of F3H), so intent must come from the user, not from the SMILES. Two modes, one shared reasoning core (step 6):
- **Mode 1 — "How do I make [target molecule]?"** (ship first). Molecule = product → retro one step → candidate enzymes. The validated naringenin path.
- **Mode 2 — "What is the substrate scope of [enzyme]?"** (Day-5 stretch). Enzyme → reactions → homologues → candidate substrates, orchestrating ESP/SPEPP as tools.
The mode sets the entry parameter and the direction of the disconnection; everything downstream is the same engine.

## Core loop (Mode 1, molecule-in — reuses existing plumbing)
1. `name → SMILES` (PubChem) → canonical form for all downstream APIs.
2. **Natural-product gate** (COCONUT): if not natural → **stop and say so** (xenobiotic has no biosynthetic precursor). This gate is a feature, not a limitation.
3. One-step retro disconnection → candidate precursor(s). *Validity check must test chemical sense of the disconnection, not just SMILES parseability* (current gap).
4. Reaction/enzyme retrieval: Rhea (specific-compound match, not superclass) → EC + UniProt candidates.
5. Homologue expansion: BLAST vs **UniProt incl. TrEMBL / UniRef** (not Swiss-Prot only — that's why "uncharacterized homologues" never appeared before).
6. **Fit-discrimination layer (the novel core):** pull AlphaFold pocket + binding-site residues (+ M-CSA mechanism where it exists, ~1,000 entries) → Claude reasons *"would this pocket accept this substrate, and why"* → ranked, cited, confidence-badged.
7. Conversational interrogation over the grounded dossier.

## Demo set (validated)
- **Positive / money shot — Naringenin.** Retro → naringenin chalcone (`O=C(C=Cc1ccc(O)cc1)c1c(O)cc(O)cc1O`) → CHI (EC 5.5.1.6, verified). Recover the true enzyme; then rank the CHI-fold family and show **Type I isomerases ranked high but Type IV fold-homologues (no CHI activity) flagged low on substrate-fit** despite fold conservation. That single screen proves the thesis: conservation ≠ activity. (Pull the real *Arabidopsis* CHI / *TT5* accession from a live UniProt call — do not hardcode.)
- **Honesty control — Ethyl 4-oxocyclohexanecarboxylate** (our own failing trace molecule). `natural:False` → tool **refuses to invent** a precursor instead of hallucinating a lipase. Showing the refusal on the exact input that broke the old tool is the strongest credibility signal to a Gladstone judge.
- **Breadth (post-grounding-check) — Kaempferol** (flavonol synthase, oxidative desaturation) *or* **(E)-cinnamate** (PAL, MIO-lyase): different reaction class; verify in Rhea/UniProt before committing.

## Scope guardrails (PM)
- **In:** the core loop + fit-discrimination + provenance + chat, molecule-in.
- **Stretch (Day 5, the enzyme-in direction you liked):** *enzyme-in → substrate-scope dossier*, reusing the same fit core and calling ESP/SPEPP as tools. Only after the core ships.
- **Drop:** KEGG dependency (licensing) — use Rhea. De novo docking/MD (too slow). Rebuilding any predictor.
- Real risk now is **idea-churn**, not novelty. Core is locked. Build.

## UI
Lean web wrapper (**Streamlit or Gradio** — Python-native, minimal frontend code; time goes to the science, not CSS). The UI's job is to **make provenance visible**, because provenance is the product:
- Mode selector + molecule/enzyme input.
- Ranked candidate dossier with **grounded / inferred / unknown** tags and confidence badges.
- Every claim shows a clickable source handle → the Rhea/UniProt/AlphaFold record that produced it.
- Chat panel for interrogation.
- **Stretch:** AlphaFold pocket viewer (Mol* / 3Dmol.js) — high demo impact, low priority.
- **Guardrail:** the Day-2 logic core must be demonstrable without the UI (notebook/CLI). The UI wraps a working core; a UI bug must never block the core.

## 6-day plan (backward from the demo)
- **Day 1 (tonight, post-kickoff):** scaffold + `provenance` data model; name→SMILES; COCONUT gate; confirm Rhea returns the *specific* naringenin↔chalcone reaction.
- **Day 2 — SHIPPABLE CORE:** naringenin → CHI (correct EC from live call) → ≥1 real homologue → provenance-tagged output; ester control returns correct refusal. If this vertical slice works end-to-end, everything else is breadth.
- **Day 3:** TrEMBL/UniRef homologue expansion + fit-scoring (pocket residues + AlphaFold geometry) + Claude reasoning with citations → the Type I vs Type IV discrimination screen.
- **Day 4:** conversational interrogation ("why does this rank higher?"); wrap in Streamlit/Gradio UI with visible provenance badges; add 2nd positive (kaempferol/cinnamate) after its grounding check.
- **Day 5:** enzyme-in substrate-scope dossier (stretch) orchestrating ESP/SPEPP.
- **Day 6:** demo script + 90-sec video; eval table (grounded vs inferred vs unknown); buffer.

## Stack
Python · RDKit · REST: PubChem, COCONUT, Rhea, UniProt, AlphaFold DB, M-CSA, Europe PMC · BLAST (UniProt/UniRef) · ESP + SPEPP/EnzyPick as tools · Claude (Code + API) for reasoning/orchestration/chat.

## Eval (honesty is scored)
2–3 characterized single-step transformations as ground truth (not pathways — we ground one reaction, well); every output labeled **grounded / inferred-by-homology / unknown**. FBA/thermo (if used) reported as *ceilings*, not predictions. Substrate-scope surfaced as *cited hypothesis*, never as fact.
