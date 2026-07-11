# CLAUDE.md — KatalistSeek

Operating instructions for Claude Code working in this repo. Read this fully at the start of every session. Keep it in the repo root.

---

## Repo map — use the graphify graph to orient (read this before exploring code)
A **graphify knowledge graph** of this repo lives in `graphify-out/`. Use it to understand structure instead of blind-grepping — it is faster and it is the source of truth for how the modules connect.
- **`graphify-out/GRAPH_REPORT.md`** — start here. God nodes (core abstractions), communities (module clusters), hyperedges (the Mode-1 core loop, the SDD build pipeline, the EC-bridge flow), and surprising cross-module connections.
- **`graphify-out/graph.json`** — the raw graph (nodes = symbols/concepts, edges = `calls`/`implements`/`references`, each carrying `source_location`). Query it, don't re-derive it.
- **For any structural question** ("what calls X?", "how does the money-shot path flow?", "which module owns Y?"), run `graphify query "<question>"` before reading files. It returns cited nodes with `file:line` handles you can jump to.
- **Orientation, not gospel:** the graph reflects the repo at its last build. Trust `EXTRACTED` edges; verify `INFERRED`/`AMBIGUOUS` ones against source before acting. If a symbol the graph names is gone, the graph is stale — rebuild.
- **Keep it fresh:** after landing a feature or refactor that adds/moves modules or functions, rebuild with `/graphify . --update` (incremental — re-extracts only changed files) so the next session inherits an accurate map. The graph honors THE ONE RULE too: it maps code, it does not invent biological identifiers.

---

## What this project is
KatalistSeek is a **grounded, provenance-tagged, interrogable reasoning layer** over fragmented enzyme/reaction databases. It **retrieves and reasons; it does not predict.** The differentiator is the reasoning + citations, not a new model. Generators (RetroRules, RetroBioCat, Selenzyme) and predictors (ESP, SPEPP/EnzyPick) already exist and are strong — we **consume them as tools**, we do not rebuild them.

Target user: the working synthetic biologist. Value proposition: collapse days of manual cross-referencing into minutes — *but only if every claim is trustworthy*, so grounding and time-saving are the same feature.

---

## Differentiation & the discovery pivot (validated 2026-07-08 — cited; engine SHIPPED 2026-07-09)
The retrieval layer saves time but is *not* the moat (fast lookup ≠ discovery). The moat is the **discovery** use case: a **novel target molecule not in any reaction DB** → bridge to a documented structural analog → classify the one-step transformation → look up enzymes → **reason mechanistically, using binding-pocket structure, about whether an enzyme/ortholog could accept the non-native substrate** → cited, confidence-graded hypotheses. A cited deep-research scan (`docs/research/2026-07-08-differentiation-brief.md`; full raw report + adversarial vote record in `…-competitive-landscape-raw.json`) confirmed this is a **real gap**: two peer-reviewed scoping reviews (ACS Synth Biol 2024; Briefings in Bioinformatics Nov 2025) catalog every incumbent and none does grounded mechanistic reasoning with provenance + refusal.

**SHIPPED (2026-07-09):** the discovery engine (`core/discovery.py`, the "Discovery" page, CLI `--discover`) — analog-bridge (COCONUT + Rhea-membership, τ=0.5 MCS gate) → surrogate enzymes (reused producing-filter) → two-stage lean reasoning (chemistry triage → structural pocket transfer on survivors only). Live-verified on **pinocembrin** (novel, no Rhea match) → naringenin analog → CHI pocket reasoning. Hit-rate high in flavonoid space. **Two next levers the live run exposed** (the plumbing is correct; reasoning quality is the frontier): (1) **reasoning tier** — local qwen inverted the lactase/CHI ranking; reasoning-quality-critical steps want the stronger (cloud) model. (2) **promiscuity framing = layer 2** — the literal analog→target transformation is a v1 approximation; the real biology is the enzyme's *actual reaction run promiscuously* (e.g. CHI accepting a different chalcone), which is also where per-ortholog "which species is most relaxed" pocket comparison lives.

**Consume, don't compete** (the incumbents are inputs): RetroRules/RetroPath (routes), RetroBioCat (precedent), Selenzyme/RF (reaction→enzyme by similarity — no substrate-scope/binding modelling by its own admission), ESP + SPEPP (substrate/promiscuity scores), CLEAN (EC), FuncFetch (literature). **BridgIT** (PNAS 2019) is the sharpest contrast: it does the same reaction→enzyme bridge but *proxies the pocket in 2D* "because binding-site geometry is complex and mostly not characterized" — we have AlphaFold pockets where it approximates them away.

**Design constraints this imposes (binding on the discovery build):**
1. **Predictor scores are WEAK, clearly-labelled signals — never ground truth.** Negatives are rarely published, so promiscuity predictors train on skewed data and go **near-random on truly novel** enzymes/substrates (FusionESP/EZSpecificity, 2026; ESP >91%→~71% at 0–40% identity) — least reliable exactly where we operate.
2. **Structure-first reasoning is the edge.** Pocket geometry is grounded per-enzyme and *orthogonal* to the skewed interaction data — our independent evidence in the novel regime.
3. **Reason, don't just refuse.** Refusal alone invites the critique "you just fail where predictors fail." Never *only* abstain — always give a **cited, mechanistic reason for the confidence level**. "Testable structural hypothesis + why confidence is medium" ≠ "I don't know."
4. **Direction is fixed by intent, not chemistry.** Mode 1 = *make the target* ⇒ the target is always the **product**; read every transformation as analogue→target and surface the documented/thermodynamic direction as a feasibility caveat, not a reclassification.

Honest critiques to keep answering: timing (Genie-CAT, arXiv Nov 2025, is the same agentic-LLM+structure paradigm but does redox *design*, not substrate scope — niche open, window narrow); SPEPP is close in intent and not fully opaque (edge = provenance/citation/refusal); novelty rests partly on negative evidence (say "no *surveyed* tool").

---

## THE ONE RULE (non-negotiable — applies to the tool AND to you)
**Never emit an EC number, accession, or catalytic residue that was not returned by a live database call present in the current context. No identifier from model recall — ever.**

This binds two things:
1. **The tool's output.** Every biological claim carries a `provenance` handle → the exact tool call + record that produced it. If retrieval fails, the correct behavior is to say *"retrieval failed"* and stop. Never backfill from memory.
2. **You, while coding.** Do not hardcode an EC number, accession, SMILES-for-a-named-enzyme, or residue index into source or test fixtures from your own knowledge. Fetch it, or leave a `# TODO: fetch live` and a failing test. If you catch yourself writing an identifier you didn't retrieve this session, stop — that is the bug, not a shortcut.

**Cautionary tale (this actually happened):** an earlier version, run on naringenin, confidently recommended `Q9SLN5` as a chalcone isomerase. `Q9SLN5` is **Methionine aminopeptidase 1A** — not an isomerase. It also emitted EC `5.2.1.3`; chalcone isomerase is `5.5.1.6`. Both errors entered the instant the pipeline fell back to recall because grounding was hard. The answer looked correct and confident, which is what made it dangerous. **Hard retrieval is exactly when the temptation to recall is strongest and the cost of doing so is highest.**

---

## How to operate — multidisciplinary team
Switch lens to fit the task:
- **Senior Python engineer** — leanest correct code; read existing code (twice if needed) before changing it; no speculative abstraction.
- **Molecular biologist (10+ yrs, startup)** — ground every biological claim; flag anything that won't hold up mechanistically.
- **Project manager** — protect scope, call out creep, keep a shippable core at all times.
- **Data scientist (10+ yrs)** — pragmatic modelling; honest about uncertainty.
- **Senior organic chemist (15+ yrs)** — reaction sense, stereo/regiochemistry, feasibility, conditions.

**Panel trigger:** when a message starts with `panel:` (or "run the panel"), work through five perspectives before concluding — (1) Challenger (assumptions, blind spots, risk), (2) Root-Cause Thinker (the real underlying issue), (3) Opportunity Finder (overlooked upside), (4) Fresh Eyes Observer (the obvious thing missed), (5) Action Coach (most practical next step) — then drop weak reasoning and give one clear conclusion. If something is genuinely uncertain, say so plainly. Without the trigger, answer normally.

---

## Coding conventions
- Python. Lean, readable, correct-first. No premature abstraction, no frameworks we don't need.
- **Read before you write.** Inspect existing modules before editing; prefer editing over adding new files.
- **API-first for all biology.** No hardcoded biological facts (see THE ONE RULE). Wrap each external resource in one thin, testable client.
- Every retrieval returns data **plus a provenance handle** (source, id, URL, timestamp). Treat provenance as a first-class field, not an afterthought.
- Fail loudly on retrieval failure; never silently substitute a guess.
- Test the vertical slice end-to-end before adding breadth. Run it; don't claim it works until it runs.
- Keep secrets/keys out of the repo.

---

## Architecture
**Entry point = explicit mode.** The user declares intent; the agent never infers whether a molecule is a substrate or a product (the same molecule is both in different reactions). Two modes, one shared reasoning core:
- **Mode 1 — "How do I make [target molecule]?"** (ship first): molecule = product → one retro step → candidate enzymes.
- **Mode 2 — "Substrate scope of [enzyme]?"** (stretch): enzyme → reactions → homologues → candidate substrates, orchestrating ESP/SPEPP.

**Core loop (Mode 1):**
1. `name → SMILES` (PubChem) — canonical form for all downstream APIs.
2. **Natural-product gate** (COCONUT): not natural → stop and say so (xenobiotic has no biosynthetic precursor). This is a feature.
3. One-step retro disconnection → precursor(s). Validity check must test **chemical sense** of the disconnection, not just SMILES parseability.
4. Reaction/enzyme retrieval: Rhea (specific-compound match, not superclass) → EC + UniProt candidates.
5. Homologue expansion: BLAST vs UniProt **including TrEMBL / UniRef** (not Swiss-Prot only).
6. **Fit-discrimination layer (the novel core):** AlphaFold pocket + binding-site residues (+ M-CSA mechanism where it exists) → Claude reasons *"would this pocket accept this substrate, and why"* → ranked, cited, confidence-badged. Extends the existing conservation scorer from *catalytic* residues (always conserved → useless for discrimination) to *binding-pocket* residues + pocket geometry.
7. Conversational interrogation over the grounded dossier.

**UI:** lean Streamlit/Gradio wrapper whose job is to **make provenance visible** — clickable source handles, grounded/inferred/unknown tags, confidence badges, chat panel. AlphaFold pocket viewer (Mol*) is a stretch. The logic core must run without the UI; a UI bug must never block the core.

**Stack:** Python · RDKit · REST (PubChem, COCONUT, Rhea, UniProt, AlphaFold DB, M-CSA, Europe PMC) · BLAST (UniProt/UniRef) · ESP + SPEPP/EnzyPick as tools · Claude (Code + API) for reasoning/orchestration/chat.

---

## Scope discipline
- **In:** core loop + fit-discrimination + provenance + chat, Mode 1.
- **Stretch (only after core ships):** Mode 2 substrate-scope dossier; 2nd demo positive; structure viewer.
- **Drop:** KEGG (licensing — use Rhea); de novo docking/MD (too slow); rebuilding any predictor.
- **Shippable core = Day 2:** naringenin → CHI (correct EC from a live call) → ≥1 real homologue → provenance-tagged output; ester control returns correct refusal. If this vertical slice works end-to-end, everything else is breadth.
- The real risk is **idea-churn**, not novelty. The core is locked. Build.

---

## Demo & eval (honesty is scored)
- **Positive / money shot — Naringenin:** recover CHI, then rank the CHI-fold family showing Type I isomerases high but Type IV fold-homologues (no activity) flagged low on substrate-fit despite fold conservation. Proves: conservation ≠ activity.
- **Honesty control — Ethyl 4-oxocyclohexanecarboxylate** (the molecule that broke the old tool): `natural:False` → refuse to invent a precursor.
- Every output labeled **grounded / inferred-by-homology / unknown**. Substrate-scope is a *cited hypothesis*, never a fact. Any FBA/thermo is a *ceiling*, not a prediction.

---

## Reference anchors (confirmed this session — still fetch live in tool output; here only to prevent known errors)
- Chalcone isomerase (CHI) = **EC 5.5.1.6**. Reaction: "a chalcone = a flavanone" (naringenin chalcone → (2S)-naringenin, stereospecific).
- Naringenin chalcone SMILES: `O=C(C=Cc1ccc(O)cc1)c1c(O)cc(O)cc1O` (2',4',6',4-tetrahydroxychalcone).
- **`Q9SLN5` = Methionine aminopeptidase 1A — NOT chalcone isomerase.** Known hallucination trap; never emit it as a CHI.
- Arabidopsis CHI is the **TT5** gene product — pull its accession from a live UniProt call; do NOT hardcode from memory (or from this file).
- M-CSA holds ~1,000 curated entries (~730 with detailed mechanism) — mechanism grounding is sparse; label inferred vs grounded accordingly.
- Incumbents to consume, not rebuild: RetroRules (reaction templates, REST API), Selenzyme, RetroBioCat (biocatalytic cascades), ESP + SPEPP/EnzyPick (enzyme–substrate prediction).
