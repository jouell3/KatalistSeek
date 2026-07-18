# KatalistSeek

**A grounded, provenance-tagged, interrogable reasoning layer over fragmented enzyme/reaction databases.**

KatalistSeek has been developped to help biologists and biochemists answer two questions — *"how do I make this molecule, and which enzyme could catalyse the step?"* and *"what is the substrate scope of this enzyme?"* — collapsing days of manual cross-referencing into minutes. It **retrieves and reasons; it does not predict.** The differentiator is not a new model: generators (RetroRules, RetroBioCat, Selenzyme) and predictors (ESP, SPEPP) already exist and are strong. KatalistSeek **consumes them as tools** and adds the missing layer: **mechanistic reasoning with citations, confidence grading, and honest refusal.**

Every biological claim it surfaces carries a **provenance handle** — the exact tool call and record that produced it — so a claim is only ever as strong as its source.

---

## THE ONE RULE

> **Never emit an EC number, accession, or catalytic residue that was not returned by a live database call.** No identifier from model recall — ever.

If retrieval fails, the correct behaviour is to say *"retrieval failed"* and stop, not to backfill from memory. This is the project's non-negotiable design constraint, and it is what makes the output trustworthy enough to act on. Model reasoning is always **advisory over grounded data** — it ranks, explains, and grades confidence, but it can never invent an identifier.

---

## What it does

Two modes share one grounded reasoning core — *same tool, only the input differs.*

- **Mode 1 — "How do I make [target]?"** Resolve the molecule → check it's a natural product → find grounded producing reactions (Rhea) → recover candidate enzymes (EC + UniProt) → expand by homology (BLAST) → reason about pocket fit.
- **Mode 2 — "What is the substrate scope of [enzyme]?"** Enter an enzyme (name, gene, EC, or accession) → grounded dossier → the *same* homologue-family analysis on its sequence → how the substrate varies across the family → the enzyme's literature → its 3D binding pocket → **discovery of candidate promiscuous substrates.**

Each mode also has a **Discovery** surface that breaks past what any single database records:

- **Mode 1 Discovery — novel molecules not in any reaction DB:** bridge a novel target to a documented structural analog (COCONUT + Rhea membership, MCS-gated) → surrogate enzymes → two-stage reasoning (chemistry triage, then binding-pocket structural transfer) → cited, confidence-graded hypotheses.
- **Mode 2 Discovery — candidate substrate analogues:** from the enzyme's native substrate, find structurally-similar natural products (COCONUT) → cross-check each against Rhea → those already documented as enzyme substrates (with their reactions **drawn** and the enzymes that run them named) are separated from purely structural look-alikes.

This is the moat: grounded *mechanistic* reasoning about whether an enzyme could accept a **non-native** substrate, exactly where promiscuity predictors go near-random.

### The pages

**Mode 1 — from a molecule**

| Page | What it gives you |
|------|-------------------|
| **Mode 1 — grounded candidates** | Target → SMILES (PubChem) → natural-product gate (COCONUT) → grounded producing reactions (Rhea) → EC + UniProt enzyme candidates, each provenance-tagged; optional relevance ranking. |
| **Homologue expansion (BLAST)** | One Swiss-Prot BLAST per relevant reaction. For a coherent ortholog family (≥6 members ≥50% identity), a shared Clustal-Omega alignment powers a **conservation popover** (where orthologs diverge at the binding residues), a **per-ortholog measured pocket-descriptor table** (fpocket volume/hydrophobicity/polarity/druggability, anchored at the same pocket across species) with an on-demand plain-language reading, a **substrate-scope table** (each ortholog's own annotated reaction, flagged where it drifts from the seed), and a per-branch **literature search**. |
| **Discovery — novel-molecule routes** | Novel target → analog bridge → grounded/possible/impossible buckets → per-analog reasoned enzyme hypotheses with directional Δ and measured pocket geometry. |
| **Pocket / fit-discrimination** | AlphaFold pocket residues per EC, tier-labelled (grounded UniProt annotations → homology-transferred), with measured fpocket geometry. |

**Mode 2 — from an enzyme**

| Page | What it gives you |
|------|-------------------|
| **Enzyme scope** | Search a UniProt/Swiss-Prot enzyme → grounded candidate picker (never an exact-match guess) → dossier (identity, organism, EC, its own catalysed reactions) → the **same family analysis as Mode 1** on its sequence (BLAST → conservation → pocket descriptors → substrate scope across the family) → a full **Europe PMC literature + patent search** for the enzyme. |
| **Pocket viewer** | The enzyme's binding pocket rendered in **3D** on its AlphaFold fold (grounded residues), plus on-demand 3D pockets for its top homologues — the ortholog pocket-differential you can actually look at. |
| **Mode 2 Discovery** | Enzyme → native substrate (from its reaction or, if its own record has no Rhea cross-reference, via its EC → Rhea) → **candidate substrate analogues** (COCONUT), split into *documented in Rhea* (reactions drawn, performing enzymes named) and *structural-only* — cited hypotheses, no model in the loop. |

### Honesty is a feature

- Every output is labelled **grounded** / **inferred-by-homology** / **unknown**.
- Substrate-scope and analogue claims are **cited hypotheses**, never facts. Any thermodynamic/FBA number is a *ceiling*, not a prediction.
- Predictor scores are treated as **weak, clearly-labelled signals** — they train on skewed data (negatives are rarely published) and are least reliable on truly novel enzymes/substrates, exactly the regime KatalistSeek targets. Structure-first pocket reasoning is the independent evidence.
- **Refusal is reasoned, never bare.** A xenobiotic with no biosynthetic precursor gets an explained *"not natural → no route"*, not a fabricated answer; an enzyme with no derivable substrate is told so plainly.

---

## Fast by default: the response cache

Immutable external lookups (PubChem, COCONUT, Rhea, UniProt, AlphaFold, ChEBI, Europe PMC) are cached to disk the first time they're fetched, so **re-running the same molecule or enzyme is near-instant** and re-hits no database. The cache is a transparent httpx transport wired into the single HTTP choke point — every client benefits with no client-specific code — and it is **always on for the app** (a "clear cache" control lives in the header). Model calls and stateful job endpoints (BLAST/Clustal-Omega submit-and-poll) are deliberately **never cached**, so reasoning stays live and provenance stays faithful: a cached record is a verbatim replay of a real call, never a hand-edited value (THE ONE RULE holds through the cache).

---

## Install

Requires **Python ≥ 3.13**. The project uses [`uv`](https://docs.astral.sh/uv/).

```bash
# clone, then from the repo root:
uv sync
```

Runtime dependencies are deliberately lean: `rdkit`, `gemmi`, `httpx`, `streamlit`, `anthropic`, `python-dotenv`.

### Optional: fpocket (measured pocket geometry)

The pocket-descriptor features shell out to [`fpocket`](https://github.com/Discngine/fpocket) (a C binary). It is **never required for the app to start** — a missing binary just makes geometry honestly absent, never guessed. On macOS/arm64 there is no Homebrew/conda formula; build from source and put the binary on your `PATH`.

### Optional: reasoning backend

Reasoning layers are advisory and default to a **free local model** (Ollama). To use the cloud backend as a second opinion, set `ANTHROPIC_API_KEY` in a `.env` file. Neither backend can invent identifiers (THE ONE RULE).

---

## Run

The hosted app lives at **https://katalistseek.web.app**. To run it locally you start **two processes** — the API and the static page — mirroring the production split (a Cloud Run API + a Firebase-hosted page).

### Web app (HTML + FastAPI) — the live app

The frontend is a single static page (`KatalistSeek.dc.html`) that calls a thin FastAPI backend (`webapp/backend/`), which wraps the same `katalistseek` core the CLI uses. Run both **from the repo root**, in two terminals.

**One-time — install the backend deps** (they live outside the core `uv sync`):

```bash
uv pip install -r webapp/backend/requirements.txt
```

For local use only `fastapi` + `uvicorn` are strictly needed; `firebase-admin`/`firestore` are used only when auth is turned on (it's off by default below).

**Terminal 1 — the API** (port 8000):

```bash
KS_ALLOWED_ORIGINS=http://localhost:8055 \
  uv run uvicorn webapp.backend.app.main:app --host 127.0.0.1 --port 8000 --reload
```

- Run **from the repo root** so both `webapp.backend.app.main` (the app) and the `katalistseek` core it imports resolve on the path.
- **`KS_ALLOWED_ORIGINS`** whitelists the page's origin for CORS: the browser loads the page from `:8055` but calls the API on `:8000` — a cross-origin request the backend would otherwise block. Point it at wherever you serve the page.
- Leaving **`KS_REQUIRE_AUTH` unset** runs fully signed-out — every *retrieval* route is open (only the paid *reasoning* buttons need a login). Sanity-check with `curl http://127.0.0.1:8000/api/v1/health`, or browse the auto-generated API docs at **http://localhost:8000/docs**.

**Terminal 2 — the page** (port 8055):

```bash
python3 -m http.server 8055
```

A static HTTP server is required (not opening the file directly): the page loads `webapp/frontend/src/api.js` as an ES module, which browsers refuse over `file://`.

Then open **http://localhost:8055/KatalistSeek.dc.html**. On `localhost` the client auto-targets your local API on `:8000`; when deployed, the same code targets the Cloud Run URL. *(To hack on the UI with no backend at all, set `api.configure({ baseUrl: null })` in the page — every call then returns the built-in `MOCK_*` fixtures in `api.js`.)*

Heavy work (BLAST, alignments, fpocket, discovery, literature) runs in background jobs (POST returns a `job_id`, the client polls), so the UI stays responsive and results survive navigation. The logic core runs without any UI — a UI bug can never block it.

### Web app (Streamlit — legacy prototype)

The original UI. Still runnable, but new work goes into the HTML app above.

```bash
uv run streamlit run app.py
```

### Command line (Mode 1)

```bash
# grounded candidates for a target
uv run python -m katalistseek.cli "naringenin"

# add relevance ranking of the reactions
uv run python -m katalistseek.cli "naringenin" --rank

# discovery route for a novel molecule
uv run python -m katalistseek.cli "pinocembrin" --discover
```

---

## Demo & evaluation

- **Money shot — naringenin (Mode 1):** recovers chalcone isomerase from a live call, then ranks the CHI-fold family — Type I isomerases high, fold-homologues without the activity flagged low on substrate-fit despite fold conservation. Proves *conservation ≠ activity*.
- **Mode 2 on chalcone isomerase:** enter the enzyme → its family, substrate scope, literature, 3D pocket, and Discovery — candidate promiscuous substrates whose native substrate (naringenin chalcone) is recovered through its EC even though its own UniProt record carries no Rhea cross-reference.
- **Honesty control — ethyl 4-oxocyclohexanecarboxylate** (the molecule that broke an earlier tool): `natural: False` → refuses to invent a precursor.
- **Discovery — pinocembrin** (novel, no Rhea match): bridges to naringenin as an analog and reasons about CHI pocket acceptance.

> Provenance discipline is scored: an earlier version, run on naringenin, once confidently recommended an accession that is actually a *methionine aminopeptidase* — the exact failure THE ONE RULE exists to prevent.

---

## Architecture

```
Mode 1  name → SMILES (PubChem)
          → natural-product gate (COCONUT)        # xenobiotic → stop and say so
          → producing reactions (Rhea)            # specific-compound match, not superclass
          → EC + UniProt enzyme candidates        # every record provenance-tagged
          → homologue expansion (BLAST, per reaction)
              → conservation + measured pocket geometry + substrate scope + literature
              → fit-discrimination: AlphaFold pocket → "would this pocket accept this substrate, and why"

Mode 2  enzyme (name / gene / EC / accession) → grounded UniProt dossier
          → the SAME family analysis on its sequence
          → substrate scope across the family · Europe PMC literature · 3D pocket viewer
          → discovery: native substrate → COCONUT analogues → Rhea-grounded vs structural-only
```

Each external resource is wrapped in one thin, testable client (`katalistseek/clients/`: PubChem, COCONUT, Rhea, UniProt, AlphaFold, BLAST, Clustal-Omega, ChEBI, Europe PMC, fpocket). Every fetch flows through one HTTP layer (`katalistseek/http.py`) that returns **data + a provenance handle**, caches immutable responses, and fails loudly rather than silently guessing. Reasoning and orchestration live in `katalistseek/core/`; background jobs in `katalistseek/ui_jobs.py` + `workers.py`. Two UIs sit on top of that one core: the **hosted app** — a static `KatalistSeek.dc.html` page over a FastAPI backend (`webapp/backend/`, a thin adapter that only forwards what the core returns) — and the original **Streamlit** views (`katalistseek/views/`).

**Repo map:** a [graphify](https://pypi.org/project/graphifyy/) knowledge graph of the codebase lives in `graphify-out/` — start at `graphify-out/GRAPH_REPORT.md` for the module clusters and core loops.

---

## Development

```bash
uv run pytest            # fast suite (live-network tests deselected by default)
uv run pytest -m live    # opt in to tests that hit real external APIs
```

The codebase is API-first and test-driven: no hardcoded biological facts, provenance as a first-class field, vertical slices verified end-to-end before breadth. A recurring lesson baked into the tests: **mock shapes must match the real client contracts** — several bugs hid behind fixtures that didn't, caught only by contract-reading review or live smoke.

---

## Consumes, doesn't compete

KatalistSeek treats the incumbents as **inputs**, not rivals: RetroRules/RetroPath (routes), RetroBioCat (biocatalytic precedent), Selenzyme (reaction→enzyme by similarity), ESP + SPEPP (substrate/promiscuity scores), CLEAN (EC), FuncFetch (literature). The sharpest contrast is BridgIT, which does the same reaction→enzyme bridge but *proxies the binding pocket in 2D* "because binding-site geometry is complex and mostly uncharacterised" — KatalistSeek reasons over the actual AlphaFold pocket where BridgIT approximates it away.

---

## License

[MIT](LICENSE).
