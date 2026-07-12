# KatalistSeek

**A grounded, provenance-tagged, interrogable reasoning layer over fragmented enzyme/reaction databases.**

KatalistSeek helps a synthetic biologist answer *"how do I make this molecule, and which enzyme could catalyse the step?"* — collapsing days of manual cross-referencing into minutes. It **retrieves and reasons; it does not predict.** The differentiator is not a new model: generators (RetroRules, RetroBioCat, Selenzyme) and predictors (ESP, SPEPP) already exist and are strong. KatalistSeek **consumes them as tools** and adds the missing layer: **mechanistic reasoning with citations, confidence grading, and honest refusal.**

Every biological claim it surfaces carries a **provenance handle** — the exact tool call and record that produced it — so a claim is only ever as strong as its source.

---

## THE ONE RULE

> **Never emit an EC number, accession, or catalytic residue that was not returned by a live database call.** No identifier from model recall — ever.

If retrieval fails, the correct behaviour is to say *"retrieval failed"* and stop, not to backfill from memory. This is the project's non-negotiable design constraint, and it is what makes the output trustworthy enough to act on. Model reasoning is always **advisory over grounded data** — it ranks, explains, and grades confidence, but it can never invent an identifier.

---

## What it does

Two modes share one grounded reasoning core:

- **Mode 1 — "How do I make [target]?"** (shipped): resolve the molecule → check it's a natural product → find grounded producing reactions (Rhea) → recover candidate enzymes (EC + UniProt) → expand by homology (BLAST) → reason about pocket fit.
- **Discovery — novel molecules not in any reaction DB** (shipped): bridge a novel target to a documented structural analog (COCONUT + Rhea membership, MCS-gated) → surrogate enzymes → two-stage reasoning (chemistry triage, then binding-pocket structural transfer) → cited, confidence-graded hypotheses. This is the moat: grounded *mechanistic* reasoning about whether an enzyme could accept a **non-native** substrate, exactly where promiscuity predictors go near-random.

### The five pages

| Page | What it gives you |
|------|-------------------|
| **Start here** | Orientation + how to read each page. |
| **Mode 1 — grounded candidates** | Target → SMILES (PubChem) → natural-product gate (COCONUT) → grounded producing reactions (Rhea) → EC + UniProt enzyme candidates, each provenance-tagged; optional relevance ranking. |
| **Homologue expansion (BLAST)** | One Swiss-Prot BLAST per relevant reaction. For a coherent ortholog family (≥6 members ≥50% identity), a shared Clustal-Omega alignment powers a **conservation popover** (see where orthologs diverge at the binding residues) and a **per-ortholog measured pocket-descriptor table** (fpocket volume/hydrophobicity/polarity/druggability, anchored at the same pocket across species). |
| **Discovery — novel-molecule routes** | Novel target → analog bridge → grounded/possible/impossible buckets → per-analog reasoned enzyme hypotheses with directional Δ and measured pocket geometry. |
| **Pocket / fit-discrimination** | AlphaFold pocket residues per EC, tier-labelled (grounded UniProt annotations → homology-transferred), with measured fpocket geometry. |

### Honesty is a feature

- Every output is labelled **grounded** / **inferred-by-homology** / **unknown**.
- Substrate-scope claims are **cited hypotheses**, never facts. Any thermodynamic/FBA number is a *ceiling*, not a prediction.
- Predictor scores are treated as **weak, clearly-labelled signals** — they train on skewed data (negatives are rarely published) and are least reliable on truly novel enzymes/substrates, exactly the regime KatalistSeek targets. Structure-first pocket reasoning is the independent evidence.
- **Refusal is reasoned, never bare.** A xenobiotic with no biosynthetic precursor gets an explained *"not natural → no route"*, not a fabricated answer.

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

### Web app (Streamlit)

```bash
uv run streamlit run app.py
```

Opens the multipage UI. Options (target molecule, reasoning backend) live in the header; heavy work (BLAST, discovery, alignments, fpocket) runs in background jobs so the UI stays responsive across page switches. The logic core runs without the UI — a UI bug can never block the core.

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

- **Money shot — naringenin:** recovers chalcone isomerase from a live call, then ranks the CHI-fold family — Type I isomerases high, fold-homologues without the activity flagged low on substrate-fit despite fold conservation. Proves *conservation ≠ activity*.
- **Honesty control — ethyl 4-oxocyclohexanecarboxylate** (the molecule that broke an earlier tool): `natural: False` → refuses to invent a precursor.
- **Discovery — pinocembrin** (novel, no Rhea match): bridges to naringenin as an analog and reasons about CHI pocket acceptance.

> Provenance discipline is scored: an earlier version, run on naringenin, once confidently recommended an accession that is actually a *methionine aminopeptidase* — the exact failure THE ONE RULE exists to prevent.

---

## Architecture

```
name → SMILES (PubChem)
  → natural-product gate (COCONUT)        # xenobiotic → stop and say so
  → producing reactions (Rhea)            # specific-compound match, not superclass
  → EC + UniProt enzyme candidates        # every record provenance-tagged
  → homologue expansion (BLAST, per reaction)
  → fit-discrimination: AlphaFold pocket + binding residues
      → reason "would this pocket accept this substrate, and why"
  → conversational interrogation over the grounded dossier
```

Each external resource is wrapped in one thin, testable client (`katalistseek/clients/`: PubChem, COCONUT, Rhea, UniProt, AlphaFold, BLAST, Clustal-Omega, ChEBI, fpocket). Retrieval always returns **data + a provenance handle**, and fails loudly rather than silently guessing. Reasoning and orchestration live in `katalistseek/core/`; the Streamlit views in `katalistseek/views/`.

**Repo map:** a [graphify](https://pypi.org/project/graphifyy/) knowledge graph of the codebase lives in `graphify-out/` — start at `graphify-out/GRAPH_REPORT.md` for the module clusters and core loops.

---

## Development

```bash
uv run pytest            # fast suite (live-network tests deselected by default)
uv run pytest -m live    # opt in to tests that hit real external APIs
```

The codebase is API-first and test-driven: no hardcoded biological facts, provenance as a first-class field, vertical slices verified end-to-end before breadth.

---

## Consumes, doesn't compete

KatalistSeek treats the incumbents as **inputs**, not rivals: RetroRules/RetroPath (routes), RetroBioCat (biocatalytic precedent), Selenzyme (reaction→enzyme by similarity), ESP + SPEPP (substrate/promiscuity scores), CLEAN (EC), FuncFetch (literature). The sharpest contrast is BridgIT, which does the same reaction→enzyme bridge but *proxies the binding pocket in 2D* "because binding-site geometry is complex and mostly uncharacterised" — KatalistSeek reasons over the actual AlphaFold pocket where BridgIT approximates it away.

---

## License

[MIT](LICENSE).
