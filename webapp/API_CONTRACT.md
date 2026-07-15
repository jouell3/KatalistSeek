# KatalistSeek Web API — contract v1

The single source of truth binding the FastAPI backend to the React frontend. Both sides are
built against these shapes; nothing else crosses the boundary. **THE ONE RULE still holds end
to end** — the API only ever forwards what the grounded `katalistseek` core returned, and every
identifier carries its provenance object.

Base URL: `/api/v1`. All responses are JSON. All errors use the envelope in §Errors.

---

## Sync vs. job endpoints

Two kinds of work, mirroring the Streamlit app:

- **Sync** — fast, single grounded call. Returns the payload directly. (`resolve`, Mode 1 run,
  enzyme search, pocket read, literature.)
- **Job** — slow / model-backed / multi-call background work. Returns `{ "job_id" }`; the client
  polls `GET /jobs/{job_id}` until `status` is `done` or `error`. (relevance ranking, homologue
  BLAST + family analysis, discovery survey, per-reaction opinions, pocket-fit.)

### `GET /jobs/{job_id}`
```jsonc
{
  "job_id": "b2c1…",
  "status": "running",          // "running" | "done" | "error"
  "kind": "blast",              // which worker; echoes the create call
  "progress": "Searching Swiss-Prot…",  // optional human label, may be null
  "result": null,               // the endpoint-specific payload when status="done", else null
  "error": null                 // message string when status="error", else null
}
```
Poll interval: client uses 1.5s. Jobs are retained ~30 min after completion, then GC'd.

---

## Shared shapes

### Provenance  (every grounded fact carries one)
```jsonc
{ "source": "PubChem", "record_id": "CID 932",
  "url": "https://pubchem.ncbi.nlm.nih.gov/compound/932", "retrieved_at": "2026-07-15T10:22:01Z" }
```

### Claim<T>  (a value + how we know it)
```jsonc
{ "value": "5.5.1.6", "grounding": "grounded", "provenance": { …Provenance } }
```
`grounding` ∈ `"grounded"` | `"inferred"` | `"unknown"` — the badge colour is derived from this
on the frontend (grounded=green, inferred=amber, unknown=gray). Never invented server-side.

---

## Endpoints

### 1. `POST /resolve`   (sync) — molecule → structure + NP gate
Request: `{ "name": "naringenin" }`
```jsonc
{
  "target": "naringenin",
  "grounded": true,
  "message": "Resolved via PubChem; gated by COCONUT; 3 producing reactions, 7 candidate enzymes.",
  "smiles": { …Claim<string> },
  "natural_signal": { "label": "natural", "color": "#1a7f37",
                      "organisms": ["Citrus × paradisi", "Prunus persica"] },
  "np_note": "Has a biosynthetic precursor; a route search is warranted."
}
```
`grounded:false` → `message` explains why; all structure fields null. Frontend shows the refusal
banner and stops (never fills the gap).

### 2. `POST /mode1/run`   (sync) — grounded candidate dossier
Request: `{ "name": "naringenin" }`
Returns the full dossier — same object `serialize.dossier_to_dict` produces today:
```jsonc
{
  "target": "naringenin",
  "grounded": true,
  "message": "…",
  "smiles": { …Claim<string> },
  "natural_signal": { …as /resolve },
  "np_note": "…",
  "candidates": [
    { "rhea_id": "RHEA:44848", "reaction_equation": "(2S)-naringenin chalcone = (2S)-naringenin",
      "rhea_url": "https://www.rhea-db.org/rhea/44848",
      "protein_name": "Chalcone--flavonoid isomerase 1", "organism": "Medicago sativa",
      "grounding": "grounded", "reviewed": true,
      "accession": { …Claim<string> }, "ec": { …Claim<string> } }
  ],
  "enzymeless_reactions": [
    { "rhea_id": "RHEA:71007", "equation": "a chalcone + [reduced NADPH] = a flavanone + NADP+",
      "rhea_url": "…", "ec": { …Claim<string> } }
  ]
}
```
Frontend groups `candidates` by `rhea_id` into reaction cards (exactly as `mode1.py` does).

### 3. `POST /jobs/rank`   (job) → result = ranked reactions
Request: `{ "name": "naringenin", "backend": "local" }`  (`"local"` | `"cloud"`)
`result`:
```jsonc
{
  "ranking_error": null,
  "reactions": [
    { "relevance": { "tier": "on-pathway", "role": "committed ring-closure step",
                     "rationale": "The terminal, target-forming step…",
                     "reasoning": { "model": "llama3.1:8b" } },
      "members": [ { …candidate }, … ] }     // same candidate shape as /mode1/run
  ]
}
```
`tier` ∈ `"on-pathway"` | `"peripheral"` | `"incidental"` | `"unclear"`. Advisory only — never
alters the grounded identifiers inside `members`.

### 4. `POST /jobs/blast`   (job) — homologue expansion for one reaction/enzyme
Request: `{ "seed_accession": "P28012", "ec": "5.5.1.6", "rhea_id": "RHEA:44848" }`
`result`:
```jsonc
{
  "hits": [ { "accession": "P28012", "reviewed": true, "identity": 100.0, "evalue": "0.0e+00",
              "protein_name": "Chalcone--flavonoid isomerase 1", "organism": "Medicago sativa" } ],
  "family": {                       // null when no coherent family (≥6 members ≥50% id)
    "alignment_url": "…/clustalo/…", 
    "conserved_columns": [ { "seed_residue": "T48",
        "rows": [ { "organism": "M. sativa", "window": "FVA[T]GIY" } ] } ],
    "descriptors": [ { "organism": "M. sativa", "is_seed": true, "volume": 612.4,
        "hydrophobicity": 28.1, "polarity": 14.6, "druggability": 0.82, "anchored": "4/4" } ],
    "interpretation": { "model": "llama3.1:8b", "what_it_means": "…", "what_family_shows": "…",
        "where_to_look": "…" },     // advisory; null if not requested/failed
    "substrate_scope": [ { "organism": "M. sativa", "is_seed": true, "relation": "seed",
        "reaction": "naringenin chalcone = naringenin", "ec": "5.5.1.6" } ]
  }
}
```

### 5. `POST /jobs/discovery`   (job) — novel-molecule route survey
Request: `{ "name": "pinocembrin", "max_analogues": 25, "backend": "local" }`
`result` mirrors `discovery_survey_worker`: `{ "refused", "message", "section1": [cards], "section2": [tiles] }`.
Per-reaction follow-ups are their own jobs, keyed like the Streamlit app:
- `POST /jobs/discovery/opinion`  `{ "analog_smiles", "rhea_id", "backend" }`
- `POST /jobs/discovery/precursor` `{ … }`
- `POST /jobs/discovery/pocket-fit` `{ … }`
See §Discovery detail below (kept out of the top table for brevity).

### 6. `POST /jobs/pocket`   (job) — representative pocket per EC class
Request: `{ "name": "naringenin" }`  (needs a prior /mode1/run for the same target)
`result`: `[ { "ec", "protein_name", "members": […], "pocket": {
   "tier", "structure": { "provenance" }, "template_accession",
   "residues": [ { "position": 48, "amino_acid": "Thr", "role": "binding", "plddt": 94.1,
                  "tier": "grounded", "residue": { "label", "provenance" } } ],
   "note" } } ]`
The **3D viewer** reads `template_accession` (or the structure provenance) and fetches the
AlphaFold model client-side — the backend does not proxy the PDB.

### 7. `GET /enzyme/search?q=…`   (sync) — Mode 2 search
`{ "candidates": [ { "accession": {…Claim}, "protein_name", "ec": {…Claim|null},
                    "organism", "reviewed" } ] }`  — empty array = no reviewed match.

### 8. `GET /enzyme/{accession}`   (sync) — Mode 2 dossier
`{ "accession", "protein_name", "organism", "ec", "sequence_length", "reviewed",
   "reactions": [ { "equation", "rhea_id" } ] }`
Its family analysis reuses `POST /jobs/blast` with `seed_accession = accession`.

### 9. `GET /literature?q=…&keywords=…`   (sync) — Europe PMC
`{ "total": 42, "results": [ { "title", "authors", "journal", "year", "url",
                              "open_access": true, "abstract": "…"|null } ] }`

### 10. `GET /guide`   (sync) — Start-page content (from `katalistseek.guide`)
`{ "tagline", "one_rule", "sources": [ { "name", "url", "provides" } ],
   "pages": [ { "title", "purpose", "info", "sources": [], "reasoning" } ],
   "badges": [ { "label", "color", "meaning" } ] }`

### 11. `GET /cache` · `DELETE /cache`   (sync) — HTTP cache status / clear
`{ "entries": 128, "bytes": 13002342 }`  ·  DELETE returns the same after clearing.

---

## Errors
```jsonc
{ "error": { "code": "upstream_unavailable", "message": "UniProt returned 503; try again." } }
```
HTTP status: 400 bad request · 404 not found · 502 upstream (a grounded DB failed — surfaced
loudly, never masked) · 500 internal. A grounded *refusal* (molecule can't be resolved) is **not**
an error — it's a 200 with `grounded:false`, so the UI can show the honest refusal banner.

---

## Notes
- **CORS:** dev allows `http://localhost:5173` (Vite). Set `KS_ALLOWED_ORIGINS` in prod.
- **No LLM in the transport:** ranking/interpretation/opinions run inside the core workers; the
  API just relays their advisory output with the `reasoning.model` tag intact.
- **Backend selection:** any endpoint that reasons takes `"backend": "local"|"cloud"`, default
  `"local"` (free). Same semantics as the Streamlit toggle.
