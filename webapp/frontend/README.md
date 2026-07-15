# KatalistSeek frontend

The HTML/React UI. It talks to the FastAPI backend through **one file** — `src/api.js` — whose
response shapes are fixed by `../API_CONTRACT.md`. The UI runs in two modes with no code change:

- **MOCK (default):** `api.js` returns built-in sample fixtures. The app renders with zero
  backend — this is how it opens in the design tool and offline. Good for building UI.
- **LIVE:** point it at the running API and every call hits the real grounded core:
  ```js
  // in the app's componentDidMount (see KatalistSeek.dc.html), uncomment:
  api.configure({ baseUrl: 'http://localhost:8000/api/v1' });
  ```
  The header badge flips from amber **"Sample data"** to green **"Live · grounded"** so you can
  always see which mode you're in.

## What's here now
```
webapp/
  API_CONTRACT.md            the binding contract (read this first)
  backend/                   FastAPI (see backend/README.md)
  frontend/
    src/api.js               the typed fetch client + mock fixtures + job polling
    README.md                this file
../KatalistSeek.dc.html      the app UI (project root) — data-driven, imports src/api.js
```

## Page status
- **Start** — live (reads `GET /guide`).
- **Mode 1** — fully live: resolve + dossier (`POST /mode1/run`), grounding/refusal banners,
  target panel, reaction grouping, and the relevance job (`POST /jobs/rank` → poll) with
  loading / empty / error / auto-rank states. This is the reference pattern for the rest.
- **Homologues · Discovery · Pocket · Enzyme scope** — placeholder panels that read the same
  client; being bound to `POST /jobs/blast`, `/jobs/discovery`, `/jobs/pocket`, and the enzyme
  endpoints next, following the Mode 1 pattern. The full visual layout for each already exists
  in the design reference (`KatalistSeek Mode 1.dc.html`) and the 3D pocket viewer is proven
  (`repo-changes/katalistseek/views/pocket3d.py`).

## The job pattern (copy this for each remaining page)
```js
const { job_id } = await api.startBlast({ seed_accession: 'P28012', ec: '5.5.1.6' });
const result = await api.pollUntilDone(job_id, (label) => setProgress(label));
// render result …  (on throw -> show the error banner; THE ONE RULE: say so and stop)
```

## Run
- **Now:** open `KatalistSeek.dc.html` — it runs in MOCK mode immediately.
- **Against the backend:** start the API (`backend/README.md`), set `baseUrl` as above, reload.

## Deploy
Two clean options for the "deployed eventually" goal:

1. **Ship the single file.** The app is self-contained HTML — bundle it to one offline file and
   host it as a static asset (any CDN / static host), pointed at your hosted API's base URL.
2. **Port to a Vite + React + TS project** if you want the full toolchain (HMR, `openapi-typescript`
   types generated from the backend's `/openapi.json`, code-splitting). The migration is
   mechanical: `src/api.js` moves in unchanged; each page's `renderVals()` block becomes a React
   component; the inline styles carry over as-is. The contract and backend don't change.

Either way the backend stays the same and CORS is controlled by `KS_ALLOWED_ORIGINS`.
