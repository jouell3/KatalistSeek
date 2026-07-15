# KatalistSeek backend (FastAPI)

Wraps the existing `katalistseek` core as a JSON API. No core file is modified — every route
calls the same function the Streamlit views call (see `app/api.py`, marked `# CORE:`).

## Layout
```
backend/
  app/
    main.py     FastAPI app, CORS, error envelope
    api.py      routes -> katalistseek core  (the only file to reconcile with your branch)
    jobs.py     in-process background-job registry (POST create -> poll GET /jobs/{id})
    models.py   pydantic response models = the typed contract
  requirements.txt
```

## Run (dev)
```bash
cd webapp/backend
uv venv && source .venv/bin/activate
uv pip install -r requirements.txt
uv pip install -e /path/to/KatalistSeek        # so `import katalistseek` works
uv run uvicorn app.main:app --reload --port 8000
```
Open http://localhost:8000/docs for the live, auto-generated API explorer.

## The one file to reconcile: `app/api.py`
It's written against the current Streamlit views' imports. Before it runs clean, confirm these
against your branch (each is marked `# CORE:` in the file) and fix in `api.py` only — the
contract and frontend never change:

- `katalistseek.core.modes.run_mode1(name) -> raw dossier`
- `katalistseek.serialize.dossier_to_dict(raw) -> dict`  (the Mode 1 shape)
- `katalistseek.workers.rank_worker / pocket_worker / discovery_survey_worker / homologue_worker`
  — and the **job-handle interface** they expect (`_Handle` in api.py adapts `set_progress` /
  `set_result`; add any other methods your workers call).
- `katalistseek.clients.uniprot.resolve_accession / entry_summary / search_enzymes /
  catalytic_reactions`
- `katalistseek.clients.europepmc.search(query, keywords)`
- `katalistseek.http.cache_status() / clear_http_cache()`
- `katalistseek.guide.TAGLINE / ONE_RULE / SOURCES / PAGES / BADGES`

## Jobs model
`jobs.py` is a single-process thread pool — right for a local tool and an early deployment. If
you later need multiple workers or restart-persistence, swap it for Celery/RQ + Redis; the
`POST /jobs/* -> {job_id}` + `GET /jobs/{id}` contract stays identical, so the frontend is
unaffected.

## Deploy
`uvicorn app.main:app` behind any ASGI host (Fly, Render, a container). Set
`KS_ALLOWED_ORIGINS=https://your-frontend` for CORS. The frontend is static files — host
anywhere and point it at this API's base URL (see `frontend/README.md`).
