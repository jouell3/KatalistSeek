"""KatalistSeek Web API — FastAPI entrypoint.

Run (dev):   uv run uvicorn app.main:app --reload --port 8000
Docs:        http://localhost:8000/docs   (auto-generated from the pydantic models)

This process wraps the existing `katalistseek` package unchanged — install it into the same
environment (see backend/README.md) so `from katalistseek…` resolves. No core file is modified;
the app only calls the same functions the Streamlit views call.
"""
from __future__ import annotations
import os
from fastapi import FastAPI, Request
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import JSONResponse
from fastapi.exceptions import HTTPException, RequestValidationError

from .api import router

# Persistent API-response cache (data/http_cache), same as the Streamlit app.py: immutable fetches
# (PubChem/Rhea/UniProt/AlphaFold/…) are served from disk so re-searching the same molecule or
# enzyme is fast. Model calls and stateful BLAST/Clustal jobs are excluded by the core. Always-on.
from katalistseek.http import enable_http_cache
enable_http_cache()

# Firebase Admin (prod only): needed for ID-token verification on the paid routes. Uses Application
# Default Credentials (GOOGLE_APPLICATION_CREDENTIALS locally, or Cloud Run's runtime service
# account). Local dev leaves KS_REQUIRE_AUTH unset, so we skip init entirely.
if os.environ.get("KS_REQUIRE_AUTH") in ("1", "true", "yes"):
    import firebase_admin
    if not firebase_admin._apps:
        firebase_admin.initialize_app()

app = FastAPI(title="KatalistSeek API", version="1.0.0",
              description="Grounded, provenance-tagged enzyme/reaction reasoning. "
                          "Retrieves and reasons — it does not predict.")

# CORS: Vite dev server by default; override with KS_ALLOWED_ORIGINS (comma-separated) in prod.
_origins = os.environ.get("KS_ALLOWED_ORIGINS", "http://localhost:5173").split(",")
app.add_middleware(CORSMiddleware, allow_origins=[o.strip() for o in _origins],
                   allow_methods=["*"], allow_headers=["*"])

app.include_router(router, prefix="/api/v1")


@app.get("/api/v1/health")
def health():
    return {"ok": True}


# ---- error envelope (matches API_CONTRACT.md §Errors) ----
def _err(code: str, message: str, status: int):
    return JSONResponse(status_code=status, content={"error": {"code": code, "message": message}})


@app.exception_handler(HTTPException)
def http_exc(_req: Request, exc: HTTPException):
    code = {400: "bad_request", 402: "payment_required", 404: "not_found",
            502: "upstream_unavailable"}.get(exc.status_code, "error")
    return _err(code, str(exc.detail), exc.status_code)


@app.exception_handler(RequestValidationError)
def validation_exc(_req: Request, exc: RequestValidationError):
    return _err("bad_request", "; ".join(e["msg"] for e in exc.errors()), 400)


@app.exception_handler(Exception)
def unhandled(_req: Request, exc: Exception):
    # Fail loud: surface the class + message rather than a blank 500 (THE ONE RULE: say so).
    return _err("internal", f"{type(exc).__name__}: {exc}", 500)
