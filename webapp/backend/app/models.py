"""Pydantic response models = the typed half of API_CONTRACT.md. Keeping them here gives the
FastAPI app automatic /docs, request validation, and a schema the frontend's TypeScript types
are generated from (see frontend/README — `openapi-typescript`). Shapes match what the
katalistseek core already returns via serialize.py, so the adapters in api.py are thin."""
from __future__ import annotations
from typing import Any, Literal, Optional
from pydantic import BaseModel

Grounding = Literal["grounded", "inferred", "unknown"]


class Provenance(BaseModel):
    source: str
    record_id: Optional[str] = None
    url: Optional[str] = None
    retrieved_at: Optional[str] = None


class Claim(BaseModel):
    value: Any
    grounding: Grounding = "grounded"
    provenance: Optional[Provenance] = None


class NaturalSignal(BaseModel):
    label: str
    color: str = ""          # core emits no colour; api.py derives it from `label`
    organisms: list[str] = []


class ResolveResponse(BaseModel):
    target: str
    grounded: bool
    message: str = ""
    smiles: Optional[Claim] = None
    natural_signal: Optional[NaturalSignal] = None
    np_note: Optional[str] = None


class Candidate(BaseModel):
    rhea_id: Optional[str] = None
    reaction_equation: Optional[str] = None
    rhea_url: Optional[str] = None
    protein_name: Optional[str] = None
    organism: Optional[str] = None
    # Retrieval-provenance tag from the core: "rhea-reaction" | "ec" | "homology".
    # This is the candidate's *how-we-found-it* label, distinct from the per-Claim
    # grounded/inferred/unknown badge (which lives on `accession`/`ec`). Kept as a free
    # string so the API forwards exactly what the core returned (THE ONE RULE).
    grounding: Optional[str] = None
    reviewed: Optional[bool] = None
    accession: Optional[Claim] = None
    ec: Optional[Claim] = None


class EnzymelessReaction(BaseModel):
    rhea_id: Optional[str] = None
    equation: Optional[str] = None
    rhea_url: Optional[str] = None
    ec: Optional[Claim] = None


class Mode1Response(ResolveResponse):
    candidates: list[Candidate] = []
    enzymeless_reactions: list[EnzymelessReaction] = []


class NameRequest(BaseModel):
    name: str
    smiles: str | None = None
    label: str | None = None


class ReasonRequest(BaseModel):
    name: str
    backend: Literal["local", "cloud"] = "local"
    smiles: str | None = None
    label: str | None = None


class JobCreated(BaseModel):
    job_id: str


class JobStatus(BaseModel):
    job_id: str
    status: Literal["running", "done", "error"]
    kind: str
    progress: Optional[str] = None
    result: Any = None
    error: Optional[str] = None


class CacheStatus(BaseModel):
    entries: int
    bytes: int


class ErrorBody(BaseModel):
    code: str
    message: str


class ErrorResponse(BaseModel):
    error: ErrorBody
