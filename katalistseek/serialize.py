"""Serialize a Mode-1 dossier (holding Claim/Provenance objects) into plain,
JSON-able dicts. This is the boundary the UI and any future HTTP API render --
neither should ever touch a Claim object directly."""
from __future__ import annotations
import dataclasses
from .provenance import Claim, Provenance
from .core.pocket import Pocket, PocketResidue, PocketGeometry


def _convert(obj):
    if isinstance(obj, (Claim, Provenance, Pocket, PocketResidue, PocketGeometry)):
        # to_dict() may still nest Claim/Provenance objects -> recurse (idempotent on plain dicts)
        return _convert(obj.to_dict())
    if isinstance(obj, dict):
        return {k: _convert(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [_convert(v) for v in obj]
    # Frozen dataclasses (e.g. Transformation, AnalogueTransformation): convert
    # field-by-field so nested Claim/Provenance objects still route through to_dict().
    # Do NOT use dataclasses.asdict here — it deep-converts recursively and would
    # bypass Claim.to_dict(), losing the provenance contract.
    if dataclasses.is_dataclass(obj) and not isinstance(obj, type):
        return {f.name: _convert(getattr(obj, f.name)) for f in dataclasses.fields(obj)}
    return obj


def dossier_to_dict(dossier: dict) -> dict:
    """Deep-convert a run_mode1 result so no Claim/Provenance objects remain."""
    return _convert(dossier)


def homologues_to_dict(hits: list) -> list:
    """Deep-convert a homologue hit list so the UI sees only plain dicts."""
    return _convert(hits)


def analogues_to_dict(items: list) -> list:
    """Deep-convert AnalogueTransformation records so the UI sees only plain dicts."""
    return _convert(items)


def pocket_to_dict(pocket) -> dict:
    """Serialize one Pocket to plain JSON-able dicts for the UI/job result."""
    return _convert(pocket)


def ranked_to_dict(ranked: dict) -> dict:
    """Deep-convert a rank_candidates result so the UI/job sees only plain dicts."""
    return _convert(ranked)


def discovery_to_dict(result: dict) -> dict:
    """Deep-convert a run_discovery result so the UI/job sees only plain dicts."""
    return _convert(result)
