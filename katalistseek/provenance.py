"""The provenance keystone. A grounded Claim cannot exist without a Provenance
handle -- THE ONE RULE made mechanical, enforced by Claim's constructor."""
from __future__ import annotations
from dataclasses import dataclass
from datetime import datetime, timezone
from typing import Any

LABELS = ("grounded", "inferred", "unknown")


def now_iso() -> str:
    """Current UTC time, ISO-8601. Stamped onto a Provenance at fetch time."""
    return datetime.now(timezone.utc).isoformat()


@dataclass(frozen=True)
class Provenance:
    """A handle to the exact record that produced a fact."""
    source: str        # "PubChem" | "Rhea" | "UniProt" | "COCONUT" | ...
    record_id: str     # "CID:932" | "RHEA:10024" | "P41088"
    url: str           # resolvable, clickable
    retrieved_at: str  # ISO-8601 UTC, from now_iso()

    def to_dict(self) -> dict:
        return {"source": self.source, "record_id": self.record_id,
                "url": self.url, "retrieved_at": self.retrieved_at}


@dataclass(frozen=True)
class Claim:
    """One surfaced fact + how we know it. grounded => provenance is mandatory."""
    value: Any
    label: str
    provenance: Provenance | None = None

    def __post_init__(self):
        if self.label not in LABELS:
            raise ValueError(f"label must be one of {LABELS}, got {self.label!r}")
        if self.label == "grounded" and self.provenance is None:
            raise ValueError("a grounded Claim requires a Provenance handle (THE ONE RULE)")

    def to_dict(self) -> dict:
        return {"value": self.value, "label": self.label,
                "provenance": self.provenance.to_dict() if self.provenance else None}
