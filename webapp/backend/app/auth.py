"""Auth + quota for the hosted deployment. Additive: the `katalistseek` core and the local dev
workflow are untouched (when KS_REQUIRE_AUTH is unset the FastAPI dependencies are no-ops).

Two seams so the gate is trivially testable without Firebase:
  • a token *verifier*  (Firebase ID token -> uid)  — faked in tests
  • a *quota store*     (per-uid, per-button counters) — MemoryQuotaStore in tests/dev, Firestore in prod
"""
from __future__ import annotations
import os
import threading
from abc import ABC, abstractmethod
from dataclasses import dataclass

LIMIT = 2
BUTTON_TYPES = frozenset({"rank", "pocketRank", "interpretation", "discoveryReason"})


@dataclass
class ConsumeResult:
    ok: bool
    used: int
    limit: int


def _check_button(button_type: str) -> None:
    if button_type not in BUTTON_TYPES:
        raise ValueError(f"unknown button_type {button_type!r} (expected one of {sorted(BUTTON_TYPES)})")


class QuotaStore(ABC):
    @abstractmethod
    def try_consume(self, uid: str, button_type: str, email: str | None = None) -> ConsumeResult:
        """Atomically: if used < LIMIT, increment and return ok=True; else ok=False. Never exceeds LIMIT."""

    @abstractmethod
    def usage(self, uid: str) -> dict:
        """Return {button_type: used} for every BUTTON_TYPE (missing -> 0)."""


class MemoryQuotaStore(QuotaStore):
    """Process-local counters. Right for local dev and unit tests; NOT for multi-process prod."""
    def __init__(self) -> None:
        self._lock = threading.Lock()
        self._counts: dict[str, dict[str, int]] = {}

    def try_consume(self, uid: str, button_type: str, email: str | None = None) -> ConsumeResult:
        _check_button(button_type)
        with self._lock:
            user = self._counts.setdefault(uid, {})
            used = user.get(button_type, 0)
            if used >= LIMIT:
                return ConsumeResult(False, used, LIMIT)
            user[button_type] = used + 1
            return ConsumeResult(True, used + 1, LIMIT)

    def usage(self, uid: str) -> dict:
        with self._lock:
            user = self._counts.get(uid, {})
            return {b: int(user.get(b, 0)) for b in sorted(BUTTON_TYPES)}
