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
from typing import Callable
from fastapi import Depends, Header, HTTPException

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


# ---- token verifier seam -------------------------------------------------
def _firebase_verify(authorization: str | None) -> dict:
    if not authorization or not authorization.startswith("Bearer "):
        raise HTTPException(401, "sign in required")
    token = authorization.split(" ", 1)[1]
    from firebase_admin import auth as fb_auth   # imported lazily so dev/tests need no firebase init
    try:
        decoded = fb_auth.verify_id_token(token)
    except Exception:
        raise HTTPException(401, "invalid or expired sign-in")
    return {"uid": decoded["uid"], "email": decoded.get("email")}


def _noop_verify(authorization: str | None) -> dict:
    return {"uid": "local-dev", "email": None}


def get_token_verifier() -> Callable[[str | None], dict]:
    """FastAPI dependency provider. Returns the verify() callable. Overridable in tests via
    app.dependency_overrides. When KS_REQUIRE_AUTH is unset/0, auth is a no-op (local dev)."""
    return _firebase_verify if os.environ.get("KS_REQUIRE_AUTH") in ("1", "true", "yes") else _noop_verify


# ---- quota store singleton ----------------------------------------------
_STORE: QuotaStore | None = None


def get_quota_store() -> QuotaStore:
    """FastAPI dependency provider (singleton). Firestore in prod (Task 3), Memory otherwise."""
    global _STORE
    if _STORE is None:
        _STORE = _build_store()
    return _STORE


class FirestoreQuotaStore(QuotaStore):
    """Durable per-user counters in Firestore `users/{uid}` (field `quota.{button_type}`).
    Increments run in a transaction so two concurrent clicks can't both slip past LIMIT.
    Writes go through the Admin SDK (bypasses security rules) — the client can never inflate its
    own counter (firestore.rules denies client writes)."""
    def __init__(self, client=None):
        # Build the firestore.Client() LAZILY (on first counter access) rather than at construction.
        # get_quota_store() resolves as a FastAPI dependency BEFORE the token verifier runs, so an
        # unauthenticated request would otherwise construct the client (needs Application Default
        # Credentials) and 500 before the verifier could 401. Deferring keeps unauthenticated
        # requests off Firestore entirely — they 401 cleanly, and a Firestore/ADC hiccup never turns
        # a 401 into a 500. An injected client (tests) is used as-is.
        self._db = client

    def _client(self):
        if self._db is None:
            from google.cloud import firestore
            # KS_FIRESTORE_DATABASE targets a NAMED database (this project's is "katalistseek", not
            # the conventional "(default)"); unset -> the SDK's default database.
            db_name = os.environ.get("KS_FIRESTORE_DATABASE")
            self._db = firestore.Client(database=db_name) if db_name else firestore.Client()
        return self._db

    def try_consume(self, uid: str, button_type: str, email: str | None = None) -> ConsumeResult:
        _check_button(button_type)
        from google.cloud import firestore
        db = self._client()
        ref = db.collection("users").document(uid)

        @firestore.transactional
        def _txn(txn):
            snap = ref.get(transaction=txn)
            data = snap.to_dict() or {}
            quota = dict(data.get("quota") or {})
            used = int(quota.get(button_type, 0))
            if used >= LIMIT:
                return ConsumeResult(False, used, LIMIT)
            quota[button_type] = used + 1
            payload = {"quota": quota}
            if not snap.exists:
                payload["email"] = email
                payload["createdAt"] = firestore.SERVER_TIMESTAMP
            txn.set(ref, payload, merge=True)
            return ConsumeResult(True, used + 1, LIMIT)

        return _txn(db.transaction())

    def usage(self, uid: str) -> dict:
        snap = self._client().collection("users").document(uid).get()
        quota = (snap.to_dict() or {}).get("quota") or {}
        return {b: int(quota.get(b, 0)) for b in sorted(BUTTON_TYPES)}


def _build_store() -> QuotaStore:
    """Firestore in prod (KS_REQUIRE_AUTH set), Memory otherwise. Firestore uses Application
    Default Credentials — GOOGLE_APPLICATION_CREDENTIALS locally, or Cloud Run's runtime SA."""
    if os.environ.get("KS_REQUIRE_AUTH") in ("1", "true", "yes"):
        return FirestoreQuotaStore()
    return MemoryQuotaStore()


def record_feedback(text: str, email: str | None, page: str | None) -> bool:
    """Append one user-feedback note to the Firestore `feedback` collection via the Admin SDK.
    Prod only (KS_REQUIRE_AUTH); in local dev (no Firestore) it's a no-op that returns False so the
    caller can still answer 200. Text is capped so a doc can't blow the 1 MiB limit."""
    if os.environ.get("KS_REQUIRE_AUTH") not in ("1", "true", "yes"):
        return False
    from google.cloud import firestore
    db_name = os.environ.get("KS_FIRESTORE_DATABASE")
    db = firestore.Client(database=db_name) if db_name else firestore.Client()
    db.collection("feedback").add({
        "text": (text or "")[:5000],
        "email": email or None,
        "page": (page or "")[:120] or None,
        "at": firestore.SERVER_TIMESTAMP,
    })
    return True


# ---- FastAPI dependencies ------------------------------------------------
def require_quota(button_type: str):
    _check_button(button_type)

    def dep(authorization: str | None = Header(None),
            verify: Callable = Depends(get_token_verifier),
            store: QuotaStore = Depends(get_quota_store)) -> str:
        claims = verify(authorization)
        res = store.try_consume(claims["uid"], button_type, email=claims.get("email"))
        if not res.ok:
            raise HTTPException(402, f"You've used your {LIMIT} free tries for this feature.")
        return claims["uid"]
    return dep


def require_user(authorization: str | None = Header(None),
                 verify: Callable = Depends(get_token_verifier)) -> dict:
    return verify(authorization)
