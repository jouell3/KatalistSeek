import pytest
from webapp.backend.app.auth import (
    LIMIT, BUTTON_TYPES, ConsumeResult, MemoryQuotaStore,
)


def test_limit_is_two():
    assert LIMIT == 2


def test_button_types_exact():
    assert BUTTON_TYPES == {"rank", "pocketRank", "interpretation", "discoveryReason"}


def test_memory_store_allows_up_to_limit_then_blocks():
    s = MemoryQuotaStore()
    r1 = s.try_consume("uid-a", "rank")
    r2 = s.try_consume("uid-a", "rank")
    r3 = s.try_consume("uid-a", "rank")
    assert (r1.ok, r1.used) == (True, 1)
    assert (r2.ok, r2.used) == (True, 2)
    assert (r3.ok, r3.used, r3.limit) == (False, 2, 2)


def test_memory_store_button_types_independent():
    s = MemoryQuotaStore()
    s.try_consume("uid-a", "rank")
    s.try_consume("uid-a", "rank")
    # different button still has full allowance
    assert s.try_consume("uid-a", "interpretation").ok is True


def test_memory_store_users_independent():
    s = MemoryQuotaStore()
    s.try_consume("uid-a", "rank")
    s.try_consume("uid-a", "rank")
    assert s.try_consume("uid-b", "rank").ok is True


def test_usage_reports_all_button_types_zeroed():
    s = MemoryQuotaStore()
    s.try_consume("uid-a", "rank")
    u = s.usage("uid-a")
    assert u == {"rank": 1, "pocketRank": 0, "interpretation": 0, "discoveryReason": 0}


def test_unknown_button_type_raises():
    s = MemoryQuotaStore()
    with pytest.raises(ValueError):
        s.try_consume("uid-a", "not-a-button")


from fastapi.testclient import TestClient


def _client_with_fakes(uid="uid-x", email="x@gmail.com"):
    """Build the app with the auth seams overridden: a fake verifier that trusts a header
    'X-Test-Uid' and a fresh MemoryQuotaStore, so no Firebase is needed."""
    from webapp.backend.app.main import app
    from webapp.backend.app import auth

    store = MemoryQuotaStore()

    def fake_verifier():
        def verify(authorization):
            if not authorization:
                from fastapi import HTTPException
                raise HTTPException(401, "sign in required")
            # token is the uid, for tests
            token = authorization.replace("Bearer ", "")
            return {"uid": token, "email": f"{token}@gmail.com"}
        return verify

    app.dependency_overrides[auth.get_token_verifier] = fake_verifier
    app.dependency_overrides[auth.get_quota_store] = lambda: store
    return TestClient(app), store


def test_paid_route_401_without_token():
    client, _ = _client_with_fakes()
    r = client.post("/api/v1/jobs/interpretation", json={"table_rows": [{"a": 1}]})
    assert r.status_code == 401
    from webapp.backend.app.main import app
    app.dependency_overrides.clear()


def test_paid_route_402_after_two_calls():
    client, _ = _client_with_fakes()
    hdr = {"Authorization": "Bearer uid-1"}
    body = {"table_rows": [{"a": 1}], "context": {}}
    assert client.post("/api/v1/jobs/interpretation", json=body, headers=hdr).status_code == 200
    assert client.post("/api/v1/jobs/interpretation", json=body, headers=hdr).status_code == 200
    r3 = client.post("/api/v1/jobs/interpretation", json=body, headers=hdr)
    assert r3.status_code == 402
    assert r3.json()["error"]["code"] == "payment_required" or "quota" in r3.json()["error"]["message"].lower()
    from webapp.backend.app.main import app
    app.dependency_overrides.clear()


def test_free_route_needs_no_token():
    client, _ = _client_with_fakes()
    # /health is open; a free retrieval route must not require auth either
    assert client.get("/api/v1/health").status_code == 200
    from webapp.backend.app.main import app
    app.dependency_overrides.clear()


def test_me_quota_shape():
    client, _ = _client_with_fakes()
    hdr = {"Authorization": "Bearer uid-2"}
    client.post("/api/v1/jobs/interpretation", json={"table_rows": [{"a": 1}]}, headers=hdr)
    r = client.get("/api/v1/me/quota", headers=hdr)
    assert r.status_code == 200
    data = r.json()
    assert data["limit"] == 2
    assert data["usage"] == {"rank": 0, "pocketRank": 0, "interpretation": 1, "discoveryReason": 0}
    from webapp.backend.app.main import app
    app.dependency_overrides.clear()


def test_resolve_backend_forces_anthropic_in_prod(monkeypatch):
    from webapp.backend.app.api import _resolve_backend
    monkeypatch.setenv("KATALISTSEEK_MODEL_BACKEND", "anthropic")
    assert _resolve_backend("local") == "anthropic"
    assert _resolve_backend("cloud") == "anthropic"


def test_resolve_backend_respects_client_when_not_forced(monkeypatch):
    from webapp.backend.app.api import _resolve_backend
    monkeypatch.delenv("KATALISTSEEK_MODEL_BACKEND", raising=False)
    assert _resolve_backend("local") == "ollama"
    assert _resolve_backend("cloud") == "anthropic"
