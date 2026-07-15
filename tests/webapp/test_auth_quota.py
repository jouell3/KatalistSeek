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
