"""Background job registry for the Streamlit UI. A module-global dict (survives reruns
and page switches — modules are imported once per process) keyed by (session_id, name).
Workers run headless logic in a daemon thread and write results via a JobHandle; they
NEVER call st.*. start_job is guarded against restarting a job already running/done for
the same target — this is what makes 'navigate away, come back finished, no restart' true."""
from __future__ import annotations
import threading
from typing import Any, Callable

_LOCK = threading.Lock()
_JOBS: dict[tuple[str, str], dict] = {}   # (session_id, name) -> state


def session_id() -> str:
    try:
        from streamlit.runtime.scriptrunner import get_script_run_ctx
        ctx = get_script_run_ctx()
        return ctx.session_id if ctx else "default"
    except Exception:
        return "default"


class JobHandle:
    def __init__(self, key: tuple[str, str]):
        self._key = key

    def set_result(self, value: Any) -> None:
        with _LOCK:
            if self._key in _JOBS:
                _JOBS[self._key]["result"] = value

    def set_progress(self, done: int, total: int) -> None:
        with _LOCK:
            if self._key in _JOBS:
                _JOBS[self._key]["progress"] = {"done": done, "total": total}

    def fail(self, msg: str) -> None:
        with _LOCK:
            if self._key in _JOBS:
                _JOBS[self._key].update(status="error", error=msg)


def start_job(name: str, target: str, worker: Callable[[JobHandle], None], *, _sync: bool = False) -> None:
    key = (session_id(), name)
    with _LOCK:
        existing = _JOBS.get(key)
        if existing and existing["target"] == target and existing["status"] in ("running", "done"):
            return  # anti-restart guard
        _JOBS[key] = {"status": "running", "target": target, "result": None,
                      "progress": {"done": 0, "total": 0}, "error": None}
    handle = JobHandle(key)

    def _run():
        try:
            worker(handle)
        except Exception as e:  # loud, never silent
            handle.fail(str(e))
        finally:
            with _LOCK:
                if key in _JOBS and _JOBS[key]["status"] == "running":
                    _JOBS[key]["status"] = "done"

    if _sync:
        _run()
    else:
        threading.Thread(target=_run, daemon=True).start()


def get_job(name: str) -> dict | None:
    with _LOCK:
        st = _JOBS.get((session_id(), name))
        return dict(st) if st else None


def jobs_by_prefix(prefix: str) -> dict[str, dict]:
    """All this session's jobs whose name starts with `prefix`, as {name: state-copy}.
    Lets the UI enumerate a family of on-demand jobs (e.g. per-analog 'discovery_run::…')
    without reaching into the private registry."""
    sid = session_id()
    with _LOCK:
        return {name: dict(state) for (s, name), state in _JOBS.items()
                if s == sid and name.startswith(prefix)}


def clear_job(name: str) -> None:
    """Forget one job for this session so it can be started fresh (e.g. a per-analog retry)."""
    with _LOCK:
        _JOBS.pop((session_id(), name), None)


def reset_jobs() -> None:
    sid = session_id()
    with _LOCK:
        for k in [k for k in _JOBS if k[0] == sid]:
            del _JOBS[k]
