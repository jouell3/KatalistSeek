"""In-process background-job registry — the server-side equivalent of the Streamlit app's
ui_jobs. Fast, dependency-free, and 'simplest to get right': one thread pool, a dict of job
records, and a poll endpoint. Good enough for a single-process research tool and an early
deployment; swap for Celery/RQ + Redis only if you later need multiple workers or persistence.

A job runs `fn(update)` on a worker thread, where `fn` is a plain callable that wraps a
katalistseek worker. `update(progress=..., result=...)` lets the worker post a human progress
label and its final payload. Exceptions are caught and surfaced as status='error' (fail loud —
never a silent blank), matching THE ONE RULE's 'say so and stop'.
"""
from __future__ import annotations
import threading
import time
import uuid
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from typing import Any, Callable, Optional

_TTL_SECONDS = 30 * 60          # keep finished jobs pollable for 30 min, then GC
_MAX_WORKERS = 8


@dataclass
class Job:
    id: str
    kind: str
    status: str = "running"            # running | done | error
    progress: Optional[str] = None
    result: Any = None
    error: Optional[str] = None
    created_at: float = field(default_factory=time.time)
    finished_at: Optional[float] = None

    def to_dict(self) -> dict:
        return {"job_id": self.id, "status": self.status, "kind": self.kind,
                "progress": self.progress, "result": self.result, "error": self.error}


class JobRegistry:
    def __init__(self) -> None:
        self._jobs: dict[str, Job] = {}
        self._lock = threading.Lock()
        self._pool = ThreadPoolExecutor(max_workers=_MAX_WORKERS)

    def start(self, kind: str, fn: Callable[[Callable], Any]) -> str:
        """Register a job and run `fn(update)` on the pool. Returns the job_id immediately.
        `fn` receives an `update(progress=None, result=None)` callback and returns its final
        result (which is also accepted via update(result=...))."""
        job = Job(id=uuid.uuid4().hex, kind=kind)
        with self._lock:
            self._gc_locked()
            self._jobs[job.id] = job

        def update(progress: Optional[str] = None, result: Any = None) -> None:
            with self._lock:
                if progress is not None:
                    job.progress = progress
                if result is not None:
                    job.result = result

        def run() -> None:
            try:
                ret = fn(update)
                with self._lock:
                    if ret is not None:
                        job.result = ret
                    job.status = "done"
                    job.finished_at = time.time()
            except Exception as exc:                    # fail loud, never a silent blank
                with self._lock:
                    job.status = "error"
                    job.error = f"{type(exc).__name__}: {exc}"
                    job.finished_at = time.time()

        self._pool.submit(run)
        return job.id

    def get(self, job_id: str) -> Optional[Job]:
        with self._lock:
            return self._jobs.get(job_id)

    def _gc_locked(self) -> None:
        now = time.time()
        stale = [jid for jid, j in self._jobs.items()
                 if j.finished_at and now - j.finished_at > _TTL_SECONDS]
        for jid in stale:
            del self._jobs[jid]


registry = JobRegistry()
