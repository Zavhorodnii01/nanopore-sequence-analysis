"""In-process job registry for asynchronous analysis requests.

`POST /api/samples/{id}/analyse` returns 202 immediately and the client polls
`GET /api/jobs/{job_id}`, because a full run takes tens of minutes (BLAST against CARD
alone is ~10 min on a bacterial genome) and no HTTP client should be asked to hold a
connection open for that.

**Scope and limitation, stated plainly.** This registry lives in the API process's
memory and runs jobs on a thread pool. It therefore does not survive a restart, and it
does not work across multiple worker processes — a job submitted to worker A is
invisible to a poll that lands on worker B. That is acceptable for the single-worker
deployment this project targets (one analyst, one machine, `uvicorn` without
`--workers`), and it is the reason the pipeline remains fully usable from the CLI.
A multi-user deployment needs a real broker (Celery/RQ with Redis, or arq); the
interface here is deliberately narrow enough to swap for one without touching the
route handlers.
"""

from __future__ import annotations

import threading
import uuid
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from datetime import datetime, timezone
from typing import Callable, Literal, Optional

JobStatus = Literal["queued", "running", "succeeded", "failed", "cancelled"]

# Stage vocabulary is the contract's, and must stay in step with the pipeline steps.
STAGES = (
    "read_statistics",
    "assembly",
    "alignment_virulence",
    "alignment_amr",
    "classification",
    "report",
    "done",
)


@dataclass
class Job:
    job_id: str
    sample_id: int
    status: JobStatus = "queued"
    stage: str = "read_statistics"
    progress: float = 0.0
    started_at: Optional[str] = None
    finished_at: Optional[str] = None
    error: Optional[str] = None
    result: dict = field(default_factory=dict)
    # Assembly decision record (assembly.selector.decision_record): set when the job is
    # submitted, replaced by the pipeline's own record (with the outcome) when it ends.
    assembly: Optional[dict] = None

    def as_dict(self) -> dict:
        return {
            "job_id": self.job_id,
            "sample_id": self.sample_id,
            "status": self.status,
            "stage": self.stage,
            "progress": round(self.progress, 3),
            "started_at": self.started_at,
            "finished_at": self.finished_at,
            "error": self.error,
            "assembly": self.assembly,
        }


def _now() -> str:
    return datetime.now(timezone.utc).isoformat().replace("+00:00", "Z")


class JobRegistry:
    """Thread-safe registry of submitted analysis jobs."""

    def __init__(self, max_workers: int = 2) -> None:
        # Two workers, not more: each job runs BLAST, which is itself
        # CPU-parallel, so oversubscribing the pool slows every job down.
        self._pool = ThreadPoolExecutor(max_workers=max_workers,
                                       thread_name_prefix="analysis")
        self._jobs: dict[str, Job] = {}
        self._lock = threading.Lock()

    def submit(self, sample_id: int, work: Callable[[Job], dict]) -> Job:
        job = Job(job_id=str(uuid.uuid4()), sample_id=sample_id)
        with self._lock:
            self._jobs[job.job_id] = job
        self._pool.submit(self._run, job, work)
        return job

    def _run(self, job: Job, work: Callable[[Job], dict]) -> None:
        with self._lock:
            job.status = "running"
            job.started_at = _now()
        try:
            result = work(job)
        except Exception as exc:  # noqa: BLE001 — the failure must reach the client
            with self._lock:
                job.status = "failed"
                job.error = f"{type(exc).__name__}: {exc}"
                job.finished_at = _now()
            return
        with self._lock:
            job.status = "succeeded"
            job.stage = "done"
            job.progress = 1.0
            job.result = result or {}
            job.finished_at = _now()

    def advance(self, job: Job, stage: str) -> None:
        """Record stage progress. Progress is stage index over stage count.

        This is honest about being coarse: it reports which stage is running, not how
        far through it the aligner is. BLAST exposes no progress stream, so a finer
        number would be invented rather than measured.
        """
        with self._lock:
            job.stage = stage
            job.progress = (STAGES.index(stage) / (len(STAGES) - 1)
                            if stage in STAGES else job.progress)

    def set_assembly(self, job: Job, decision: Optional[dict]) -> None:
        with self._lock:
            job.assembly = dict(decision) if decision is not None else None

    def set_initial_assembly(self, job: Job, decision: dict) -> None:
        """Do not overwrite an outcome if a fast worker has already finished."""
        with self._lock:
            if job.assembly is None:
                job.assembly = dict(decision)

    def get(self, job_id: str) -> Optional[Job]:
        with self._lock:
            return self._jobs.get(job_id)

    def all(self) -> list[Job]:
        with self._lock:
            return list(self._jobs.values())
