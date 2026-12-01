"""Import public sequencing reads from the European Nucleotide Archive (ENA).

The website lets a user name a public ENA **run** (``ERR…``, ``SRR…`` or ``DRR…``),
either as the bare accession or as its ENA browser link
(``https://www.ebi.ac.uk/ena/browser/view/<run>``). What happens, and what does not:

* The link is **parsed, never requested**. Only two fixed kinds of address are
  contacted: the official ENA Portal API ``filereport`` endpoint
  (``settings.ENA_PORTAL_FILEREPORT_URL``) for metadata, and the run's ``fastq_ftp``
  file over HTTPS on an allowlisted ENA file host (``settings.ENA_ALLOWED_FILE_HOSTS``).
  Arbitrary user-supplied URLs are never fetched.
* Redirects are never followed automatically. A file redirect is followed by hand,
  at most ``ENA_MAX_REDIRECTS`` times, and only to an allowlisted host over HTTPS.
  The metadata request accepts no redirect at all.
* Only ``fastq_ftp`` (ENA's FASTQ rendition) is used, and only for runs with exactly
  one FASTQ file; ``submitted_ftp`` can be BAM or FAST5 and is ignored.
* The download is streamed in bounded chunks to a hidden ``.part`` file next to its
  destination. It is aborted if it exceeds ENA's declared size or the configured
  limit, if the free disk falls below the reserve, or when the user cancels. The
  finished file must match ENA's declared size and MD5, start with gzip magic and
  contain FASTA/FASTQ. Only then is it moved to a unique final name (never
  overwriting a file) and a new sample registered with its provenance.
* Every failure or cancellation deletes the ``.part`` file and registers nothing.

**Limitations, stated plainly.** Import jobs live in this process's memory, like
analysis jobs (``api/jobs.py``): a server restart forgets them and stops a running
download, possibly leaving a ``.part`` file, which ``GET /api/storage`` reports and
which may be deleted by hand. Imports run one at a time; further ones queue.
"""

from __future__ import annotations

import atexit
import hashlib
import json
import queue
import re
import threading
import uuid
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable, Literal, Optional
from urllib.parse import urlencode, urljoin, urlsplit

import httpx
from fastapi import APIRouter, HTTPException, Query
from pydantic import BaseModel, Field

from config import settings
from nanopore_pipeline.api import sample_storage
from nanopore_pipeline.api.sample_storage import StorageError
from nanopore_pipeline.models.database import Sample
from nanopore_pipeline.utils.logging_config import setup_logging

logger = setup_logging("api.ena_import")

router = APIRouter(prefix="/api/ena", tags=["ena-import"])

RUN_ACCESSION_RE = re.compile(r"^[EDS]RR\d{6,}$")
# Accessions a user may paste by mistake: projects, studies, samples, experiments.
_OTHER_ACCESSION_RE = re.compile(
    r"^(PRJ[EDN][A-Z]\d+|[EDS]R[PSXA]\d+|SAM[EDN][A-Z]?\d+|[EDS]R[XZ]\d+)$")
_BROWSER_PATH_RE = re.compile(r"^/ena/browser/view/([A-Za-z0-9]+)/?$")
_FILE_PATH_CHARS_RE = re.compile(r"^[A-Za-z0-9._/-]+$")
_MD5_RE = re.compile(r"^[0-9a-f]{32}$")

METADATA_FIELDS = (
    "run_accession", "study_accession", "sample_accession", "experiment_accession",
    "instrument_platform", "instrument_model", "library_layout", "library_strategy",
    "library_source", "scientific_name", "tax_id", "read_count", "base_count",
    "first_public", "fastq_ftp", "fastq_bytes", "fastq_md5",
)
_MAX_METADATA_BYTES = 2 * 1024 * 1024
_CHUNK_BYTES = 1024 * 1024
_DISK_RECHECK_BYTES = 256 * 1024 * 1024
_USER_AGENT = "NanoporeSequenceAnalysis-ENA-importer/1.0 (academic Nanopore analysis pipeline)"
# Media types an ENA file server may label a gzip FASTQ with. text/html (an error or
# login page) and JSON are refused before any byte is kept.
_ACCEPTED_FILE_TYPES = {"application/x-gzip", "application/gzip", "application/octet-stream",
                        "binary/octet-stream", "application/x-fastq"}

# Tests replace this with ``httpx.MockTransport``; ``None`` is the real network.
_transport: Optional[httpx.BaseTransport] = None


class EnaError(Exception):
    """An import precondition or transfer failed; ``status_code`` is the HTTP status."""

    def __init__(self, status_code: int, detail: str) -> None:
        super().__init__(detail)
        self.status_code = status_code
        self.detail = detail


class _Cancelled(Exception):
    pass


def _now() -> str:
    return datetime.now(timezone.utc).isoformat().replace("+00:00", "Z")


def _client(read_timeout: float) -> httpx.Client:
    return httpx.Client(
        transport=_transport, follow_redirects=False,
        timeout=httpx.Timeout(connect=30.0, read=read_timeout, write=30.0, pool=30.0),
        headers={"User-Agent": _USER_AGENT},
    )


# ── Input: accession or ENA browser link ─────────────────────────────────────

def parse_run_source(source: str) -> str:
    """The run accession named by ``source``; raises ``EnaError(422)`` otherwise."""
    text = (source or "").strip()
    if not text:
        raise EnaError(422, "Enter an ENA run accession (e.g. ERR16664341) or its ENA "
                            "browser link.")
    if len(text) > 300 or any(ch.isspace() or ord(ch) < 32 for ch in text):
        raise EnaError(422, "Enter a single ENA run accession or ENA run link, without "
                            "spaces.")
    if "://" in text or text.lower().startswith(("www.", "ebi.ac.uk")):
        return _accession_from_link(text)
    return _check_accession(text)


def _check_accession(text: str) -> str:
    accession = text.upper()
    if RUN_ACCESSION_RE.match(accession):
        return accession
    if _OTHER_ACCESSION_RE.match(accession):
        raise EnaError(422, f"{accession} is a project, study, sample or experiment "
                            "accession, not a run. Choose one run (ERR…, SRR… or DRR…) "
                            "in the ENA browser: each run is one sequencing file set.")
    raise EnaError(422, f"{text!r} is not an ENA run accession. Run accessions look "
                        "like ERR16664341, SRR1234567 or DRR198813.")


def _accession_from_link(text: str) -> str:
    expected = f"https://{settings.ENA_BROWSER_HOST}/ena/browser/view/<run accession>"
    try:
        parts = urlsplit(text)
        port = parts.port
    except ValueError as exc:
        raise EnaError(422, f"Not a valid link. Expected {expected}.") from exc
    if parts.scheme != "https":
        raise EnaError(422, f"Only HTTPS ENA browser links are accepted: {expected}.")
    if parts.username or parts.password or port is not None:
        raise EnaError(422, f"Links with user names or ports are not accepted: {expected}.")
    if (parts.hostname or "").lower() != settings.ENA_BROWSER_HOST:
        raise EnaError(422, f"Only links to {settings.ENA_BROWSER_HOST} are accepted "
                            f"(got {parts.hostname!r}). Expected {expected}. Other "
                            "sites are never contacted.")
    match = _BROWSER_PATH_RE.match(parts.path)
    if match is None:
        raise EnaError(422, f"Not an ENA run page. Expected {expected}.")
    return _check_accession(match.group(1))


def browser_url(accession: str) -> str:
    return f"https://{settings.ENA_BROWSER_HOST}/ena/browser/view/{accession}"


# ── Metadata from the ENA Portal API ─────────────────────────────────────────

def metadata_url(accession: str) -> str:
    query = urlencode({"accession": accession, "result": "read_run",
                       "fields": ",".join(METADATA_FIELDS), "format": "json"})
    return f"{settings.ENA_PORTAL_FILEREPORT_URL}?{query}"


def fetch_run_metadata(accession: str) -> dict[str, Any]:
    """The single ENA filereport record for ``accession``."""
    url = metadata_url(accession)
    try:
        with _client(settings.ENA_METADATA_TIMEOUT_S) as client, \
                client.stream("GET", url, headers={"Accept": "application/json"}) as resp:
            if resp.is_redirect:
                raise EnaError(502, "The ENA metadata service answered with a redirect, "
                                    "which is not followed. Try again later.")
            body = bytearray()
            for chunk in resp.iter_bytes():
                body += chunk
                if len(body) > _MAX_METADATA_BYTES:
                    raise EnaError(502, "The ENA metadata response is unexpectedly large.")
            status = resp.status_code
            ctype = resp.headers.get("content-type", "")
    except httpx.HTTPError as exc:
        raise EnaError(502, f"Could not reach the ENA metadata service "
                            f"({type(exc).__name__}). Check the server's internet "
                            "connection and try again.") from exc

    if status == 400:
        message = bytes(body[:300]).decode("utf-8", errors="replace")
        raise EnaError(422, f"ENA rejected the accession {accession}: {message}")
    if status != 200:
        raise EnaError(502, f"The ENA metadata service returned HTTP {status}. "
                            "Try again later.")
    if "json" not in ctype.lower():
        raise EnaError(502, f"The ENA metadata service returned {ctype or 'no type'} "
                            "instead of JSON.")
    try:
        records = json.loads(bytes(body).decode("utf-8") or "[]")
    except ValueError as exc:
        raise EnaError(502, "The ENA metadata response is not valid JSON.") from exc
    if not isinstance(records, list):
        raise EnaError(502, "The ENA metadata response has an unexpected shape.")
    if not records:
        raise EnaError(404, f"ENA has no public run {accession}. The accession may be "
                            "mistyped, not yet public, or suppressed.")
    matching = [r for r in records if isinstance(r, dict)
                and str(r.get("run_accession", "")).upper() == accession]
    if len(matching) != 1:
        raise EnaError(502, f"ENA returned {len(matching)} records for run {accession}; "
                            "expected exactly one.")
    return matching[0]


# ── File location validation ─────────────────────────────────────────────────

def _check_https_allowlisted(url: str) -> Any:
    parts = urlsplit(url)
    try:
        port = parts.port
    except ValueError as exc:
        raise EnaError(502, f"Refused malformed file address {url!r}.") from exc
    host = (parts.hostname or "").lower()
    if parts.scheme != "https":
        raise EnaError(502, f"Refused non-HTTPS file address {url!r}.")
    if parts.username or parts.password or port is not None:
        raise EnaError(502, f"Refused file address with credentials or a port: {url!r}.")
    if host not in settings.ENA_ALLOWED_FILE_HOSTS:
        raise EnaError(502, f"Refused file host {host!r}: only "
                            f"{', '.join(settings.ENA_ALLOWED_FILE_HOSTS)} is allowed.")
    if parts.fragment:
        raise EnaError(502, f"Refused file address with a fragment: {url!r}.")
    segments = parts.path.split("/")[1:]
    if any(seg in ("", ".", "..") for seg in segments) or "\\" in parts.path:
        raise EnaError(502, f"Refused file address with an unsafe path: {url!r}.")
    return parts


def build_file_url(entry: str, accession: str) -> str:
    """HTTPS URL for one ``fastq_ftp`` entry, validated against the run's layout."""
    raw = entry.strip()
    for prefix in ("ftp://", "https://", "http://"):
        if raw.lower().startswith(prefix):
            raw = raw[len(prefix):]
            break
    if not _FILE_PATH_CHARS_RE.match(raw):
        raise EnaError(502, f"ENA listed an unexpected file location {entry!r}.")
    url = f"https://{raw}"
    parts = _check_https_allowlisted(url)
    if parts.query:
        raise EnaError(502, f"ENA listed a file location with a query: {entry!r}.")
    name = parts.path.rsplit("/", 1)[-1]
    if not parts.path.startswith("/vol1/") or not re.fullmatch(
            rf"{re.escape(accession)}(?:_[0-9]+)?\.f(?:ast)?q\.gz", name):
        raise EnaError(502, f"ENA listed a file location that does not match run "
                            f"{accession}: {entry!r}.")
    return url


def check_redirect_target(current: str, location: Optional[str]) -> str:
    if not location:
        raise EnaError(502, "The file server sent a redirect without a target.")
    target = urljoin(current, location)
    _check_https_allowlisted(target)
    return target


# ── Import plan: what would be downloaded ────────────────────────────────────

def _int_or_none(value: Any) -> Optional[int]:
    try:
        return int(str(value).strip())
    except (TypeError, ValueError):
        return None


@dataclass
class RunPlan:
    accession: str
    metadata: dict[str, Any]
    file_url: Optional[str] = None
    file_name: Optional[str] = None
    file_bytes: Optional[int] = None
    file_md5: Optional[str] = None
    problems: list[str] = field(default_factory=list)


def plan_run(accession: str, record: dict[str, Any]) -> RunPlan:
    meta = {k: (record.get(k) or None) for k in METADATA_FIELDS
            if k not in ("fastq_ftp", "fastq_bytes", "fastq_md5")}
    for key in ("read_count", "base_count"):
        meta[key] = _int_or_none(meta.get(key))
    plan = RunPlan(accession=accession, metadata=meta)

    platform = str(meta.get("instrument_platform") or "").upper()
    if platform not in settings.ENA_ALLOWED_PLATFORMS:
        plan.problems.append(
            f"Platform {platform or 'unknown'} is not accepted: this pipeline's thresholds "
            f"were set for {', '.join(settings.ENA_ALLOWED_PLATFORMS)} reads "
            "(NANOPORE_ENA_ALLOWED_PLATFORMS).")

    files = [f for f in str(record.get("fastq_ftp") or "").split(";") if f.strip()]
    if not files:
        plan.problems.append(
            "ENA lists no FASTQ file for this run. Runs available only as submitted files "
            "(e.g. BAM or FAST5) are not imported.")
        return plan
    if len(files) > 1:
        plan.problems.append(
            f"ENA lists {len(files)} FASTQ files for this run (e.g. paired-end reads). "
            "Only single-file runs are imported.")
        return plan
    try:
        plan.file_url = build_file_url(files[0], accession)
    except EnaError as exc:
        plan.problems.append(f"The file location failed the safety check: {exc.detail}")
        return plan
    plan.file_name = plan.file_url.rsplit("/", 1)[-1]
    plan.file_bytes = _int_or_none(str(record.get("fastq_bytes") or "").split(";")[0])
    md5 = str(record.get("fastq_md5") or "").split(";")[0].strip().lower()
    plan.file_md5 = md5 if _MD5_RE.match(md5) else None
    if plan.file_bytes is None or plan.file_bytes <= 0:
        plan.problems.append("ENA does not state the file size, so the download cannot be "
                             "bounded; not imported.")
    if plan.file_md5 is None:
        plan.problems.append("ENA does not state the file's MD5, so the download cannot be "
                             "verified; not imported.")
    return plan


def existing_samples_for(accession: str) -> list[dict[str, Any]]:
    """Registered samples whose provenance names this accession (possibly a subset)."""
    from nanopore_pipeline.api.endpoints import _get_database
    session = _get_database().session()
    try:
        rows = (session.query(Sample.id, Sample.sample_name, Sample.provenance)
                .filter(Sample.provenance.isnot(None)).all())
    finally:
        session.close()
    found = []
    for sid, name, prov in rows:
        if isinstance(prov, str):
            try:
                prov = json.loads(prov)
            except ValueError:
                continue
        if isinstance(prov, dict) and str(prov.get("accession", "")).upper() == accession:
            found.append({"id": sid, "sample_name": name})
    return found


# ── Import jobs ──────────────────────────────────────────────────────────────

ImportStatus = Literal["queued", "running", "succeeded", "failed", "cancelled"]
_ACTIVE = ("queued", "running")


@dataclass
class ImportJob:
    import_id: str
    accession: str
    file_url: str
    file_name: str
    bytes_total: int
    md5: str
    metadata: dict[str, Any]
    status: ImportStatus = "queued"
    bytes_done: int = 0
    created_at: str = field(default_factory=_now)
    started_at: Optional[str] = None
    finished_at: Optional[str] = None
    error: Optional[str] = None
    sample_id: Optional[int] = None
    cancel_event: threading.Event = field(default_factory=threading.Event, repr=False)

    def as_dict(self) -> dict[str, Any]:
        return {
            "import_id": self.import_id, "accession": self.accession,
            "status": self.status, "bytes_done": self.bytes_done,
            "bytes_total": self.bytes_total,
            "progress": round(self.bytes_done / self.bytes_total, 4) if self.bytes_total else 0.0,
            "file_name": self.file_name, "source_url": self.file_url,
            "created_at": self.created_at, "started_at": self.started_at,
            "finished_at": self.finished_at, "error": self.error,
            "sample_id": self.sample_id,
            "cancel_requested": self.cancel_event.is_set(),
            "organism": self.metadata.get("scientific_name"),
            "platform": self.metadata.get("instrument_platform"),
        }


class ImportRegistry:
    """In-memory registry; one daemon worker thread runs imports one at a time.

    A daemon thread (not a pool) so that stopping the server is not blocked until a
    multi-GB download finishes. ``synchronous=True`` runs jobs inline (tests).
    """

    def __init__(self, synchronous: bool = False) -> None:
        self._synchronous = synchronous
        self._jobs: dict[str, ImportJob] = {}
        self._lock = threading.Lock()
        self._queue: "queue.Queue[tuple[ImportJob, Callable[[ImportJob], int]]]" = queue.Queue()
        self._worker: Optional[threading.Thread] = None

    def reserved_bytes(self, exclude: Optional[ImportJob] = None) -> int:
        """Bytes promised to active imports and not yet on disk."""
        with self._lock:
            return self._reserved_unlocked(exclude)

    def _reserved_unlocked(self, exclude: Optional[ImportJob] = None) -> int:
        return sum(max(j.bytes_total - j.bytes_done, 0) for j in self._jobs.values()
                   if j.status in _ACTIVE and j is not exclude)

    def submit(self, job: ImportJob, work: Callable[[ImportJob], int],
               dest_dir: Path) -> ImportJob:
        with self._lock:
            for other in self._jobs.values():
                if other.accession == job.accession and other.status in _ACTIVE:
                    raise EnaError(409, f"Run {job.accession} is already being imported "
                                        f"(import {other.import_id}).")
            # Inside the lock, so two submissions cannot both claim the same free space.
            sample_storage.check_disk_space(dest_dir, job.bytes_total,
                                            reserved_bytes=self._reserved_unlocked())
            self._jobs[job.import_id] = job
        if self._synchronous:
            self._run(job, work)
        else:
            self._queue.put((job, work))
            self._ensure_worker()
        return job

    def _ensure_worker(self) -> None:
        with self._lock:
            if self._worker is None or not self._worker.is_alive():
                self._worker = threading.Thread(target=self._loop, name="ena-import",
                                                daemon=True)
                self._worker.start()

    def _loop(self) -> None:
        while True:
            job, work = self._queue.get()
            try:
                self._run(job, work)
            finally:
                self._queue.task_done()

    def _run(self, job: ImportJob, work: Callable[[ImportJob], int]) -> None:
        with self._lock:
            if job.status != "queued":          # cancelled while waiting
                return
            job.status, job.started_at = "running", _now()
        try:
            sample_id = work(job)
        except _Cancelled:
            self._finish(job, "cancelled", "Cancelled by the user; the partial file was "
                                           "deleted and nothing was registered.")
        except (EnaError, StorageError) as exc:
            self._finish(job, "failed", exc.detail)
        except Exception as exc:  # noqa: BLE001 — the failure must reach the client
            logger.exception("ENA import %s failed", job.import_id)
            self._finish(job, "failed", f"{type(exc).__name__}: {exc}")
        else:
            with self._lock:
                job.sample_id = sample_id
            self._finish(job, "succeeded", None)

    def _finish(self, job: ImportJob, status: ImportStatus, error: Optional[str]) -> None:
        with self._lock:
            job.status, job.error, job.finished_at = status, error, _now()

    def progress(self, job: ImportJob, bytes_done: int) -> None:
        with self._lock:
            job.bytes_done = bytes_done

    def cancel(self, import_id: str) -> Optional[ImportJob]:
        with self._lock:
            job = self._jobs.get(import_id)
            if job is None:
                return None
            if job.status not in _ACTIVE:
                raise EnaError(409, f"Import {import_id} has already {job.status}.")
            job.cancel_event.set()
            if job.status == "queued":
                job.status, job.finished_at = "cancelled", _now()
                job.error = "Cancelled before the download started; nothing was written."
            return job

    def cancel_all(self) -> None:
        with self._lock:
            for job in self._jobs.values():
                job.cancel_event.set()

    def get(self, import_id: str) -> Optional[ImportJob]:
        with self._lock:
            return self._jobs.get(import_id)

    def all(self) -> list[ImportJob]:
        with self._lock:
            return sorted(self._jobs.values(), key=lambda j: j.created_at, reverse=True)


imports = ImportRegistry()
# On interpreter exit, ask a running download to stop; the daemon thread may still be
# killed before it removes its .part file, which GET /api/storage then reports.
atexit.register(lambda: imports.cancel_all())


def imports_dir() -> Path:
    return sample_storage.samples_dir() / settings.ENA_IMPORTS_SUBDIR


# ── The download itself ──────────────────────────────────────────────────────

def _check_content_type(value: Optional[str]) -> None:
    if not value:
        return
    media = value.split(";", 1)[0].strip().lower()
    if media not in _ACCEPTED_FILE_TYPES:
        raise EnaError(502, f"The file server returned {media!r} instead of a gzip file "
                            "(perhaps an error page); nothing was kept.")


def download_and_register(job: ImportJob, registry: ImportRegistry) -> int:
    """Stream, verify and register one run; returns the new sample id."""
    dest_dir = imports_dir()
    sample_storage.check_disk_space(dest_dir, job.bytes_total - job.bytes_done,
                                    reserved_bytes=registry.reserved_bytes(exclude=job))
    fd, partial = sample_storage.open_partial(dest_dir, job.accession)
    final: Optional[Path] = None
    md5 = hashlib.md5()
    written = 0
    url = job.file_url
    try:
        with open(fd, "wb") as out, _client(settings.ENA_DOWNLOAD_READ_TIMEOUT_S) as client:
            for _hop in range(settings.ENA_MAX_REDIRECTS + 1):
                with client.stream("GET", url, headers={"Accept-Encoding": "identity"}) as resp:
                    if resp.is_redirect:
                        url = check_redirect_target(url, resp.headers.get("location"))
                        continue
                    if resp.status_code != 200:
                        raise EnaError(502, f"The ENA file server returned HTTP "
                                            f"{resp.status_code} for {job.file_name}.")
                    _check_content_type(resp.headers.get("content-type"))
                    encoding = resp.headers.get("content-encoding", "identity").lower()
                    if encoding not in ("identity", ""):
                        raise EnaError(502, f"Unexpected content encoding {encoding!r}.")
                    declared = _int_or_none(resp.headers.get("content-length"))
                    if declared is not None and declared != job.bytes_total:
                        raise EnaError(502, f"The file server reports {declared:,} bytes but "
                                            f"ENA's metadata states {job.bytes_total:,}; "
                                            "not downloaded.")
                    next_disk_check = _DISK_RECHECK_BYTES
                    checked_magic = False
                    for chunk in resp.iter_raw(_CHUNK_BYTES):
                        if job.cancel_event.is_set():
                            raise _Cancelled()
                        if not chunk:
                            continue
                        # Early refusal of non-gzip data (the full file is re-checked
                        # below, which also covers a first chunk shorter than 2 bytes).
                        if not checked_magic and written == 0 and len(chunk) >= 2:
                            if chunk[:2] != sample_storage.GZIP_MAGIC:
                                raise EnaError(502, "The downloaded data is not gzip; "
                                                    "nothing was kept.")
                            checked_magic = True
                        written += len(chunk)
                        if written > job.bytes_total or written > settings.ENA_MAX_DOWNLOAD_BYTES:
                            raise EnaError(502, f"The server sent more than the declared "
                                                f"{job.bytes_total:,} bytes; aborted.")
                        out.write(chunk)
                        md5.update(chunk)
                        registry.progress(job, written)
                        if written >= next_disk_check:
                            next_disk_check += _DISK_RECHECK_BYTES
                            sample_storage.check_disk_space(dest_dir, 0)
                    break
            else:
                raise EnaError(502, f"More than {settings.ENA_MAX_REDIRECTS} redirects; "
                                    "not followed further.")

        if job.cancel_event.is_set():
            raise _Cancelled()
        if written != job.bytes_total:
            raise EnaError(502, f"The download ended early: {written:,} of "
                                f"{job.bytes_total:,} bytes. Nothing was registered.")
        digest = md5.hexdigest()
        if digest != job.md5:
            raise EnaError(502, f"MD5 mismatch: ENA states {job.md5}, the download is "
                                f"{digest}. The file was discarded.")
        if not sample_storage.has_gzip_magic(partial):
            raise EnaError(502, "The downloaded file is not gzip-compressed.")
        fmt = sample_storage.detect_sequence_format(partial)
        if fmt is None:
            raise EnaError(502, "The downloaded file is neither FASTA nor FASTQ.")

        base, suffix, _ = sample_storage.split_sequence_name(job.file_name)
        final = sample_storage.finalize(partial, dest_dir, base, suffix + ".gz")
        partial = None
        retrieved = datetime.now(timezone.utc)
        meta = job.metadata
        provenance = {
            "database": "European Nucleotide Archive (ENA)",
            "accession": job.accession,
            "organism": meta.get("scientific_name") or "not stated by ENA",
            "platform": meta.get("instrument_platform") or "not stated by ENA",
            "retrieved_on": retrieved.date().isoformat(),
            "citation": (f"European Nucleotide Archive (EMBL-EBI), run {job.accession}, "
                         f"{browser_url(job.accession)}, retrieved "
                         f"{retrieved.date().isoformat()}."),
            "preprocessing": "none; reads stored as distributed by ENA (fastq_ftp)",
            "retrieved_at": retrieved.isoformat().replace("+00:00", "Z"),
            "study_accession": meta.get("study_accession"),
            "sample_accession": meta.get("sample_accession"),
            "experiment_accession": meta.get("experiment_accession"),
            "tax_id": meta.get("tax_id"),
            "instrument_model": meta.get("instrument_model"),
            "library_layout": meta.get("library_layout"),
            "library_strategy": meta.get("library_strategy"),
            "library_source": meta.get("library_source"),
            "first_public": meta.get("first_public"),
            "read_count_reported": meta.get("read_count"),
            "base_count_reported": meta.get("base_count"),
            "metadata_url": metadata_url(job.accession),
            "source_url": job.file_url,
            "downloaded_from": url,
            "file_name": job.file_name,
            "stored_file": final.name,
            "bytes": written,
            "md5": digest,
            "md5_verified": True,
            "detected_format": fmt,
        }
        description = f"ENA run {job.accession}"
        if meta.get("scientific_name"):
            description += f" ({meta['scientific_name']})"
        return sample_storage.register_new_sample(
            sample_storage.safe_base(job.accession), final, fmt,
            provenance=provenance, description=description)
    except BaseException:
        # Covers failure, cancellation and a failed registration: no partial file
        # and no unregistered final file is left behind.
        sample_storage.remove_quietly(partial)
        sample_storage.remove_quietly(final)
        raise


# ── HTTP surface ─────────────────────────────────────────────────────────────

class EnaRunMetadataOut(BaseModel):
    run_accession: Optional[str] = None
    study_accession: Optional[str] = None
    sample_accession: Optional[str] = None
    experiment_accession: Optional[str] = None
    instrument_platform: Optional[str] = None
    instrument_model: Optional[str] = None
    library_layout: Optional[str] = None
    library_strategy: Optional[str] = None
    library_source: Optional[str] = None
    scientific_name: Optional[str] = None
    tax_id: Optional[str] = None
    read_count: Optional[int] = None
    base_count: Optional[int] = None
    first_public: Optional[str] = None


class ExistingSampleOut(BaseModel):
    id: int
    sample_name: str


class EnaPreviewOut(BaseModel):
    accession: str
    browser_url: str
    metadata_url: str
    metadata: EnaRunMetadataOut
    file_name: Optional[str] = None
    source_url: Optional[str] = None
    file_bytes: Optional[int] = None
    file_md5: Optional[str] = None
    # Why the run cannot be imported (platform, file layout, missing size/MD5).
    problems: list[str] = Field(default_factory=list)
    max_download_bytes: int
    within_limit: Optional[bool] = None
    free_disk_bytes: int
    disk_free_reserve_bytes: int
    reserved_bytes: int
    fits_on_disk: Optional[bool] = None
    existing_samples: list[ExistingSampleOut] = Field(default_factory=list)
    importable: bool


class EnaImportRequest(BaseModel):
    source: str = Field(..., max_length=500,
                        description="ENA run accession or https://www.ebi.ac.uk/ena/browser/view/<run>")
    # A sample with this accession already exists (possibly a subset): download again?
    allow_duplicate: bool = False


class EnaImportOut(BaseModel):
    import_id: str
    accession: str
    status: str
    bytes_done: int
    bytes_total: int
    progress: float
    file_name: str
    source_url: str
    created_at: str
    started_at: Optional[str] = None
    finished_at: Optional[str] = None
    error: Optional[str] = None
    sample_id: Optional[int] = None
    cancel_requested: bool
    organism: Optional[str] = None
    platform: Optional[str] = None


def _http(exc: Exception) -> HTTPException:
    return HTTPException(status_code=exc.status_code, detail=exc.detail)  # type: ignore[attr-defined]


def _preview(accession: str) -> EnaPreviewOut:
    plan = plan_run(accession, fetch_run_metadata(accession))
    dest = imports_dir()
    free = sample_storage.free_bytes(dest)
    reserve = settings.DISK_FREE_RESERVE_BYTES
    reserved = imports.reserved_bytes()
    size = plan.file_bytes
    within = None if size is None else size <= settings.ENA_MAX_DOWNLOAD_BYTES
    fits = None if size is None else size <= free - reserve - reserved
    return EnaPreviewOut(
        accession=accession, browser_url=browser_url(accession),
        metadata_url=metadata_url(accession),
        metadata=EnaRunMetadataOut(**plan.metadata),
        file_name=plan.file_name, source_url=plan.file_url, file_bytes=size,
        file_md5=plan.file_md5, problems=plan.problems,
        max_download_bytes=settings.ENA_MAX_DOWNLOAD_BYTES, within_limit=within,
        free_disk_bytes=free, disk_free_reserve_bytes=reserve, reserved_bytes=reserved,
        fits_on_disk=fits,
        existing_samples=[ExistingSampleOut(**s) for s in existing_samples_for(accession)],
        importable=not plan.problems and bool(within) and bool(fits),
    )


@router.get("/preview", response_model=EnaPreviewOut)
def preview_run(source: str = Query(..., max_length=500)) -> EnaPreviewOut:
    """Look up a run in ENA and say what importing it would download. Downloads nothing."""
    try:
        return _preview(parse_run_source(source))
    except (EnaError, StorageError) as exc:
        raise _http(exc) from exc


@router.post("/imports", status_code=202, response_model=EnaImportOut,
             responses={404: {"description": "No such public run"},
                        409: {"description": "Already imported or importing"},
                        413: {"description": "Larger than ENA_MAX_DOWNLOAD_BYTES"},
                        422: {"description": "Not a run, or not importable"},
                        502: {"description": "ENA unavailable or unsafe answer"},
                        507: {"description": "Not enough free disk space"}})
def start_import(request: EnaImportRequest) -> EnaImportOut:
    """Start downloading a run. Metadata is re-read here; the client's preview is not trusted."""
    try:
        accession = parse_run_source(request.source)
        plan = plan_run(accession, fetch_run_metadata(accession))
        if plan.problems:
            raise EnaError(422, " ".join(plan.problems))
        if not (plan.file_url and plan.file_name and plan.file_bytes and plan.file_md5):
            raise EnaError(502, "ENA's record for this run is incomplete.")
        if plan.file_bytes > settings.ENA_MAX_DOWNLOAD_BYTES:
            raise EnaError(413, f"The run's FASTQ file is "
                                f"{sample_storage.format_bytes(plan.file_bytes)}; the "
                                f"server's import limit is "
                                f"{sample_storage.format_bytes(settings.ENA_MAX_DOWNLOAD_BYTES)} "
                                "(NANOPORE_ENA_MAX_DOWNLOAD_BYTES).")
        existing = existing_samples_for(accession)
        if existing and not request.allow_duplicate:
            names = ", ".join(f"#{s['id']} {s['sample_name']}" for s in existing)
            raise EnaError(409, f"A sample with accession {accession} already exists "
                                f"({names}); it may be a subset or differently processed. "
                                "Confirm to download the full run again.")
        job = ImportJob(import_id=str(uuid.uuid4()), accession=accession,
                        file_url=plan.file_url, file_name=plan.file_name,
                        bytes_total=plan.file_bytes, md5=plan.file_md5,
                        metadata=plan.metadata)
        registry = imports
        registry.submit(job, lambda j: download_and_register(j, registry), imports_dir())
        return EnaImportOut(**job.as_dict())
    except (EnaError, StorageError) as exc:
        raise _http(exc) from exc


@router.get("/imports", response_model=list[EnaImportOut])
def list_imports() -> list[EnaImportOut]:
    """Imports known to this server process, newest first (lost on restart)."""
    return [EnaImportOut(**j.as_dict()) for j in imports.all()]


@router.get("/imports/{import_id}", response_model=EnaImportOut)
def get_import(import_id: str) -> EnaImportOut:
    job = imports.get(import_id)
    if job is None:
        raise HTTPException(status_code=404, detail=f"No import with id {import_id} "
                                                    "(imports are forgotten on restart).")
    return EnaImportOut(**job.as_dict())


@router.post("/imports/{import_id}/cancel", response_model=EnaImportOut)
def cancel_import(import_id: str) -> EnaImportOut:
    try:
        job = imports.cancel(import_id)
    except EnaError as exc:
        raise _http(exc) from exc
    if job is None:
        raise HTTPException(status_code=404, detail=f"No import with id {import_id}")
    return EnaImportOut(**job.as_dict())
