"""Safe storage of incoming read files (website upload and ENA import).

Both ways of adding a sample end in the same few steps, collected here so they
cannot drift apart:

1. check the size limit and the free disk space before writing;
2. write into a hidden, uniquely named ``.part`` file in the destination folder
   (same filesystem, so the final rename is atomic);
3. validate the finished file (gzip magic, FASTA/FASTQ content);
4. move it to a final name that never replaces an existing file;
5. register a new ``Sample`` row under a sample name no other row uses.

Nothing is registered before step 5, and every failure path deletes the ``.part``
file. The previous upload wrote straight to ``SAMPLES_DIR/<client name>`` and then
reused the existing database row for a repeated name, so re-uploading ``x.fasta``
silently replaced the file an older sample pointed to.
"""

from __future__ import annotations

import os
import re
import shutil
import tempfile
from pathlib import Path
from typing import Any, Optional

from sqlalchemy.exc import IntegrityError

from config import settings
from nanopore_pipeline.models.database import Sample
from nanopore_pipeline.utils.logging_config import setup_logging

logger = setup_logging("api.sample_storage")

SEQUENCE_SUFFIXES = (".fasta", ".fa", ".fna", ".fastq", ".fq")
PARTIAL_SUFFIX = ".part"
GZIP_MAGIC = b"\x1f\x8b"
_SAFE_NAME = re.compile(r"[^A-Za-z0-9._-]+")
_MAX_BASE_LENGTH = 120


class StorageError(Exception):
    """A storage precondition failed; ``status_code`` is the HTTP status to report."""

    def __init__(self, status_code: int, detail: str) -> None:
        super().__init__(detail)
        self.status_code = status_code
        self.detail = detail


# ── Limits and disk space ────────────────────────────────────────────────────

def samples_dir() -> Path:
    # Read at call time so tests (and a reconfigured server) see the current value.
    return Path(settings.SAMPLES_DIR)


def free_bytes(path: Path) -> int:
    """Free bytes on the filesystem holding ``path`` (or its nearest existing parent)."""
    probe = Path(path)
    while not probe.exists() and probe != probe.parent:
        probe = probe.parent
    return shutil.disk_usage(probe).free


def format_bytes(n: float) -> str:
    for unit in ("bytes", "KB", "MB", "GB", "TB"):
        if abs(n) < 1000 or unit == "TB":
            return f"{n:,.0f} {unit}" if unit == "bytes" else f"{n:,.1f} {unit}"
        n /= 1000
    return f"{n:,.1f} TB"  # pragma: no cover


def check_disk_space(directory: Path, needed_bytes: int, *, reserved_bytes: int = 0) -> None:
    """507 unless ``needed_bytes`` fit while keeping the configured reserve free.

    ``reserved_bytes`` is space already promised to transfers still in progress.
    """
    free = free_bytes(directory)
    reserve = settings.DISK_FREE_RESERVE_BYTES
    available = free - reserve - reserved_bytes
    if needed_bytes > available:
        raise StorageError(
            507,
            f"Not enough free disk space: the file needs {format_bytes(needed_bytes)}, "
            f"the server disk has {format_bytes(free)} free, of which "
            f"{format_bytes(reserve)} is kept in reserve"
            + (f" and {format_bytes(reserved_bytes)} is reserved for imports in progress"
               if reserved_bytes else "")
            + ". Free up space or raise NANOPORE_DISK_FREE_RESERVE_BYTES knowingly.",
        )


def partial_files(directory: Optional[Path] = None) -> list[Path]:
    """Leftover ``.part`` files, e.g. from a server stopped during a transfer."""
    root = directory or samples_dir()
    if not root.exists():
        return []
    return [p for p in root.rglob(f".*{PARTIAL_SUFFIX}") if p.is_file()]


def storage_summary() -> dict[str, Any]:
    root = samples_dir()
    parts = partial_files(root)
    return {
        "samples_dir": str(root),
        "max_upload_bytes": settings.MAX_UPLOAD_BYTES,
        "ena_max_download_bytes": settings.ENA_MAX_DOWNLOAD_BYTES,
        "disk_free_reserve_bytes": settings.DISK_FREE_RESERVE_BYTES,
        "free_disk_bytes": free_bytes(root),
        "partial_files": len(parts),
        "partial_bytes": sum(p.stat().st_size for p in parts),
    }


# ── Names ────────────────────────────────────────────────────────────────────

def split_sequence_name(filename: str) -> tuple[str, str, bool]:
    """``"reads.fastq.gz"`` -> ``("reads", ".fastq", True)``.

    Raises a 415 ``StorageError`` for an unsupported extension. Only the final path
    component is used, so ``../x.fasta`` cannot escape the destination folder.
    """
    name = Path(filename or "").name
    gz = name.lower().endswith(".gz")
    stem = name[:-3] if gz else name
    suffix = Path(stem).suffix.lower()
    if suffix not in SEQUENCE_SUFFIXES:
        raise StorageError(
            415,
            f"Unsupported extension {suffix or '(none)'!r} on {name!r}; expected one of "
            f"{list(SEQUENCE_SUFFIXES)}, optionally followed by .gz",
        )
    return safe_base(stem[: -len(suffix)]), suffix, gz


def safe_base(text: str) -> str:
    base = _SAFE_NAME.sub("_", text).strip("._-")[:_MAX_BASE_LENGTH]
    return base or "sample"


def open_partial(directory: Path, prefix: str) -> tuple[int, Path]:
    """Create a new hidden ``.part`` file; returns ``(fd, path)``."""
    directory.mkdir(parents=True, exist_ok=True)
    fd, path = tempfile.mkstemp(dir=directory, prefix=f".{safe_base(prefix)}-",
                                suffix=PARTIAL_SUFFIX)
    return fd, Path(path)


def remove_quietly(path: Optional[Path]) -> None:
    if path is None:
        return
    try:
        path.unlink(missing_ok=True)
    except OSError:
        logger.exception("Could not remove partial file %s", path)


def finalize(partial: Path, directory: Path, base: str, suffix: str) -> Path:
    """Move ``partial`` to ``directory/base<suffix>`` or ``base_2<suffix>``, ...

    The final name is claimed with an exclusive create, so an existing file is never
    replaced, even by a concurrent upload choosing the same name.
    """
    for n in range(1, 10_000):
        candidate = directory / (f"{base}{suffix}" if n == 1 else f"{base}_{n}{suffix}")
        try:
            fd = os.open(candidate, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o644)
        except FileExistsError:
            continue
        os.close(fd)
        try:
            os.replace(partial, candidate)  # replaces only the placeholder we created
        except OSError:
            remove_quietly(candidate)
            raise
        return candidate
    raise StorageError(409, f"Could not find a free file name for {base}{suffix}")


def has_gzip_magic(path: Path) -> bool:
    with open(path, "rb") as fh:
        return fh.read(2) == GZIP_MAGIC


def detect_sequence_format(path: Path) -> Optional[str]:
    """'fasta' | 'fastq' from content (plain or gzip), or None."""
    from nanopore_pipeline.utils.sequence_io import detect_format
    try:
        fmt = detect_format(path)
    except Exception:  # noqa: BLE001 — any parse failure means "not a sequence file"
        return None
    value = getattr(fmt, "value", str(fmt)).lower()
    return value if value in {"fasta", "fastq"} else None


# ── Registration ─────────────────────────────────────────────────────────────

def register_new_sample(base: str, file_path: Path, source_format: str,
                        provenance: Optional[dict] = None,
                        description: str = "") -> int:
    """Insert a new Sample under ``base`` or ``base_2``, ...; return its id.

    ``DatabaseManager.register_sample`` returns an existing row for a repeated name,
    which is right for re-running the pipeline but wrong for a new file, so the row is
    inserted here. Defaults match ``register_sample``.
    """
    from nanopore_pipeline.api.endpoints import _get_database
    database = _get_database()
    for n in range(1, 10_000):
        name = base if n == 1 else f"{base}_{n}"
        session = database.session()
        try:
            if session.query(Sample.id).filter(Sample.sample_name == name).first():
                continue
            row = Sample(
                sample_name=name, file_path=str(file_path), description=description,
                total_reads=0, total_bases=0, mean_read_length=0.0, n50=0,
                mean_gc_content=0.0, assembly_performed=False, assembly_contigs=0,
                assembly_status="skipped", source_format=source_format,
                provenance=provenance,
            )
            session.add(row)
            session.commit()
            logger.info("Registered sample '%s' (id=%d) from %s", name, row.id, file_path)
            return row.id
        except IntegrityError:
            session.rollback()       # another request took the name meanwhile
            continue
        finally:
            session.close()
    raise StorageError(409, f"Could not find a free sample name for {base}")
