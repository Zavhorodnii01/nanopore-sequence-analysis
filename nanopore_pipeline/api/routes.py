"""The `/api` router specified in docs/API_CONTRACT.md.

The frontend in `frontend/` was written against that contract; the original endpoints
module implements a different, older surface (name-keyed sample routes, a synchronous
`/run`, no job polling, no paginated hits, no ontology lookup). Rather than rewrite the
older routes in place and break whatever already calls them, the contract surface lives
here under `/api` and is mounted alongside them. `docs/AUDIT_FINDINGS.md` F19 records
the divergence and this resolution.

Design notes worth stating:

* Sample routes are keyed on the integer `id`, not the name. Names are user-supplied
  and mutable; ids are stable, and the contract's compare route passes id lists.
* Analysis is asynchronous (202 + poll) because a run takes tens of minutes.
* Upload detects FASTA vs FASTQ from **content**. Two of the shipped `.fasta` files
  are in fact FASTQ (F1), so extension-based detection is known-wrong on this project's
  own data.
"""

from __future__ import annotations

import gzip
import shutil
import threading
from pathlib import Path
from typing import Any, Literal, Optional

from fastapi import APIRouter, HTTPException, Query, Request
from fastapi.responses import HTMLResponse
from pydantic import BaseModel, Field
from python_multipart.exceptions import MultipartParseError
from python_multipart.multipart import MultipartParser, parse_options_header
from starlette.requests import ClientDisconnect

from config import settings
from nanopore_pipeline.api import sample_storage
from nanopore_pipeline.api.jobs import JobRegistry
from nanopore_pipeline.api.sample_storage import StorageError
from nanopore_pipeline.models.database import (
    AlignmentHit, AMREntry, Sample, VirulenceFactorEntry,
)
from nanopore_pipeline.utils.logging_config import setup_logging

logger = setup_logging("api.routes")

router = APIRouter(prefix="/api", tags=["contract"])
jobs = JobRegistry()

# The upload size limit is settings.MAX_UPLOAD_BYTES (configurable, documented there),
# read per request. It replaced a fixed 500 MB cap that rejected ordinary Nanopore runs.
ACCEPTED_SUFFIXES = set(sample_storage.SEQUENCE_SUFFIXES)
# Room for multipart boundaries and part headers around the file itself.
_MULTIPART_OVERHEAD_BYTES = 1024 * 1024
# Non-file form fields are not used; anything beyond this is refused.
_MAX_OTHER_FIELD_BYTES = 64 * 1024
# Free space is re-checked after every this many bytes written.
_DISK_RECHECK_BYTES = 256 * 1024 * 1024


# ── Response models ───────────────────────────────────────────────────────────

class HealthOut(BaseModel):
    status: str
    version: str
    database: str
    tools: dict[str, Optional[str]]
    reference_databases: dict[str, dict[str, Any]]


class SampleSummaryOut(BaseModel):
    id: int
    sample_name: str
    file_path: Optional[str] = None
    source_format: Optional[str] = None
    total_reads: Optional[int] = None
    total_bases: Optional[int] = None
    mean_read_length: Optional[float] = None
    n50: Optional[int] = None
    mean_gc_content: Optional[float] = None
    created_at: Optional[str] = None
    risk_level: Optional[str] = None


class SampleListItemOut(SampleSummaryOut):
    # Annotation for the sample overview: where the sample came from, and the organism
    # when an archive record names it (a workflow result inherits it from its source).
    origin: Literal["upload", "archive", "workflow"] = "upload"
    organism: Optional[str] = None


class AssemblyThresholdsOut(BaseModel):
    min_assembly_coverage: float
    unicycler_min_coverage: float


class AssemblyOutcomeOut(BaseModel):
    status: str
    searched: str
    contigs: Optional[int] = None
    n50: Optional[int] = None
    total_bases: Optional[int] = None
    error: Optional[str] = None


class AssemblyDecisionOut(BaseModel):
    """Which assembler runs (or ran) and why. Mirrors ``selector.decision_record``.

    ``provisional`` is true for every automatic decision: the coverage cut-offs come from
    one strain and one run per coverage level (``threshold_basis``), not a validation.
    """

    requested: str
    selected: str
    decided_by: str
    sample_composition: Optional[str] = None
    genome_size_bp: Optional[int] = None
    estimated_coverage: Optional[float] = None
    assembler_input_bases: Optional[int] = None
    min_read_length: int
    reason: str
    thresholds: Optional[AssemblyThresholdsOut] = None
    provisional: bool
    threshold_basis: Optional[str] = None
    flye_mode: Optional[str] = None
    flye_genome_size: Optional[str] = None
    outcome: Optional[AssemblyOutcomeOut] = None


class AssemblyPreviewOut(AssemblyDecisionOut):
    """``GET .../assembly-decision``: the automatic decision before any job starts."""

    selected_tool_available: Optional[bool] = None   # None when no assembler is selected
    total_bases: int
    total_reads: int


class SampleDetailOut(SampleSummaryOut):
    hit_counts: dict[str, Optional[int]] = Field(default_factory=dict)
    provenance: Optional[dict[str, Any]] = None
    # Decision of the last analysis that reached the report stage; None before any
    # such run (or for runs made before the decision was recorded).
    assembly_decision: Optional[AssemblyDecisionOut] = None


class JobOut(BaseModel):
    job_id: str
    sample_id: int
    status: str
    stage: str
    progress: float
    started_at: Optional[str] = None
    finished_at: Optional[str] = None
    error: Optional[str] = None
    assembly: Optional[AssemblyDecisionOut] = None


class AnalyseRequest(BaseModel):
    tool: Literal["blastn"] = "blastn"
    # "auto" decides from estimated coverage and needs sample_composition; a single
    # isolate also needs genome_size_bp (see _check_auto_request).
    assembler: Literal["none", "flye", "unicycler", "auto"] = "none"
    sample_composition: Optional[Literal["single_isolate", "mixed_or_unknown"]] = None
    genome_size_bp: Optional[int] = None
    min_identity: Optional[float] = Field(default=None, ge=0, le=100)
    min_coverage: Optional[float] = Field(default=None, ge=0, le=100)
    run_virulence: bool = True
    run_amr: bool = True


class HitsPageOut(BaseModel):
    total: int
    limit: int
    offset: int
    items: list[dict[str, Any]]


class AROOut(BaseModel):
    aro_accession: str
    aro_name: Optional[str] = None
    definition: Optional[str] = None
    drug_classes: list[str] = Field(default_factory=list)
    resistance_mechanism: Optional[str] = None


class CategoryProfileOut(BaseModel):
    """One functional category's evidence within a sample.

    Field names and types mirror ``CategoryProfile.as_dict`` exactly. Note the
    rename: the dataclass attribute is ``unique_genes`` but the wire field is
    ``gene_count``, and ``gene_names`` is serialised as ``genes``.
    """

    category: str
    source: str
    vfc_id: Optional[str] = None
    gene_count: int
    hit_count: int
    read_count: int
    mean_identity: float
    mean_gene_coverage: float
    # Abundance measures are only interpretable for read input; see
    # `abundance_interpretable` on the enclosing response (F25).
    rpk: float
    rpkm: float
    reads_per_kb_per_gb: float
    genes: list[str] = Field(default_factory=list)


class GeneCallOut(BaseModel):
    """A single gene call. Mirrors ``GeneCall.as_dict``."""

    gene_id: str
    gene_name: str
    product: Optional[str] = None
    category: str
    source: str
    organism: Optional[str] = None
    identity: float
    gene_coverage: float
    read_count: int
    reads_per_kb_per_gb: float
    aro_accession: Optional[str] = None
    drug_classes: list[str] = Field(default_factory=list)
    resistance_mechanism: Optional[str] = None


class SampleClassificationOut(BaseModel):
    """The sample-level classification, including the risk assessment.

    Named for its source dataclass ``SampleClassification``. The legacy
    ``endpoints.ClassificationOut`` is a different, smaller shape; keeping the
    names distinct stops FastAPI from emitting module-qualified schema names
    like ``nanopore_pipeline__api__routes__ClassificationOut``, which would
    leak Python module paths into every generated client.

    This endpoint previously had no response model, which meant the risk
    payload — the most consequential thing the API returns — was undocumented
    in the OpenAPI schema and unvalidated on the way out (F38).

    ``risk_score`` is the plain sum of the contributions on a 0-100 scale. The weights
    add up to exactly 100, so the score is never capped and equal scores mean equal
    evidence. The ``risk_score_unclamped`` and ``risk_score_saturated`` fields of the
    earlier 165-point scale no longer exist.

    ``virulence_categories`` and ``drug_classes`` are count maps (category or
    drug class to the number of contributing genes), not lists.
    """

    sample_id: int
    risk_score: float
    risk_level: str
    risk_rationale: list[str] = Field(default_factory=list)
    virulence_categories: dict[str, int] = Field(default_factory=dict)
    drug_classes: dict[str, int] = Field(default_factory=dict)
    last_line_drug_classes: list[str] = Field(default_factory=list)
    caveats: list[str] = Field(default_factory=list)
    input_kind: str
    abundance_interpretable: bool
    categories: list[CategoryProfileOut] = Field(default_factory=list)
    genes: list[GeneCallOut] = Field(default_factory=list)


# ── Helpers ───────────────────────────────────────────────────────────────────

def _session():
    from nanopore_pipeline.api.endpoints import _get_database
    return _get_database().session()


def _iso(dt) -> Optional[str]:
    if dt is None:
        return None
    if not hasattr(dt, "isoformat"):
        return str(dt)
    # SQLite drops tzinfo on read. Every stored timestamp is written as UTC
    # (models.database defaults), so a naive value is UTC and is labelled as such;
    # without the "Z" a browser parses it as local time (1 h off in Poland in winter).
    if getattr(dt, "tzinfo", None) is None and hasattr(dt, "hour"):
        return dt.isoformat() + "Z"
    return dt.isoformat().replace("+00:00", "Z")


def _sample_or_404(session, sample_id: int) -> Sample:
    sample = session.get(Sample, sample_id)
    if sample is None:
        raise HTTPException(status_code=404, detail=f"No sample with id {sample_id}")
    staged = (sample.provenance or {}).get('staged_workflow') or {}
    if staged and staged.get('status') != 'complete':
        raise HTTPException(status_code=409, detail='This analysis did not complete; its partial results are unavailable.')
    return sample


def _failure(sample: Sample) -> Optional[dict]:
    """The recorded failure of a sample's analysis, if it failed before the search.

    A failed sample is listed (so the failure is visible) but has no hits, profile,
    score or report: empty hits must never be shown as a Low result.
    """
    failure = (sample.provenance or {}).get('failure')
    return failure if isinstance(failure, dict) else None


def _reject_failed(sample: Sample) -> None:
    failure = _failure(sample)
    if failure is not None:
        raise HTTPException(status_code=409, detail='This analysis failed before the gene search, '
                            'so it has no results: ' + str(failure.get('message', 'no reason recorded')))


def _require_complete_search(sample: Sample) -> dict:
    _reject_failed(sample)
    staged = (sample.provenance or {}).get('staged_workflow') or {}
    if staged and not (staged.get('run_virulence') and staged.get('run_amr')):
        raise HTTPException(status_code=409, detail='Both VFDB and CARD must be searched for a combined classification or report.')
    return staged


def _check_auto_request(assembler: str, sample_composition: Optional[str],
                        genome_size_bp: Optional[int]) -> None:
    """422 unless the automatic-selection inputs are complete and consistent."""
    if assembler != "auto":
        if sample_composition is not None or genome_size_bp is not None:
            raise HTTPException(
                status_code=422,
                detail="sample_composition and genome_size_bp are used only by automatic "
                       "assembler selection (assembler='auto'); remove them or choose auto.",
            )
        return
    if sample_composition is None:
        raise HTTPException(
            status_code=422,
            detail="Automatic assembler selection needs sample_composition: "
                   "'single_isolate' with genome_size_bp, or 'mixed_or_unknown'.",
        )
    if sample_composition == "mixed_or_unknown":
        if genome_size_bp is not None:
            raise HTTPException(
                status_code=422,
                detail="genome_size_bp applies to a single isolate only. A mixed or unknown "
                       "sample has no single genome size, so automatic selection aligns the "
                       "raw reads without assembly.",
            )
        return
    low, high = settings.AUTO_GENOME_SIZE_MIN_BP, settings.AUTO_GENOME_SIZE_MAX_BP
    if genome_size_bp is None:
        raise HTTPException(
            status_code=422,
            detail="A single isolate needs its expected genome size (genome_size_bp) to "
                   "estimate coverage, e.g. about 5,000,000 for E. coli or 2,800,000 for "
                   "S. aureus.",
        )
    if not low <= genome_size_bp <= high:
        raise HTTPException(
            status_code=422,
            detail=f"genome_size_bp must be between {low:,} and {high:,} bp for a single "
                   f"microbial isolate, got {genome_size_bp:,}.",
        )


# Read lengths per input file, so that the website preview and the analysis request
# parse a large upload once. Keyed on path, size and mtime: a changed file is re-read.
_LENGTHS_CACHE: dict[tuple, Any] = {}
_LENGTHS_LOCK = threading.Lock()


def _input_stats(path: Path):
    from nanopore_pipeline.utils.sequence_io import compute_stats
    st = path.stat()
    key = (str(path.resolve()), st.st_size, st.st_mtime_ns)
    with _LENGTHS_LOCK:
        cached = _LENGTHS_CACHE.get(key)
    if cached is None:
        cached = compute_stats(path)
        with _LENGTHS_LOCK:
            _LENGTHS_CACHE.clear()          # one entry is enough for one analyst
            _LENGTHS_CACHE[key] = cached
    return cached


def _auto_decision(path: Path, sample_composition: str, genome_size_bp: Optional[int]):
    """The automatic decision with exactly the inputs AssemblyStep uses."""
    from nanopore_pipeline.assembly.selector import choose_assembler, decision_record
    from nanopore_pipeline.utils.input_kind import classify_input
    stats = _input_stats(path)
    choice = choose_assembler(
        stats.lengths, genome_size_bp,
        input_kind=classify_input(stats.total_reads, stats.mean_read_length, stats.n50),
    )
    record = decision_record("auto", choice, sample_composition=sample_composition,
                             genome_size_bp=genome_size_bp)
    return record, stats


def _assembler_available(assembler: str) -> bool:
    from nanopore_pipeline.assembly.flye_wrapper import FlyeAssembler
    from nanopore_pipeline.assembly.unicycler_wrapper import UnicyclerAssembler
    return (FlyeAssembler()._check_flye_installed() if assembler == "flye"
            else UnicyclerAssembler.is_available())


def _stored_assembly_decision(sample_name: str) -> Optional[dict]:
    import json
    from nanopore_pipeline.reporter.visualisation import ASSEMBLY_DECISION_SUFFIX
    path = Path(settings.RESULTS_DIR) / f"{sample_name}{ASSEMBLY_DECISION_SUFFIX}"
    if not path.exists():
        return None
    try:
        return json.loads(path.read_text())
    except (OSError, ValueError):
        logger.warning("Unreadable assembly decision file %s", path)
        return None


def _risk_level_for(sample_id: int) -> Optional[str]:
    """Latest stored risk level, or None if the sample was never classified.

    None means "not analysed" and must not be rendered as a low risk — the distinction
    between an absent analysis and a negative result is load-bearing (F17).
    """
    from nanopore_pipeline.models.database import ClassificationResult
    # Risk is a sample-level property (F12), but it is persisted on every
    # classification row. Rather than trust an arbitrary row, take the most severe
    # value present: understating risk is the failure mode that matters.
    severity = {"Critical": 4, "High": 3, "Medium": 2, "Low": 1}
    session = _session()
    try:
        rows = [r[0] for r in session.query(ClassificationResult.risk_level)
                .filter(ClassificationResult.sample_id == sample_id).all() if r[0]]
        if not rows:
            return None
        return max(rows, key=lambda lvl: severity.get(lvl, 0))
    except Exception:
        # A missing column or table must not take the sample list down with it.
        logger.exception("Could not read risk level for sample_id=%d", sample_id)
        return None
    finally:
        session.close()


def _detect_format(path: Path) -> Optional[str]:
    """Return 'fasta' | 'fastq' from file content, or None if neither.

    Delegates to the project's own detector so the API and the pipeline cannot
    disagree about what a file is. Content-based because extensions lie (F1).
    """
    from nanopore_pipeline.utils.sequence_io import detect_format
    try:
        fmt = detect_format(path)
    except Exception:
        return None
    value = getattr(fmt, "value", str(fmt)).lower()
    return value if value in {"fasta", "fastq"} else None


# ── Endpoints ─────────────────────────────────────────────────────────────────

@router.get("/health", response_model=HealthOut)
def health() -> HealthOut:
    import shutil as _sh
    import subprocess

    def version_of(binary: str, flag: str = "-version") -> Optional[str]:
        exe = _sh.which(binary)
        if exe is None:
            return None
        try:
            out = subprocess.run([exe, flag], capture_output=True, text=True, timeout=10)
            first = (out.stdout or out.stderr).strip().splitlines()
            return first[0] if first else "present"
        except (subprocess.SubprocessError, OSError):
            return "present"

    db_state, refs = "connected", {}
    session = _session()
    try:
        refs = {
            "vfdb": {"records": session.query(VirulenceFactorEntry).count(), "loaded": True},
            "card": {"records": session.query(AMREntry).count(), "loaded": True},
        }
        for key in refs:
            refs[key]["loaded"] = refs[key]["records"] > 0
    except Exception:
        db_state = "unavailable"
        logger.exception("Health check could not reach the database")
    finally:
        session.close()

    return HealthOut(
        status="ok" if db_state == "connected" else "degraded",
        version="1.0", database=db_state,
        tools={"blastn": version_of("blastn"), "diamond": version_of("diamond", "--version"),
               "flye": version_of("flye", "--version")},
        reference_databases=refs,
    )


def _organism_text(value: Any) -> Optional[str]:
    """Provenance stores one organism, or a list for a sample built from several."""
    if isinstance(value, (list, tuple)):
        names = [str(v) for v in value if v]
        return "; ".join(names) or None
    return str(value) if value else None


def _origin_and_organism(sample: Sample, by_id: dict[int, Sample]) -> tuple[str, Optional[str]]:
    provenance = sample.provenance or {}
    staged = provenance.get('staged_workflow')
    if staged:
        source = by_id.get(staged.get('source_sample_id'))
        organism = ((source.provenance or {}).get('organism')
                    if source is not None else None)
        return "workflow", _organism_text(organism)
    if provenance.get('database'):
        return "archive", _organism_text(provenance.get('organism'))
    return "upload", None


@router.get("/samples", response_model=list[SampleListItemOut])
def list_samples() -> list[SampleListItemOut]:
    session = _session()
    try:
        rows = session.query(Sample).order_by(Sample.id).all()
        by_id = {s.id: s for s in rows}
        items = []
        for s in rows:
            staged = (s.provenance or {}).get('staged_workflow')
            if staged and staged.get('status') != 'complete':
                continue
            origin, organism = _origin_and_organism(s, by_id)
            items.append(SampleListItemOut(
                id=s.id, sample_name=s.sample_name, file_path=s.file_path,
                source_format=s.source_format, total_reads=s.total_reads,
                total_bases=s.total_bases, mean_read_length=s.mean_read_length,
                n50=s.n50, mean_gc_content=s.mean_gc_content,
                created_at=_iso(s.created_at), risk_level=_risk_level_for(s.id),
                origin=origin, organism=organism,
            ))
        return items
    finally:
        session.close()


@router.get("/samples/{sample_id}", response_model=SampleDetailOut)
def get_sample(sample_id: int) -> SampleDetailOut:
    session = _session()
    try:
        s = _sample_or_404(session, sample_id)
        vf = (session.query(AlignmentHit)
              .filter(AlignmentHit.sample_id == sample_id,
                      AlignmentHit.hit_type == "VF").count())
        amr = (session.query(AlignmentHit)
               .filter(AlignmentHit.sample_id == sample_id,
                       AlignmentHit.hit_type == "AMR").count())
        staged = (s.provenance or {}).get('staged_workflow') or {}
        if (staged and not staged.get('run_virulence')) or _failure(s) is not None:
            vf = None
        if (staged and not staged.get('run_amr')) or _failure(s) is not None:
            amr = None
        return SampleDetailOut(
            id=s.id, sample_name=s.sample_name, file_path=s.file_path,
            source_format=s.source_format, total_reads=s.total_reads,
            total_bases=s.total_bases, mean_read_length=s.mean_read_length,
            n50=s.n50, mean_gc_content=s.mean_gc_content,
            created_at=_iso(s.created_at), risk_level=_risk_level_for(s.id),
            hit_counts={"virulence": vf, "amr": amr}, provenance=s.provenance,
            assembly_decision=_stored_assembly_decision(s.sample_name),
        )
    finally:
        session.close()


class _UploadSink:
    """Receives one multipart body and streams the ``file`` part to a ``.part`` file.

    The body is parsed incrementally (python-multipart callbacks) as it arrives, so the
    file is neither held in memory nor first spooled to the OS temp directory, which
    ``UploadFile`` does and which would need twice the disk space for a large run.
    """

    def __init__(self, dest_dir: Path, max_bytes: int) -> None:
        self.dest_dir, self.max_bytes = dest_dir, max_bytes
        self.partial: Optional[Path] = None
        self.base = self.suffix = ""
        self.claims_gzip = False
        self.size = 0
        self._fh = None
        self._in_file = False
        self._headers: dict[bytes, bytes] = {}
        self._field = self._value = b""
        self._other_bytes = 0
        self._next_disk_check = _DISK_RECHECK_BYTES
        self.complete = False
        self.file_complete = False

    def callbacks(self) -> dict:
        return {
            "on_part_begin": self._part_begin,
            "on_header_field": self._header_field,
            "on_header_value": self._header_value,
            "on_header_end": self._header_end,
            "on_headers_finished": self._headers_finished,
            "on_part_data": self._part_data,
            "on_part_end": self._part_end,
            "on_end": self._end,
        }

    def _part_begin(self) -> None:
        self._headers, self._in_file = {}, False

    def _header_field(self, data: bytes, start: int, end: int) -> None:
        self._field += data[start:end]
        if len(self._field) > 16384:
            raise StorageError(422, "Multipart header is too large.")

    def _header_value(self, data: bytes, start: int, end: int) -> None:
        self._value += data[start:end]
        if len(self._value) > 16384:
            raise StorageError(422, "Multipart header is too large.")

    def _header_end(self) -> None:
        self._headers[self._field.strip().lower()] = self._value.strip()
        self._field = self._value = b""

    def _headers_finished(self) -> None:
        _, params = parse_options_header(self._headers.get(b"content-disposition"))
        if params.get(b"name") != b"file":
            return
        if self.partial is not None:
            raise StorageError(422, "Send exactly one file in the form field 'file'.")
        filename = params.get(b"filename")
        if not filename:
            raise StorageError(422, "The form field 'file' carries no file name.")
        self.base, self.suffix, self.claims_gzip = sample_storage.split_sequence_name(
            filename.decode("utf-8", errors="replace"))
        fd, self.partial = sample_storage.open_partial(self.dest_dir, "upload")
        self._fh = open(fd, "wb")
        self._in_file = True

    def _part_data(self, data: bytes, start: int, end: int) -> None:
        n = end - start
        if not self._in_file:
            self._other_bytes += n
            if self._other_bytes > _MAX_OTHER_FIELD_BYTES:
                raise StorageError(422, "Unexpected form fields; send only 'file'.")
            return
        self.size += n
        if self.size > self.max_bytes:
            raise StorageError(
                413,
                f"File exceeds the server's upload limit of "
                f"{sample_storage.format_bytes(self.max_bytes)} "
                f"(NANOPORE_MAX_UPLOAD_BYTES).",
            )
        self._fh.write(data[start:end])
        if self.size >= self._next_disk_check:
            self._next_disk_check += _DISK_RECHECK_BYTES
            sample_storage.check_disk_space(self.dest_dir, 0)

    def _part_end(self) -> None:
        if self._in_file:
            self._fh.close()
            self._fh, self._in_file = None, False
            self.file_complete = True

    def _end(self) -> None:
        self.complete = True

    def close(self) -> None:
        if self._fh is not None:
            self._fh.close()
            self._fh = None

    def discard(self) -> None:
        self.close()
        sample_storage.remove_quietly(self.partial)
        self.partial = None


_UPLOAD_OPENAPI = {
    "requestBody": {
        "required": True,
        "content": {"multipart/form-data": {"schema": {
            "type": "object", "required": ["file"],
            "properties": {"file": {
                "type": "string", "format": "binary",
                "description": "FASTA or FASTQ, optionally gzip-compressed (.gz).",
            }},
        }}},
    },
}


@router.post("/samples/upload", status_code=201, response_model=SampleDetailOut,
             openapi_extra=_UPLOAD_OPENAPI,
             responses={413: {"description": "File larger than MAX_UPLOAD_BYTES"},
                        415: {"description": "Not a FASTA/FASTQ (optionally .gz) file"},
                        507: {"description": "Not enough free disk space"}})
async def upload_sample(request: Request) -> SampleDetailOut:
    """Stream one read file to disk, validate it, then register a new sample.

    Size and free disk are checked from ``Content-Length`` before any byte is
    written, and again while writing. The file gets a name no existing file has and
    the sample a name no existing sample has; nothing is overwritten or reused.
    """
    ctype, params = parse_options_header(request.headers.get("content-type"))
    boundary = params.get(b"boundary")
    if ctype != b"multipart/form-data" or not boundary:
        raise HTTPException(
            status_code=422,
            detail="Send the file as multipart/form-data in a form field named 'file'.")

    dest_dir = sample_storage.samples_dir()
    max_bytes = settings.MAX_UPLOAD_BYTES
    try:
        declared = int(request.headers["content-length"]) \
            if "content-length" in request.headers else None
    except ValueError:
        raise HTTPException(status_code=400, detail="Invalid Content-Length header.")
    try:
        if declared is not None and declared > max_bytes + _MULTIPART_OVERHEAD_BYTES:
            raise StorageError(
                413,
                f"File is about {sample_storage.format_bytes(declared)}; the server's "
                f"upload limit is {sample_storage.format_bytes(max_bytes)} "
                f"(NANOPORE_MAX_UPLOAD_BYTES).",
            )
        sample_storage.check_disk_space(dest_dir, declared or 0)
    except StorageError as exc:
        raise HTTPException(status_code=exc.status_code, detail=exc.detail) from exc

    sink = _UploadSink(dest_dir, max_bytes)
    final: Optional[Path] = None
    try:
        parser = MultipartParser(boundary, sink.callbacks())
        async for chunk in request.stream():
            parser.write(chunk)
        parser.finalize()
        sink.close()
        if not sink.complete or not sink.file_complete:
            raise StorageError(422, "Incomplete multipart upload; no sample was registered.")
        if sink.partial is None:
            raise StorageError(422, "No file received in the form field 'file'.")

        is_gzip = sample_storage.has_gzip_magic(sink.partial)
        if sink.claims_gzip and not is_gzip:
            raise StorageError(415, "The file name ends in .gz but the content is not "
                                    "gzip-compressed.")
        fmt = sample_storage.detect_sequence_format(sink.partial)
        if fmt is None:
            raise StorageError(415, "Content is neither FASTA nor FASTQ (first record "
                                    "starts with neither '>' nor '@')")
        # Keep the .gz suffix truthful: gzip content always ends in .gz on disk.
        suffix = sink.suffix + (".gz" if is_gzip else "")
        final = sample_storage.finalize(sink.partial, dest_dir, sink.base, suffix)
        sink.partial = None
        # The detected format is stored, not re-derived on read: the detection is the
        # only evidence of what the file actually contains (F1).
        sample_id = sample_storage.register_new_sample(sink.base, final, fmt)
    except StorageError as exc:
        sink.discard()
        sample_storage.remove_quietly(final)
        raise HTTPException(status_code=exc.status_code, detail=exc.detail) from exc
    except MultipartParseError as exc:
        sink.discard()
        raise HTTPException(status_code=422, detail=f"Malformed multipart body: {exc}") from exc
    except ClientDisconnect:
        sink.discard()
        logger.info("Upload cancelled by the client; partial file removed")
        raise HTTPException(status_code=400, detail="Upload cancelled by the client.")
    except BaseException:
        sink.discard()
        sample_storage.remove_quietly(final)
        raise
    return get_sample(sample_id)


class StorageOut(BaseModel):
    samples_dir: str
    max_upload_bytes: int
    ena_max_download_bytes: int
    disk_free_reserve_bytes: int
    free_disk_bytes: int
    # Leftover hidden .part files (a server stopped mid-transfer); not removed
    # automatically because a transfer may still be writing them.
    partial_files: int
    partial_bytes: int


@router.get("/storage", response_model=StorageOut)
def storage_info() -> StorageOut:
    """Upload/import limits and free disk space, so the website shows the server's real
    limits instead of a copy that can drift."""
    return StorageOut(**sample_storage.storage_summary())


@router.post("/samples/{sample_id}/analyse", status_code=202, response_model=JobOut)
def analyse_sample(sample_id: int, request: AnalyseRequest | None = None) -> JobOut:
    request = request or AnalyseRequest()
    session = _session()
    try:
        sample = _sample_or_404(session, sample_id)
        sample_name, file_path = sample.sample_name, sample.file_path
    finally:
        session.close()

    if not file_path or not Path(file_path).exists():
        raise HTTPException(
            status_code=400,
            detail=f"Sample {sample_id} has no readable file at {file_path!r}",
        )

    _check_auto_request(request.assembler, request.sample_composition, request.genome_size_bp)
    if request.assembler == "auto":
        # Decide now, so the job shows the decision from the start and an unavailable
        # tool is reported before a job exists. AssemblyStep recomputes it from the
        # reads it parses and fails rather than run a different assembler.
        decision, _ = _auto_decision(Path(file_path), request.sample_composition,
                                     request.genome_size_bp)
    else:
        from nanopore_pipeline.assembly.selector import decision_record
        decision = decision_record(request.assembler)
    selected = decision["selected"]

    if selected != "none" and not _assembler_available(selected):
        prefix = ("Automatic selection chose "
                  f"{selected.capitalize()} ({decision['reason']}), but it"
                  if request.assembler == "auto" else selected.capitalize())
        raise HTTPException(
            status_code=503,
            detail=f"{prefix} is not installed on the server. "
                   "Choose an available assembler or no assembly.",
        )

    def work(job) -> dict:
        from nanopore_pipeline.pipeline.config import PipelineConfig
        from nanopore_pipeline.pipeline_runner import PipelineRunner

        config = PipelineConfig(
            sample_name=sample_name, fasta_path=Path(file_path),
            align_virulence=request.run_virulence,
            align_resistance=request.run_amr,
            min_identity=request.min_identity,
            min_gene_coverage=request.min_coverage,
            assembler=request.assembler,
            require_assembly_success=selected != "none",
            sample_composition=request.sample_composition,
            genome_size_bp=request.genome_size_bp,
            expected_auto_assembler=selected if request.assembler == "auto" else None,
        )
        def report_stage(stage: str) -> None:
            # Registration shares the statistics/assembly progress interval. An automatic
            # "no assembly" decision still enters AssemblyStep, but there is nothing to show.
            if stage == "sample_registration" or (
                    stage == "assembly" and request.assembler == "auto" and selected == "none"):
                return
            jobs.advance(job, stage)

        result = PipelineRunner().run(config, on_stage=report_stage)
        # The pipeline's own record (with the assembly outcome) replaces the preview.
        if getattr(result, "assembly_decision", None):
            jobs.set_assembly(job, result.assembly_decision)
        return {"status": getattr(result, "status", "unknown"),
                "report_path": str(getattr(result, "report_path", "") or "")}

    job = jobs.submit(sample_id, work)
    jobs.set_initial_assembly(job, decision)
    return JobOut(**job.as_dict())


@router.get("/samples/{sample_id}/assembly-decision", response_model=AssemblyPreviewOut)
def preview_assembly_decision(
    sample_id: int,
    sample_composition: Literal["single_isolate", "mixed_or_unknown"] = Query(...),
    genome_size_bp: Optional[int] = Query(default=None),
) -> AssemblyPreviewOut:
    """What assembler='auto' would choose for this sample, without running anything.

    Uses the same function and inputs as the analysis itself, so the decision shown here
    is the one the pipeline makes (it refuses to run a different one).
    """
    _check_auto_request("auto", sample_composition, genome_size_bp)
    session = _session()
    try:
        sample = _sample_or_404(session, sample_id)
        file_path = sample.file_path
    finally:
        session.close()
    if not file_path or not Path(file_path).exists():
        raise HTTPException(
            status_code=400,
            detail=f"Sample {sample_id} has no readable file at {file_path!r}",
        )
    decision, stats = _auto_decision(Path(file_path), sample_composition, genome_size_bp)
    selected = decision["selected"]
    return AssemblyPreviewOut(
        **decision,
        selected_tool_available=None if selected == "none" else _assembler_available(selected),
        total_bases=stats.total_bases, total_reads=stats.total_reads,
    )


@router.get("/jobs/{job_id}", response_model=JobOut)
def get_job(job_id: str) -> JobOut:
    job = jobs.get(job_id)
    if job is None:
        raise HTTPException(status_code=404, detail=f"No job with id {job_id}")
    return JobOut(**job.as_dict())


def _searched_contigs(sample: Sample) -> bool:
    """Whether the stored hits come from contigs assembled from this sample's reads.

    The read statistics then describe the reads, not what was searched, so they cannot
    reveal the assembly: a result stored outside the staged workflow (a command-line or
    imported run) is recognised by its recorded assembly.
    """
    staged = (sample.provenance or {}).get('staged_workflow') or {}
    if staged:
        return staged.get('searched') == 'contigs'
    return ((sample.assembly_status or '').endswith('success')   # flye_success, unicycler_success, success
            and bool(sample.assembly_contigs))


def _classify_live(sample_id: int):
    """``(classification, searched assembled contigs)`` computed now from the stored hits.

    The one source of the sample page, the saved report and the report pages, so
    they cannot show different scores. Nothing is persisted.
    """
    from nanopore_pipeline.api.endpoints import _get_classifier
    session = _session()
    try:
        sample = _sample_or_404(session, sample_id)
        staged = _require_complete_search(sample)
        contigs = _searched_contigs(sample)
        if not staged:
            from nanopore_pipeline.models.database import ClassificationResult
            has_hits = session.query(AlignmentHit).filter_by(sample_id=sample_id).first() is not None
            has_classification = session.query(ClassificationResult).filter_by(sample_id=sample_id).first() is not None
            if not has_hits and not has_classification:
                raise HTTPException(status_code=409, detail='No completed analysis is available for this sample.')
    finally:
        session.close()
    try:
        return _get_classifier().classify_sample(sample_id, persist=False), contigs
    except ValueError as exc:
        # e.g. read statistics absent — a precondition failure, not a server fault.
        raise HTTPException(status_code=400, detail=str(exc)) from exc


@router.get("/samples/{sample_id}/classification", response_model=SampleClassificationOut)
def get_classification(sample_id: int) -> dict:
    classification, contigs = _classify_live(sample_id)
    result = classification.as_dict()
    if contigs:
        result['input_kind'] = 'assembly'
        result['abundance_interpretable'] = False
        result['caveats'].append('Searched assembled contigs; abundance is not interpretable and genes missing from the assembly may still be present in the original sample.')
    return result


@router.get("/samples/{sample_id}/hits", response_model=HitsPageOut)
def get_hits(
    sample_id: int,
    type: Literal["virulence", "amr"] = Query(...),
    limit: int = Query(50, ge=1, le=500),
    offset: int = Query(0, ge=0),
) -> HitsPageOut:
    hit_type = "VF" if type == "virulence" else "AMR"
    session = _session()
    try:
        sample = _sample_or_404(session, sample_id)
        _reject_failed(sample)
        staged = (sample.provenance or {}).get('staged_workflow') or {}
        if staged and not staged.get('run_virulence' if type == 'virulence' else 'run_amr'):
            raise HTTPException(status_code=409, detail='This database was not searched in this workflow.')
        q = (session.query(AlignmentHit)
             .filter(AlignmentHit.sample_id == sample_id,
                     AlignmentHit.hit_type == hit_type))
        total = q.count()
        rows = q.order_by(AlignmentHit.bitscore.desc()).limit(limit).offset(offset).all()

        items = []
        for h in rows:
            ref = h.vf_entry if hit_type == "VF" else h.amr_entry
            items.append({
                "query_id": h.query_id,
                # The reference identifier, not the row's primary key: an accession is
                # what a reader can look up.
                "reference_id": h.subject_accession or h.subject_id,
                "gene_name": getattr(ref, "gene_name", None),
                "identity": h.percent_identity,
                "gene_coverage": h.subject_coverage,
                "query_coverage": h.query_coverage,
                "alignment_length": h.alignment_length,
                "evalue": h.evalue,
                "bitscore": h.bitscore,
                "category": (getattr(ref, "category", None) if hit_type == "VF"
                             else getattr(ref, "drug_class", None)),
                # Explicit, because an unresolved hit is invisible to classification
                # and the reader deserves to know it exists (F18).
                "reference_resolved": ref is not None,
            })
        return HitsPageOut(total=total, limit=limit, offset=offset, items=items)
    finally:
        session.close()


# More series than this make the grouped chart unreadable; the limit is shown in the UI.
MAX_COMPARE_SAMPLES = 6


@router.get("/compare")
def compare(sample_ids: str = Query(..., description="Comma-separated sample ids")) -> dict:
    try:
        ids = [int(x) for x in sample_ids.split(",") if x.strip()]
    except ValueError as exc:
        raise HTTPException(
            status_code=400, detail=f"sample_ids must be comma-separated integers: {exc}"
        ) from exc
    if len(ids) < 2 or len(ids) > MAX_COMPARE_SAMPLES:
        # Refusing is honest, whereas silently comparing a subset is not.
        raise HTTPException(
            status_code=400,
            detail=(f"Between 2 and {MAX_COMPARE_SAMPLES} sample ids are required; "
                    f"received {len(ids)}"),
        )
    if len(set(ids)) != len(ids):
        raise HTTPException(status_code=400, detail="Each sample id may appear only once")

    from nanopore_pipeline.utils.input_kind import classify_input

    session = _session()
    try:
        rows = [_sample_or_404(session, i) for i in ids]
        # The comparison is expressed in reads_per_kb_per_gb, so it is only quantitative
        # when ALL samples are read-level. Comparing an assembly against reads compares
        # a gene-length artefact against a depth measurement (F25); the client is told so
        # rather than being left to present a fold change that means nothing.
        samples = []
        kinds = []
        for s in rows:
            _require_complete_search(s)
            kind = ('assembly' if _searched_contigs(s) else
                    classify_input(s.total_reads, s.mean_read_length, s.n50))
            kinds.append(kind)
            samples.append({"id": s.id, "name": s.sample_name, "input_kind": kind})
    finally:
        session.close()

    from nanopore_pipeline.api.endpoints import _get_classifier
    try:
        result = _get_classifier().compare_many(ids)
    except ValueError as exc:
        # Raised when a sample was never classified — see F17.
        raise HTTPException(status_code=400, detail=str(exc)) from exc

    categories = result.get("categories", result) if isinstance(result, dict) else result
    comparable = all(k == "reads" for k in kinds)
    payload = {
        "samples": samples,
        "categories": categories,
        "abundance_comparable": comparable,
    }
    if not comparable:
        payload["caveat"] = (
            "At least one sample is not read-level input, so these values are not a "
            "quantitative comparison: an assembly aligns once per reference gene "
            "irrespective of copy number, making reads/kb/Gb a function of reference "
            "gene length. Treat the result as shared/unique gene presence only."
        )
    return payload


@router.get("/reference/aro/{aro_accession:path}", response_model=AROOut)
def get_aro(aro_accession: str) -> AROOut:
    from nanopore_pipeline.utils.accessions import aro_accession as normalise
    key = normalise(aro_accession) or aro_accession
    session = _session()
    try:
        entry = (session.query(AMREntry)
                 .filter(AMREntry.aro_accession == key).first())
        if entry is None:
            raise HTTPException(status_code=404, detail=f"No CARD entry for {key}")
        classes = entry.drug_classes
        if isinstance(classes, str):
            import json
            try:
                classes = json.loads(classes)
            except ValueError:
                classes = [classes]
        return AROOut(
            aro_accession=key, aro_name=entry.aro_name,
            definition=getattr(entry, "aro_definition", None),
            drug_classes=list(classes or []),
            resistance_mechanism=entry.resistance_mechanism,
        )
    finally:
        session.close()


def _search_thresholds(provenance: Optional[dict], hit_type: str) -> dict:
    """Filters recorded for one hit set; a value that was not recorded is ``None``.

    The current settings are never used as a stand-in: they may differ from what an
    earlier or imported search applied, and the page then says "not supplied".
    """
    provenance = provenance or {}
    recorded = (provenance.get("search_thresholds") or {}).get(hit_type)
    if recorded is None:
        # Workflow results saved before thresholds were recorded with the hits.
        staged = provenance.get("staged_workflow") or {}
        recorded = {"min_identity": staged.get("effective_min_identity"),
                    "min_gene_coverage": staged.get("effective_min_coverage")}
    return {"pident_cutoff": recorded.get("min_identity"),
            "min_gene_coverage": recorded.get("min_gene_coverage"),
            "max_evalue": recorded.get("max_evalue")}


ReportPage = Literal["risk_dashboard", "profile", "vf_alignment_quality", "amr_alignment_quality"]


def _report_page(sample_id: int, page: str) -> HTMLResponse:
    """One of the pipeline's interactive report pages, opened in the browser.

    The same four pages the reporting step writes to the results folder, but drawn
    now from the stored hits. The saved files are neither read nor written, so a
    page always agrees with the score on the sample page.
    """
    from html import escape

    from nanopore_pipeline.api.endpoints import _get_reporter

    classification, contigs = _classify_live(sample_id)
    reporter = _get_reporter()
    session = _session()
    try:
        sample = session.get(Sample, sample_id)
        name, provenance = sample.sample_name, sample.provenance
        hits = []
        if page.endswith("_alignment_quality"):
            hit_type = "VF" if page.startswith("vf") else "AMR"
            hits = [{"pident": pident, "bitscore": bitscore} for pident, bitscore in
                    session.query(AlignmentHit.percent_identity, AlignmentHit.bitscore)
                    .filter_by(sample_id=sample_id, hit_type=hit_type)
                    .order_by(AlignmentHit.id)]
    finally:
        session.close()

    interpretable = classification.input_kind == "reads" and not contigs
    if page == "risk_dashboard":
        title = "Composite score"
        figure = reporter.plot_risk_dashboard(
            classification.profiles, name, save_html=False, risk=classification.risk,
            assembly_decision=_stored_assembly_decision(name),
            abundance_interpretable=interpretable)
    elif page == "profile":
        if not classification.profiles:
            raise HTTPException(status_code=404, detail="No gene category was detected in this sample.")
        title = "Gene categories"
        figure = reporter.plot_category_bar(classification.profiles, name, save_html=False,
                                            abundance_interpretable=interpretable)
    else:
        if not hits:
            raise HTTPException(status_code=404, detail=f"No {hit_type} alignment was retained for this sample.")
        title = f"{hit_type} alignment quality"
        figure = reporter.plot_alignment_quality(hits, name, hit_type, save_html=False,
                                                 **_search_thresholds(provenance, hit_type))
    html = figure.to_html(full_html=True).replace(
        "<head>", f"<head><title>{escape(title)}: {escape(name)}</title>", 1)
    return HTMLResponse(html, headers={"Cache-Control": "no-store"})


@router.get("/samples/{sample_id}/report")
def get_report(sample_id: int, format: Literal["html", "json"] = "html",
               page: Optional[ReportPage] = None):
    """The sample report as a download or, with ``page``, one interactive page to view."""
    if page is not None:
        if format != "html":
            raise HTTPException(status_code=422, detail="page is available as HTML only.")
        return _report_page(sample_id, page)
    session = _session()
    try:
        sample = _sample_or_404(session, sample_id)
        _require_complete_search(sample)
        name = sample.sample_name
    finally:
        session.close()

    results_dir = Path(settings.RESULTS_DIR)
    if format == "json":
        candidate = results_dir / f"{name}_classification.json"
        if candidate.exists():
            import json
            return json.loads(candidate.read_text())
        return get_classification(sample_id)

    # The HTML report is rendered now from the live classification, the same data the
    # sample page shows, and sent as a file download: the report is saved on the
    # computer of whoever asked for it, not on the server. Nothing is read from disk,
    # so an older report (e.g. a legacy Plotly dashboard from an earlier run, which
    # could show a different score) can no longer be served.
    from datetime import datetime

    from nanopore_pipeline.reporter.sample_report import render_sample_report, report_filename

    classification = get_classification(sample_id)  # 409/400 for unusable samples
    detail = get_sample(sample_id).model_dump()
    summary = None
    if detail.get("assembly_decision"):
        from nanopore_pipeline.assembly.selector import summarise_decision
        summary = summarise_decision(detail["assembly_decision"])
    saved_at = datetime.now()
    html = render_sample_report(detail, classification, saved_at, assembly_summary=summary)
    filename = report_filename(name, saved_at)
    return HTMLResponse(html, headers={
        "Content-Disposition": f'attachment; filename="{filename}"',
        "Cache-Control": "no-store",
    })

from nanopore_pipeline.api.staged_workflow import router as staged_workflow_router

router.include_router(staged_workflow_router)
