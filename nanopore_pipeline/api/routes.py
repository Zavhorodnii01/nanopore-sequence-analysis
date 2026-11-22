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
from pathlib import Path
from typing import Any, Literal, Optional

from fastapi import APIRouter, File, HTTPException, Query, UploadFile
from fastapi.responses import HTMLResponse
from pydantic import BaseModel, Field

from config import settings
from nanopore_pipeline.api.jobs import JobRegistry
from nanopore_pipeline.models.database import (
    AlignmentHit, AMREntry, Sample, VirulenceFactorEntry,
)
from nanopore_pipeline.utils.logging_config import setup_logging

logger = setup_logging("api.routes")

router = APIRouter(prefix="/api", tags=["contract"])
jobs = JobRegistry()

MAX_UPLOAD_BYTES = 500 * 1024 * 1024        # contract: 413 beyond this
ACCEPTED_SUFFIXES = {".fasta", ".fa", ".fna", ".fastq", ".fq"}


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


class SampleDetailOut(SampleSummaryOut):
    hit_counts: dict[str, int] = Field(default_factory=dict)
    provenance: Optional[dict[str, Any]] = None


class JobOut(BaseModel):
    job_id: str
    sample_id: int
    status: str
    stage: str
    progress: float
    started_at: Optional[str] = None
    finished_at: Optional[str] = None
    error: Optional[str] = None


class AnalyseRequest(BaseModel):
    tool: Literal["blastn"] = "blastn"
    assembler: Literal["none", "flye", "unicycler"] = "none"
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

    Three fields exist specifically so a caller cannot misread the score:

    * ``risk_score`` is clamped to 0-100 and is therefore **not** a ranking key
      once it saturates;
    * ``risk_score_unclamped`` is the pre-clamp sum, which is what distinguishes
      two samples that both report 100;
    * ``risk_score_saturated`` says whether clamping occurred, so a client can
      present the score as a lower bound rather than a value.

    ``virulence_categories`` and ``drug_classes`` are count maps (category or
    drug class to the number of contributing genes), not lists.
    """

    sample_id: int
    risk_score: float
    risk_score_unclamped: float
    risk_score_saturated: bool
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
    return dt.isoformat().replace("+00:00", "Z") if hasattr(dt, "isoformat") else str(dt)


def _sample_or_404(session, sample_id: int) -> Sample:
    sample = session.get(Sample, sample_id)
    if sample is None:
        raise HTTPException(status_code=404, detail=f"No sample with id {sample_id}")
    return sample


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


@router.get("/samples", response_model=list[SampleSummaryOut])
def list_samples() -> list[SampleSummaryOut]:
    session = _session()
    try:
        rows = session.query(Sample).order_by(Sample.id).all()
        return [
            SampleSummaryOut(
                id=s.id, sample_name=s.sample_name, file_path=s.file_path,
                source_format=s.source_format, total_reads=s.total_reads,
                total_bases=s.total_bases, mean_read_length=s.mean_read_length,
                n50=s.n50, mean_gc_content=s.mean_gc_content,
                created_at=_iso(s.created_at), risk_level=_risk_level_for(s.id),
            )
            for s in rows
        ]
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
        return SampleDetailOut(
            id=s.id, sample_name=s.sample_name, file_path=s.file_path,
            source_format=s.source_format, total_reads=s.total_reads,
            total_bases=s.total_bases, mean_read_length=s.mean_read_length,
            n50=s.n50, mean_gc_content=s.mean_gc_content,
            created_at=_iso(s.created_at), risk_level=_risk_level_for(s.id),
            hit_counts={"virulence": vf, "amr": amr}, provenance=s.provenance,
        )
    finally:
        session.close()


@router.post("/samples/upload", status_code=201, response_model=SampleDetailOut)
async def upload_sample(file: UploadFile = File(...)) -> SampleDetailOut:
    name = Path(file.filename or "upload").name
    stem = Path(name[:-3] if name.endswith(".gz") else name)
    if stem.suffix.lower() not in ACCEPTED_SUFFIXES:
        raise HTTPException(
            status_code=415,
            detail=f"Unsupported extension {stem.suffix!r}; expected one of "
                   f"{sorted(ACCEPTED_SUFFIXES)} (optionally .gz)",
        )

    dest_dir = Path(settings.SAMPLES_DIR)
    dest_dir.mkdir(parents=True, exist_ok=True)
    dest = dest_dir / name

    size = 0
    with dest.open("wb") as out:
        while chunk := await file.read(1024 * 1024):
            size += len(chunk)
            if size > MAX_UPLOAD_BYTES:
                out.close()
                dest.unlink(missing_ok=True)
                raise HTTPException(
                    status_code=413,
                    detail=f"File exceeds the {MAX_UPLOAD_BYTES // (1024 * 1024)} MB limit",
                )
            out.write(chunk)

    fmt = _detect_format(dest)
    if fmt is None:
        dest.unlink(missing_ok=True)
        raise HTTPException(
            status_code=415,
            detail="Content is neither FASTA nor FASTQ (first record starts with "
                   "neither '>' nor '@')",
        )

    from nanopore_pipeline.api.endpoints import _get_db
    sample = _get_db().register_sample(name=dest.stem, file_path=str(dest))

    # register_sample does not accept source_format, so record the detected format
    # directly. It must be stored rather than re-derived on read: the detection is the
    # only evidence of what the file actually contains (F1).
    session = _session()
    try:
        row = session.get(Sample, sample.id)
        row.source_format = fmt
        session.commit()
    finally:
        session.close()
    return get_sample(sample.id)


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

    if request.assembler != "none":
        from nanopore_pipeline.assembly.flye_wrapper import FlyeAssembler
        from nanopore_pipeline.assembly.unicycler_wrapper import UnicyclerAssembler

        available = (FlyeAssembler()._check_flye_installed()
                     if request.assembler == "flye" else UnicyclerAssembler.is_available())
        if not available:
            raise HTTPException(
                status_code=503,
                detail=f"{request.assembler.capitalize()} is not installed on the server. "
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
            assembly_fallback=False,
            require_assembly_success=request.assembler != "none",
        )
        def report_stage(stage: str) -> None:
            # Registration shares the statistics/assembly progress interval.
            if stage != "sample_registration":
                jobs.advance(job, stage)

        result = PipelineRunner().run(config, on_stage=report_stage)
        return {"status": getattr(result, "status", "unknown"),
                "report_path": str(getattr(result, "report_path", "") or "")}

    job = jobs.submit(sample_id, work)
    return JobOut(**job.as_dict())


@router.get("/jobs/{job_id}", response_model=JobOut)
def get_job(job_id: str) -> JobOut:
    job = jobs.get(job_id)
    if job is None:
        raise HTTPException(status_code=404, detail=f"No job with id {job_id}")
    return JobOut(**job.as_dict())


@router.get("/samples/{sample_id}/classification", response_model=SampleClassificationOut)
def get_classification(sample_id: int) -> dict:
    from nanopore_pipeline.api.endpoints import _get_classifier
    session = _session()
    try:
        _sample_or_404(session, sample_id)
    finally:
        session.close()
    try:
        return _get_classifier().classify_sample(sample_id).as_dict()
    except ValueError as exc:
        # e.g. read statistics absent — a precondition failure, not a server fault.
        raise HTTPException(status_code=400, detail=str(exc)) from exc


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
        _sample_or_404(session, sample_id)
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


@router.get("/compare")
def compare(sample_ids: str = Query(..., description="Comma-separated sample ids")) -> dict:
    try:
        ids = [int(x) for x in sample_ids.split(",") if x.strip()]
    except ValueError as exc:
        raise HTTPException(
            status_code=400, detail=f"sample_ids must be comma-separated integers: {exc}"
        ) from exc
    if len(ids) != 2:
        # The contract's shape generalises, but the implemented comparison is pairwise;
        # refusing is honest, whereas silently comparing the first two is not.
        raise HTTPException(
            status_code=400,
            detail=f"Exactly two sample ids are required; received {len(ids)}",
        )

    from nanopore_pipeline.utils.input_kind import classify_input

    session = _session()
    try:
        rows = [_sample_or_404(session, i) for i in ids]
        # The comparison is expressed in reads_per_kb_per_gb, so it is only quantitative
        # when BOTH samples are read-level. Comparing an assembly against reads compares
        # a gene-length artefact against a depth measurement (F25); the client is told so
        # rather than being left to present a fold change that means nothing.
        samples = []
        kinds = []
        for s in rows:
            kind = classify_input(s.total_reads, s.mean_read_length, s.n50)
            kinds.append(kind)
            samples.append({"id": s.id, "name": s.sample_name, "input_kind": kind})
    finally:
        session.close()

    from nanopore_pipeline.api.endpoints import _get_classifier
    try:
        result = _get_classifier().compare_samples(ids[0], ids[1])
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
            "One or both samples are not read-level input, so these values are not a "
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


@router.get("/samples/{sample_id}/report")
def get_report(sample_id: int, format: Literal["html", "json"] = "html"):
    session = _session()
    try:
        sample = _sample_or_404(session, sample_id)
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

    for suffix in ("_risk_dashboard.html", "_profile.html"):
        candidate = results_dir / f"{name}{suffix}"
        if candidate.exists():
            return HTMLResponse(candidate.read_text())
    raise HTTPException(
        status_code=404,
        detail=f"No rendered report for sample {sample_id}; run the analysis first",
    )
