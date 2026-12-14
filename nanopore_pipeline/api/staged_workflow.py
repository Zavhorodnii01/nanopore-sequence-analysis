"""Interactive, process-local staged analyses with isolated output identities.

A workflow belongs to one input file and runs statistics, assembly, then alignment.
The state is deliberately not durable across server restarts. Each workflow uses a
new sample name, so its alignments never replace the source sample's existing hits.
"""
from __future__ import annotations

import re
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field, replace
from pathlib import Path
from tempfile import TemporaryDirectory
from threading import RLock
from typing import Literal, Optional
from uuid import uuid4

from fastapi import APIRouter, HTTPException, Query
from pydantic import BaseModel, ConfigDict, Field

from nanopore_pipeline.pipeline.config import PipelineConfig
from nanopore_pipeline.pipeline.context import PipelineContext
from config import settings
from nanopore_pipeline.utils.sequence_io import compute_stats, length_breakdown

router = APIRouter()
_pool = ThreadPoolExecutor(max_workers=2, thread_name_prefix="staged-analysis")
_lock = RLock()
_workflows: dict[str, 'Workflow'] = {}


# A result sample name is shown in the sample list, the comparison legend and the saved report, and
# it is part of the names of the files written for the sample. It may therefore hold letters,
# digits, spaces and a few punctuation marks, but no path separators, no markup and no control
# characters. Examples: "T4 — MRSA252", "T1 — E. coli O157:H7 Sakai".
RESULT_NAME_PATTERN = re.compile(r'^\w[\w .,:()+\u00b7\u2013\u2014-]*$')
RESULT_NAME_MAX = 100


class CreateWorkflowRequest(BaseModel):
    model_config = ConfigDict(extra='forbid')
    # Optional display name of the result sample. None keeps the automatic name
    # ``workflow_<sample id>_<workflow id>``.
    result_name: Optional[str] = Field(default=None, max_length=RESULT_NAME_MAX)


def _clean_result_name(name: Optional[str]) -> Optional[str]:
    if name is None:
        return None
    name = ' '.join(name.split())
    if not name:
        return None
    if not RESULT_NAME_PATTERN.match(name) or name.startswith('.'):
        raise HTTPException(
            status_code=422,
            detail='The result name may contain letters, digits, spaces and . , : ( ) + - only.')
    return name


def _result_name_taken(name: str) -> bool:
    from nanopore_pipeline.api.routes import _session
    from nanopore_pipeline.models.database import Sample
    with _lock:
        if any(w.context.config.sample_name == name for w in _workflows.values()):
            return True
    session = _session()
    try:
        return session.query(Sample.id).filter(Sample.sample_name == name).first() is not None
    finally:
        session.close()


class FlyeOptions(BaseModel):
    """Flye settings a user may change for one manual Flye run.

    Every default is the configuration used in the thesis evaluation (config/settings.py),
    so omitting a field, or the whole object, reproduces that run. The ranges are the
    ones Flye itself accepts (Flye 2.9.5).
    """
    model_config = ConfigDict(extra='forbid')
    # How error-prone the reads are: nano-raw = pre-Guppy5 (<20 % error), nano-hq =
    # Guppy5+ SUP or Q20 (<5 %), nano-corr = corrected by another tool (<3 %).
    read_type: Literal['nano-raw', 'nano-hq', 'nano-corr'] = settings.FLYE_READ_TYPE
    # metagenome = --meta, for mixed samples and uneven coverage. isolate = one organism.
    mode: Literal['metagenome', 'isolate'] = 'metagenome' if settings.FLYE_META_MODE else 'isolate'
    # Expected genome size in bp. None keeps the server default (FLYE_GENOME_SIZE).
    genome_size_bp: Optional[int] = Field(default=None, ge=settings.AUTO_GENOME_SIZE_MIN_BP,
                                          le=settings.AUTO_GENOME_SIZE_MAX_BP)
    # Minimum read overlap in bp. An explicit null lets Flye choose it from the reads
    # (read N90, never below 1000). Omitting the field keeps the server default.
    min_overlap: Optional[int] = Field(default=settings.FLYE_MIN_OVERLAP,
                                       ge=settings.FLYE_MIN_OVERLAP_RANGE[0],
                                       le=settings.FLYE_MIN_OVERLAP_RANGE[1])
    iterations: int = Field(default=settings.FLYE_ITERATIONS, ge=settings.FLYE_ITERATIONS_RANGE[0],
                            le=settings.FLYE_ITERATIONS_RANGE[1])


class AssemblyRequest(BaseModel):
    model_config = ConfigDict(extra='forbid')
    assembler: Literal['none', 'flye', 'unicycler', 'auto'] = 'none'
    sample_composition: Optional[Literal['single_isolate', 'mixed_or_unknown']] = None
    genome_size_bp: Optional[int] = None
    # Manual Flye or Unicycler only: reads shorter than this are removed before assembly.
    # None keeps the server default (ASSEMBLY_MIN_READ_LENGTH).
    min_read_length: Optional[int] = None
    # Manual Flye only. None keeps every Flye default.
    flye: Optional[FlyeOptions] = None


class AlignmentRequest(BaseModel):
    model_config = ConfigDict(extra='forbid')
    run_virulence: bool = True
    run_amr: bool = True
    min_identity: Optional[float] = Field(default=None, ge=0, le=100)
    min_coverage: Optional[float] = Field(default=None, ge=0, le=100)


class RunRequest(AssemblyRequest, AlignmentRequest):
    pass


def _fingerprint(path: Path) -> tuple:
    stat = path.stat()
    return (stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns)


@dataclass
class Workflow:
    workflow_id: str
    sample_id: int
    source: Path
    fingerprint: tuple
    context: PipelineContext
    status: str = 'idle'
    stage: Optional[str] = None
    statistics: Optional[dict] = None
    assembly: Optional[dict] = None
    alignment: Optional[dict] = None
    error: Optional[str] = None
    contig_fingerprint: Optional[tuple] = None

    def snapshot(self) -> dict:
        return {'workflow_id': self.workflow_id, 'sample_id': self.sample_id,
                'status': self.status, 'stage': self.stage,
                'statistics': self.statistics, 'assembly': self.assembly,
                'alignment': self.alignment, 'error': self.error}


def _source_unchanged(w: Workflow) -> None:
    try:
        same = _fingerprint(w.source) == w.fingerprint
    except OSError:
        same = False
    if not same:
        raise RuntimeError('The input file changed or is unavailable. Start a new workflow.')


def _contigs_unchanged(w: Workflow) -> None:
    if w.contig_fingerprint is None:
        return
    try:
        same = _fingerprint(w.context.alignment_input) == w.contig_fingerprint
    except OSError:
        same = False
    if not same:
        raise RuntimeError('The assembly output changed or is unavailable. Start a new workflow.')


def _statistics(w: Workflow) -> None:
    _source_unchanged(w)
    stats = compute_stats(w.source)
    _source_unchanged(w)
    if stats.total_records == 0 or stats.total_bases == 0:
        raise ValueError('The input contains no sequence data.')
    w.context.stats = stats
    w.context.alignment_input = w.source
    result = stats.as_dict()
    result['mean_quality'] = stats.mean_quality
    result['expected_error_rate'] = stats.expected_error_rate
    result['length_breakdown'] = length_breakdown(stats.lengths)
    with _lock:
        w.statistics = result


def _validate_assembly(request: AssemblyRequest) -> None:
    # Reuse the same validation as the existing analysis and preview APIs.
    from nanopore_pipeline.api.routes import _check_auto_request
    _check_auto_request(request.assembler, request.sample_composition, request.genome_size_bp)
    # The automatic rule was calibrated with the default settings, so it takes none of
    # the manual options; neither does "no assembly".
    if request.flye is not None and request.assembler != 'flye':
        raise HTTPException(status_code=422,
                            detail='Flye settings apply only when Flye is chosen as the assembler.')
    if request.min_read_length is not None:
        if request.assembler not in ('flye', 'unicycler'):
            raise HTTPException(status_code=422,
                                detail='A minimum read length applies only to a manual Flye or '
                                       'Unicycler assembly.')
        if request.min_read_length not in settings.ASSEMBLY_READ_LENGTH_CHOICES:
            choices = ', '.join(f'{n:,}' for n in settings.ASSEMBLY_READ_LENGTH_CHOICES)
            raise HTTPException(status_code=422,
                                detail=f'The minimum read length must be one of {choices} bp.')


def _assemblers(request: AssemblyRequest):
    """Flye and Unicycler wrappers configured as the request asks (defaults otherwise)."""
    from nanopore_pipeline.assembly.flye_wrapper import FlyeAssembler
    from nanopore_pipeline.assembly.selector import flye_genome_size_arg
    from nanopore_pipeline.assembly.unicycler_wrapper import UnicyclerAssembler

    read_filter = request.min_read_length or settings.ASSEMBLY_MIN_READ_LENGTH
    flye, unicycler = FlyeAssembler(), UnicyclerAssembler()
    if request.assembler == 'flye':
        options = request.flye or FlyeOptions()
        flye = FlyeAssembler(
            read_type=options.read_type,
            meta_mode=options.mode == 'metagenome',
            genome_size=(flye_genome_size_arg(options.genome_size_bp)
                         if options.genome_size_bp else settings.FLYE_GENOME_SIZE),
            min_overlap=options.min_overlap,
            iterations=options.iterations,
            min_read_length=read_filter,
        )
    elif request.assembler == 'unicycler':
        unicycler = UnicyclerAssembler(min_read_length=read_filter)
    return flye, unicycler


def _assembly(w: Workflow, request: AssemblyRequest) -> None:
    from nanopore_pipeline.api.routes import _assembler_available
    from nanopore_pipeline.assembly.selector import choose_assembler, decision_record
    from nanopore_pipeline.pipeline.steps import AssemblyStep, assembly_outcome
    from nanopore_pipeline.utils.input_kind import classify_input

    _source_unchanged(w)
    config = replace(w.context.config, assembler=request.assembler,
                     sample_composition=request.sample_composition,
                     genome_size_bp=request.genome_size_bp,
                     require_assembly_success=True)
    w.context.config = config
    if request.assembler == 'auto':
        stats = w.context.stats
        choice = choose_assembler(stats.lengths, request.genome_size_bp,
                                  input_kind=classify_input(stats.total_reads,
                                                           stats.mean_read_length, stats.n50))
        selected = choice.assembler
    else:
        selected = request.assembler
    if selected != 'none' and not _assembler_available(selected):
        raise RuntimeError(f'{selected.capitalize()} is not installed on the server.')
    if request.assembler == 'none':
        w.context.assembly_decision = decision_record('none')
        w.context.assembly_decision['outcome'] = assembly_outcome(w.context)
    else:
        AssemblyStep(*_assemblers(request)).execute(w.context)
    _source_unchanged(w)
    if w.context.assembly and w.context.assembly.success:
        if not w.context.alignment_input or not w.context.alignment_input.is_file():
            raise RuntimeError('Assembler did not produce a readable contig file.')
        w.contig_fingerprint = _fingerprint(w.context.alignment_input)
    # Later stages need only summary statistics, not all per-read lengths.
    w.context.stats.lengths.clear()
    with _lock:
        w.assembly = w.context.assembly_decision


def _alignment(w: Workflow, request: AlignmentRequest) -> None:
    from nanopore_pipeline.api.endpoints import _get_database
    from nanopore_pipeline.pipeline_runner import PipelineRunner
    from nanopore_pipeline.pipeline.steps import (AlignmentStep,
                                                  ClassificationStep, ReportingStep,
                                                  VIRULENCE, RESISTANCE)

    _source_unchanged(w)
    _contigs_unchanged(w)
    ctx = w.context
    ctx.config = replace(ctx.config, align_virulence=request.run_virulence,
                         align_resistance=request.run_amr,
                         min_identity=request.min_identity,
                         min_gene_coverage=request.min_coverage,
                         alignment_tool='blastn')
    runner = PipelineRunner(_get_database())
    # Record pending provenance in the same transaction as sample creation. An
    # interrupted second alignment cannot masquerade as a completed sample.
    _create_result_sample(w, request, runner.database)
    # BLASTN consumes FASTA, not FASTQ or gzip. Preserve every sequence when raw
    # inputs need conversion; successful assemblies are passed through unchanged.
    searched_input = ctx.alignment_input
    with TemporaryDirectory(prefix='nanopore-staged-reads-') as tmp_dir:
        if w.contig_fingerprint is None:
            from nanopore_pipeline.utils.sequence_io import needs_fasta_conversion
            if needs_fasta_conversion(w.source):
                from nanopore_pipeline.api import sample_storage
                from nanopore_pipeline.utils.sequence_io import filter_reads_to_fasta
                normalized = Path(tmp_dir) / 'input.fasta'
                # Lower-bound estimate; read identifiers also require disk space.
                sample_storage.check_disk_space(Path(tmp_dir), ctx.stats.total_bases)
                filter_reads_to_fasta(w.source, normalized, 0)
                ctx.alignment_input = normalized
        try:
            for target in (VIRULENCE, RESISTANCE):
                step = AlignmentStep(runner.aligner, target)
                if step.should_run(ctx):
                    step.execute(ctx)
        finally:
            ctx.alignment_input = searched_input
    _source_unchanged(w)
    _contigs_unchanged(w)
    complete_search = request.run_virulence and request.run_amr
    if complete_search:
        ClassificationStep(runner.classifier).execute(ctx)
        if w.contig_fingerprint:
            ctx.classification.input_kind = 'assembly'
            ctx.classification.risk.caveats.append(
                'Searched assembled contigs. Abundance is not interpretable, and genes '
                'missing from the assembly may still be present in the original sample.')
        ReportingStep(runner.reporter).execute(ctx)
    _source_unchanged(w)
    _contigs_unchanged(w)
    _finish_result_sample(ctx.sample_id, runner.database)
    notice = None
    if not complete_search:
        notice = ('Only selected databases were searched. The other database was not '
                  'assessed, so no combined classification or report was generated.')
    if w.contig_fingerprint:
        notice = (notice + ' ' if notice else '') + (
            'Searched assembled contigs. Abundance is not interpretable, and genes '
            'missing from the assembly may still be present in the original sample.')
    with _lock:
        w.alignment = {'result_sample_id': ctx.sample_id,
                       'searched': 'contigs' if w.contig_fingerprint else 'input sequences',
                       'virulence_hits': ctx.vf_hits if request.run_virulence else None,
                       'amr_hits': ctx.amr_hits if request.run_amr else None,
                       'report_path': str(ctx.report_path) if ctx.report_path else None,
                       'notice': notice}


def _create_result_sample(w: Workflow, request: AlignmentRequest, database) -> None:
    from config import settings
    from nanopore_pipeline.models.database import Sample
    ctx, stats = w.context, w.context.stats
    asm = ctx.assembly if ctx.assembly and ctx.assembly.success else None
    provenance = {'staged_workflow': {
        'workflow_id': w.workflow_id, 'source_sample_id': w.sample_id,
        'status': 'running', 'run_virulence': request.run_virulence,
        'run_amr': request.run_amr,
        'searched': 'contigs' if asm else 'input sequences',
        'min_identity': request.min_identity, 'min_coverage': request.min_coverage,
        'effective_min_identity': (settings.BLAST_MIN_IDENTITY if request.min_identity is None
                                   else request.min_identity),
        'effective_min_coverage': (settings.BLAST_MIN_GENE_COVERAGE if request.min_coverage is None
                                   else request.min_coverage),
        'assembler': ctx.config.assembler,
        'selected_assembler': (ctx.assembly_decision or {}).get('selected'),
        'sample_composition': ctx.config.sample_composition,
        'genome_size_bp': ctx.config.genome_size_bp,
        'assembly_settings': {key: (ctx.assembly_decision or {}).get(key) for key in (
            'min_read_length', 'flye_mode', 'flye_read_type', 'flye_genome_size',
            'flye_min_overlap', 'flye_iterations')},
    }}
    session = database.session()
    try:
        row = Sample(sample_name=ctx.config.sample_name, file_path=str(ctx.config.fasta_path),
                     total_reads=stats.total_reads, total_bases=stats.total_bases,
                     mean_read_length=stats.mean_read_length, n50=stats.n50,
                     mean_gc_content=stats.mean_gc_content,
                     source_format=stats.detected_format.value, mean_quality=stats.mean_quality,
                     assembly_performed=bool(asm), assembly_path=str(asm.contig_path) if asm else None,
                     assembly_contigs=asm.contigs if asm else 0,
                     assembly_n50=asm.n50 if asm else None,
                     assembly_total_bases=asm.total_bases if asm else None,
                     assembly_mean_contig_length=asm.mean_contig_length if asm else None,
                     assembly_status=ctx.assembly_status, provenance=provenance)
        session.add(row)
        session.commit()
        ctx.sample_id = row.id
    finally:
        session.close()


def _finish_result_sample(sample_id: int, database) -> None:
    from nanopore_pipeline.models.database import Sample
    session = database.session()
    try:
        sample = session.get(Sample, sample_id)
        provenance = dict(sample.provenance)
        staged = dict(provenance['staged_workflow'])
        staged['status'] = 'complete'
        provenance['staged_workflow'] = staged
        sample.provenance = provenance
        session.commit()
    finally:
        session.close()


def _get(workflow_id: str) -> Workflow:
    with _lock:
        w = _workflows.get(workflow_id)
    if w is None:
        raise HTTPException(status_code=404, detail='Workflow not found; it may have been lost on server restart.')
    return w


def _execute(w: Workflow, steps: list[tuple[str, object]]) -> None:
    try:
        for stage, action in steps:
            with _lock:
                w.stage = stage
            action()
        with _lock:
            w.status = 'idle'
    except Exception as exc:
        with _lock:
            w.context.stats.lengths.clear()
            w.status = 'failed'
            w.error = f'{type(exc).__name__}: {exc}'


def _start(w: Workflow, steps: list[tuple[str, object]]) -> dict:
    with _lock:
        if w.status != 'idle':
            raise HTTPException(status_code=409, detail='Workflow is running or failed; start a new workflow after a failure.')
        w.status = 'running'
        w.stage = steps[0][0]
        _pool.submit(_execute, w, steps)
        return w.snapshot()


def _check_alignment(request: AlignmentRequest) -> None:
    if not (request.run_virulence or request.run_amr):
        raise HTTPException(status_code=422, detail='Select VFDB, CARD, or both.')


@router.post('/samples/{sample_id}/workflows', status_code=201)
def create_workflow(sample_id: int, request: Optional[CreateWorkflowRequest] = None) -> dict:
    from nanopore_pipeline.api.routes import _session, _sample_or_404
    result_name = _clean_result_name(request.result_name if request else None)
    if result_name is not None and _result_name_taken(result_name):
        raise HTTPException(status_code=409, detail=f'A sample named "{result_name}" already exists. Choose another name.')
    session = _session()
    try:
        sample = _sample_or_404(session, sample_id)
        path = Path(sample.file_path) if sample.file_path else None
    finally:
        session.close()
    if path is None or not path.is_file():
        raise HTTPException(status_code=400, detail=(
            'The input file of this sample is not on this computer, so no new analysis can start. '
            'The saved results are not affected. To analyse the file here, upload it as a new sample.'))
    workflow_id = str(uuid4())
    name = result_name or f'workflow_{sample_id}_{workflow_id.replace("-", "")}'
    w = Workflow(workflow_id, sample_id, path, _fingerprint(path),
                 PipelineContext(PipelineConfig(sample_name=name, fasta_path=path)))
    with _lock:
        _workflows[workflow_id] = w
        return w.snapshot()


@router.get('/workflows/{workflow_id}')
def get_workflow(workflow_id: str) -> dict:
    w = _get(workflow_id)
    with _lock:
        return w.snapshot()


@router.get('/workflows/{workflow_id}/assembly-decision')
def preview_workflow_assembly(
    workflow_id: str,
    sample_composition: Literal['single_isolate', 'mixed_or_unknown'] = Query(...),
    genome_size_bp: Optional[int] = Query(default=None),
) -> dict:
    from nanopore_pipeline.api.routes import _assembler_available
    from nanopore_pipeline.assembly.selector import choose_assembler, decision_record
    from nanopore_pipeline.utils.input_kind import classify_input

    request = AssemblyRequest(assembler='auto', sample_composition=sample_composition,
                              genome_size_bp=genome_size_bp)
    _validate_assembly(request)
    w = _get(workflow_id)
    with _lock:
        if w.status != 'idle' or w.statistics is None or w.assembly is not None:
            raise HTTPException(status_code=409, detail='Calculate statistics before requesting a recommendation.')
        try:
            _source_unchanged(w)
        except RuntimeError as exc:
            raise HTTPException(status_code=409, detail=str(exc)) from exc
        stats = w.context.stats
        choice = choose_assembler(stats.lengths, genome_size_bp,
                                  input_kind=classify_input(stats.total_reads,
                                                           stats.mean_read_length, stats.n50))
        decision = decision_record('auto', choice, sample_composition=sample_composition,
                                   genome_size_bp=genome_size_bp)
        decision['selected_tool_available'] = (
            None if choice.assembler == 'none' else _assembler_available(choice.assembler))
        decision['total_bases'] = stats.total_bases
        decision['total_reads'] = stats.total_reads
        return decision


@router.post('/workflows/{workflow_id}/statistics', status_code=202)
def start_statistics(workflow_id: str) -> dict:
    w = _get(workflow_id)
    with _lock:
        if w.statistics is not None:
            raise HTTPException(status_code=409, detail='Statistics already calculated for this workflow.')
        return _start(w, [('statistics', lambda: _statistics(w))])


@router.post('/workflows/{workflow_id}/assembly', status_code=202)
def start_assembly(workflow_id: str, request: AssemblyRequest) -> dict:
    _validate_assembly(request)
    w = _get(workflow_id)
    with _lock:
        if w.statistics is None or w.assembly is not None:
            raise HTTPException(status_code=409, detail='Calculate statistics first; start a new workflow to change an assembly decision.')
        return _start(w, [('assembly', lambda: _assembly(w, request))])


@router.post('/workflows/{workflow_id}/alignment', status_code=202)
def start_alignment(workflow_id: str, request: AlignmentRequest) -> dict:
    _check_alignment(request)
    w = _get(workflow_id)
    with _lock:
        if w.assembly is None or w.alignment is not None:
            raise HTTPException(status_code=409, detail='Choose and complete the assembly step first; start a new workflow to run again.')
        return _start(w, [('alignment', lambda: _alignment(w, request))])


@router.post('/workflows/{workflow_id}/run', status_code=202)
def start_run(workflow_id: str, request: RunRequest) -> dict:
    _validate_assembly(request)
    _check_alignment(request)
    w = _get(workflow_id)
    with _lock:
        if w.statistics is not None or w.assembly is not None or w.alignment is not None:
            raise HTTPException(status_code=409, detail='Start a new workflow for an automatic run.')
        return _start(w, [('statistics', lambda: _statistics(w)),
                          ('assembly', lambda: _assembly(w, request)),
                          ('alignment', lambda: _alignment(w, request))])
