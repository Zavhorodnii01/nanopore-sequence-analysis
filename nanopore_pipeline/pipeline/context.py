"""
Pipeline context — the mutable workspace carried from step to step.

Each step reads what earlier steps produced and writes its own output here.
This replaces the pile of local variables that `run()` used to thread by hand
(alignment_input_path, assembly_status, vf_hit_rows, ...).

Rule: the context holds DATA only. Services (db, aligner, classifier,
reporter) are injected into the steps themselves, not carried here.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

from nanopore_pipeline.assembly.flye_wrapper import AssemblyResult
from nanopore_pipeline.classifier.pathogenicity import CategoryProfile
from nanopore_pipeline.models.pipeline_result import PipelineResult
from nanopore_pipeline.pipeline.config import PipelineConfig, Stage
from nanopore_pipeline.utils.sequence_io import SequenceFormat, SequenceStats


@dataclass
class PipelineContext:
    config: PipelineConfig

    # ── Stage 1: read statistics ─────────────────────────────────────────
    stats: SequenceStats = field(
        default_factory=lambda: SequenceStats(
            total_records=0, total_bases=0, mean_length=0.0, median_length=0,
            min_length=0, max_length=0, n50=0, mean_gc_content=0.0,
            detected_format=SequenceFormat.FASTA,
        )
    )

    # ── Stage 2: assembly ────────────────────────────────────────────────
    assembly: Optional[AssemblyResult] = None
    # Persisted verbatim to Sample.assembly_status — existing DB rows hold
    # these exact strings, so do not rename them.
    assembly_status: str = "skipped"
    # What the alignment steps read: raw FASTA, or contigs if assembly worked.
    alignment_input: Optional[Path] = None
    # Which assembler ran and why (assembly.selector.decision_record), including the
    # automatic coverage decision. None until AssemblyStep runs; ReportingStep fills in
    # the user's own "none" choice when the step was skipped.
    assembly_decision: Optional[dict] = None

    # ── Stage 3: registration ────────────────────────────────────────────
    sample_id: int = 0

    # ── Stage 4: alignment ───────────────────────────────────────────────
    vf_hits: int = 0
    amr_hits: int = 0
    # Raw hit rows kept for the alignment-quality histograms in Stage 6.
    vf_rows: list = field(default_factory=list)
    amr_rows: list = field(default_factory=list)

    # ── Stage 5: classification ──────────────────────────────────────────
    profiles: list[CategoryProfile] = field(default_factory=list)
    # Sample-level risk assessment, carried alongside the per-category profiles so
    # that reporting does not have to re-derive it. None until ClassificationStep runs.
    classification: object | None = None

    # ── Stage 6: reporting ───────────────────────────────────────────────
    report_path: Optional[Path] = None
    json_path: Optional[Path] = None

    # Last stage that actually executed.
    completed_stage: Optional[Stage] = None

    @property
    def annotated_queries(self) -> int:
        """Distinct query sequences that hit VFDB or CARD."""
        ids = {h.qseqid for h in self.vf_rows} | {h.qseqid for h in self.amr_rows}
        return len(ids)

    def to_result(self) -> PipelineResult:
        return PipelineResult(
            sample_name=self.config.sample_name,
            sample_id=self.sample_id,
            fasta_stats=self.stats,
            vf_hits=self.vf_hits,
            amr_hits=self.amr_hits,
            profiles=self.profiles,
            report_path=self.report_path,
            json_path=self.json_path,
            assembly_result=self.assembly,
            annotated_queries=self.annotated_queries,
            total_unique_genes=sum(p.unique_genes for p in self.profiles),
            stopped_after=self.completed_stage.name if self.completed_stage else "",
            assembly_status=self.assembly_status,
            assembly_decision=self.assembly_decision,
        )
