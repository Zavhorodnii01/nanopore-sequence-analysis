"""Result object returned by PipelineRunner.run()."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Optional

from nanopore_pipeline.assembly.flye_wrapper import AssemblyResult
from nanopore_pipeline.classifier.pathogenicity import CategoryProfile
from nanopore_pipeline.utils.fasta_parser import FastaStats


@dataclass
class PipelineResult:
    sample_name: str
    sample_id: int
    fasta_stats: FastaStats
    vf_hits: int
    amr_hits: int
    profiles: list[CategoryProfile]
    report_path: Optional[Path]
    json_path: Optional[Path]
    assembly_result: Optional[AssemblyResult] = None
    annotated_queries: int = 0
    total_unique_genes: int = 0
    # Name of the last stage that ran — "REPORT" for a full run, earlier when
    # the run was stopped via PipelineConfig.stop_after.
    stopped_after: str = ""
    # Context assembly_status ("skipped", "flye_success", ...) and the decision record
    # (assembly.selector.decision_record) of this run.
    assembly_status: str = "skipped"
    assembly_decision: Optional[dict] = None

    @property
    def annotated_pct(self) -> float:
        if self.fasta_stats.total_reads == 0:
            return 0.0
        return self.annotated_queries / self.fasta_stats.total_reads * 100
