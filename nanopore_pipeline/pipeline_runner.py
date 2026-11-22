"""
Pipeline Runner
~~~~~~~~~~~~~~~
Wires the services, builds the step chain, and executes it in order.

The work itself lives in nanopore_pipeline/pipeline/steps.py — this file only
decides *what* runs and *in what order*:

    1 Read statistics    2 Assembly (optional)   3 Register sample
    4 Align vs VFDB      4 Align vs CARD         5 Classify   6 Report

Usage:
    runner = PipelineRunner()
    result = runner.run(PipelineConfig(sample_name="s1", fasta_path=Path("reads.fasta")))

    # stop early, e.g. just QC the reads:
    runner.run(PipelineConfig(..., stop_after=Stage.READ_STATS))
"""

from __future__ import annotations

from pathlib import Path
from typing import Callable

from config import settings
from nanopore_pipeline.alignment.wrapper import AlignmentWrapper
from nanopore_pipeline.assembly.flye_wrapper import FlyeAssembler
from nanopore_pipeline.assembly.unicycler_wrapper import UnicyclerAssembler
from nanopore_pipeline.classifier.pathogenicity import PathogenicityClassifier
from nanopore_pipeline.db.manager import DatabaseManager
from nanopore_pipeline.db.session import Database
from nanopore_pipeline.models.pipeline_result import PipelineResult
from nanopore_pipeline.pipeline.config import PipelineConfig, Stage
from nanopore_pipeline.pipeline.context import PipelineContext
from nanopore_pipeline.pipeline.steps import (
    RESISTANCE,
    VIRULENCE,
    AlignmentStep,
    AssemblyStep,
    ClassificationStep,
    PipelineStep,
    ReadStatsStep,
    RegisterSampleStep,
    ReportingStep,
)
from nanopore_pipeline.reporter.visualisation import PathogenicityReporter
from nanopore_pipeline.utils.logging_config import setup_logging

logger = setup_logging("pipeline_runner")


class PipelineRunner:
    """Owns the services and runs the step chain against a PipelineConfig."""

    def __init__(self, db: "Database | str" = settings.DATABASE_URL):
        # One engine, shared by every DB-backed component.
        self.database = Database.resolve(db)

        self.db = DatabaseManager(self.database)
        self.aligner = AlignmentWrapper(self.database)
        self.classifier = PathogenicityClassifier(self.database)
        self.reporter = PathogenicityReporter()
        self.assembler = FlyeAssembler()
        self.unicycler = UnicyclerAssembler()

        # The chain. Order here IS the pipeline order.
        self.steps: list[PipelineStep] = [
            ReadStatsStep(),
            AssemblyStep(self.assembler, self.unicycler),
            RegisterSampleStep(self.db),
            AlignmentStep(self.aligner, VIRULENCE),
            AlignmentStep(self.aligner, RESISTANCE),
            ClassificationStep(self.classifier),
            ReportingStep(self.reporter),
        ]
        logger.info("PipelineRunner initialised (%d steps)", len(self.steps))

    # ── Execute ───────────────────────────────────────────────────────────

    def run(self, config: PipelineConfig, *, on_stage: Callable[[str], None] | None = None) -> PipelineResult:
        """Run the chain, stopping after config.stop_after."""
        if not config.fasta_path.exists():
            raise FileNotFoundError(f"FASTA file not found: {config.fasta_path}")

        ctx = PipelineContext(config=config)
        total = len(self.steps)
        logger.info("Pipeline start: '%s' (stop_after=%s)", config.sample_name, config.stop_after.name)

        for i, step in enumerate(self.steps, start=1):
            if step.stage > config.stop_after:
                logger.info("Stopping after %s as requested", config.stop_after.name)
                break
            if not step.should_run(ctx):
                logger.info("Step %d/%d: %s — skipped", i, total, step.name)
                continue

            logger.info("Step %d/%d: %s", i, total, step.name)
            if on_stage is not None:
                if isinstance(step, AlignmentStep):
                    stage_name = ("alignment_virulence" if step.target.hit_type == "VF"
                                  else "alignment_amr")
                else:
                    stage_name = {
                        Stage.READ_STATS: "read_statistics",
                        Stage.ASSEMBLY: "assembly",
                        Stage.REGISTER: "sample_registration",
                        Stage.CLASSIFY: "classification",
                        Stage.REPORT: "report",
                    }[step.stage]
                on_stage(stage_name)
            step.execute(ctx)
            ctx.completed_stage = step.stage

        logger.info("Pipeline complete for '%s'", config.sample_name)
        return ctx.to_result()

    # ── Convenience ───────────────────────────────────────────────────────

    def run_fasta(self, sample_name: str, fasta_path: Path, **options) -> PipelineResult:
        """Shorthand for run(PipelineConfig(...)) when no config object exists yet."""
        return self.run(PipelineConfig(sample_name=sample_name, fasta_path=fasta_path, **options))

    def run_comparison(self, sample_name_a: str, sample_name_b: str) -> dict:
        """Compare two samples that have already been processed with run()."""
        sa = self.db.get_sample(sample_name_a)
        sb = self.db.get_sample(sample_name_b)
        if not sa:
            raise ValueError(f"Sample '{sample_name_a}' not found in database")
        if not sb:
            raise ValueError(f"Sample '{sample_name_b}' not found in database")

        comparison = self.classifier.compare_samples(sa.id, sb.id)
        self.reporter.plot_comparison_heatmap(comparison, sample_name_a, sample_name_b)
        self.reporter.plot_fold_change(comparison, sample_name_a, sample_name_b)
        logger.info(
            "Comparison complete: %s vs %s (%d categories)",
            sample_name_a, sample_name_b, len(comparison),
        )
        return comparison
