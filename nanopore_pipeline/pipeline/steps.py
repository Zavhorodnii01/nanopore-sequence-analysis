"""
Pipeline steps, in execution order.

Every step is a small component with the same shape:

    stage        which Stage it belongs to (drives `stop_after`)
    name         label used in logs
    should_run   may this step be skipped for this run?
    execute      do the work, read/write the PipelineContext

Services are injected through each step's constructor, so a step can be
tested on its own without booting the whole pipeline.

Read this file top to bottom to follow the flow:
    1 ReadStatsStep  ->  2 AssemblyStep  ->  3 RegisterSampleStep
    ->  4 AlignmentStep (x2: VFDB, CARD)  ->  5 ClassificationStep
    ->  6 ReportingStep
"""

from __future__ import annotations

import hashlib
import re

from abc import ABC, abstractmethod
from dataclasses import dataclass
from pathlib import Path

from config import settings
from nanopore_pipeline.alignment.wrapper import AlignmentWrapper
from nanopore_pipeline.assembly.flye_wrapper import AssemblyResult, FlyeAssembler
from nanopore_pipeline.assembly.selector import (
    choose_assembler, decision_record, flye_genome_size_arg,
)
from nanopore_pipeline.assembly.unicycler_wrapper import UnicyclerAssembler
from nanopore_pipeline.classifier.pathogenicity import PathogenicityClassifier
from nanopore_pipeline.db.manager import DatabaseManager
from nanopore_pipeline.pipeline.config import Stage
from nanopore_pipeline.pipeline.context import PipelineContext
from nanopore_pipeline.reporter.visualisation import PathogenicityReporter
from nanopore_pipeline.utils.sequence_io import compute_stats as compute_sequence_stats
from nanopore_pipeline.utils.input_kind import classify_input
from nanopore_pipeline.utils.logging_config import setup_logging

logger = setup_logging("pipeline.steps")


# ── Step contract ─────────────────────────────────────────────────────────

class PipelineStep(ABC):
    """One unit of work in the pipeline."""

    stage: Stage
    name: str

    def should_run(self, ctx: PipelineContext) -> bool:
        """Return False to skip this step for this particular run."""
        return True

    @abstractmethod
    def execute(self, ctx: PipelineContext) -> None:
        """Do the work; read inputs from ctx, write outputs back to ctx."""


# ── 1. Read statistics ────────────────────────────────────────────────────

class ReadStatsStep(PipelineStep):
    """Parse the FASTA and compute N50, GC%, read/base counts. No filtering."""

    stage = Stage.READ_STATS
    name = "Read statistics"

    def execute(self, ctx: PipelineContext) -> None:
        # compute_stats detects FASTA vs FASTQ from content and computes Phred means
        # for FASTQ. The previous compute_fasta_stats() parsed every input as FASTA,
        # so the two shipped FASTQ-content ".fasta" files were mis-parsed (F1).
        # SequenceStats was written API-compatible with FastaStats for this swap.
        ctx.stats = compute_sequence_stats(ctx.config.fasta_path)
        # Default alignment input; AssemblyStep may replace it with contigs.
        ctx.alignment_input = ctx.config.fasta_path
        logger.info(
            "  Reads=%d  Bases=%d  MeanLen=%.0f  N50=%d  GC=%.1f%%",
            ctx.stats.total_reads, ctx.stats.total_bases,
            ctx.stats.mean_read_length, ctx.stats.n50, ctx.stats.mean_gc_content,
        )


# ── 2. Assembly (optional) ────────────────────────────────────────────────

class AssemblyStep(PipelineStep):
    """
    Assemble reads into contigs before alignment.

    On success the alignment steps use the contigs instead of raw reads,
    which removes read-overlap inflation of hit counts. On failure the
    pipeline continues with raw reads rather than aborting.
    """

    stage = Stage.ASSEMBLY
    name = "Assembly"

    def __init__(self, flye: FlyeAssembler, unicycler: UnicyclerAssembler):
        self.flye = flye
        self.unicycler = unicycler

    def should_run(self, ctx: PipelineContext) -> bool:
        return ctx.config.assembly_enabled

    def execute(self, ctx: PipelineContext) -> None:
        cfg = ctx.config
        out_dir = settings.ASSEMBLIES_DIR / assembly_file_name(cfg.sample_name)
        assembler, flye = cfg.assembler, self.flye

        if assembler == "auto":
            # Same function and inputs as the website preview (api.routes), so the
            # decision shown before the job started is the one made here.
            choice = choose_assembler(
                ctx.stats.lengths, cfg.genome_size_bp,
                input_kind=classify_input(ctx.stats.total_reads, ctx.stats.mean_read_length,
                                          ctx.stats.n50),
            )
            logger.info("  Auto assembler: %s - %s", choice.assembler, choice.reason)
            if (cfg.expected_auto_assembler is not None
                    and choice.assembler != cfg.expected_auto_assembler):
                raise RuntimeError(
                    f"Automatic assembler selection now gives {choice.assembler!r} "
                    f"({choice.reason}), but {cfg.expected_auto_assembler!r} was shown when "
                    "the analysis was requested. The input file may have changed; request "
                    "the analysis again."
                )
            ctx.assembly_decision = decision_record(
                "auto", choice, sample_composition=cfg.sample_composition,
                genome_size_bp=cfg.genome_size_bp,
            )
            if choice.assembler == "none":
                ctx.assembly_decision["outcome"] = assembly_outcome(ctx)
                return  # status stays "skipped" and the alignment steps read the raw reads
            assembler = choice.assembler
            # Auto needs a known genome size, i.e. a single isolate, so Flye runs in
            # isolate mode (--meta is for mixtures and fragments a single genome).
            flye = FlyeAssembler(threads=self.flye.threads, meta_mode=False,
                                 genome_size=flye_genome_size_arg(cfg.genome_size_bp))
        else:
            # Record the settings of the assembler that will actually run, so a run with
            # changed options (website, staged workflow) states them in its report.
            tool = self.flye if assembler == "flye" else self.unicycler
            read_filter = getattr(tool, "min_read_length", None)
            ctx.assembly_decision = decision_record(
                assembler,
                flye_settings=(self.flye.settings_record()
                               if assembler == "flye" and isinstance(self.flye, FlyeAssembler)
                               else None),
                min_read_length=read_filter if isinstance(read_filter, int) else None,
            )

        if assembler == "unicycler":
            result, status = self._run_unicycler(cfg, out_dir)
            # Unicycler is strict about short reads; Flye at a relaxed
            # min-length is the usual rescue for Nanopore samples.
            if not result.success and cfg.assembly_fallback and self.flye._check_flye_installed():
                logger.warning("Unicycler failed — falling back to Flye")
                result, status = self._run_flye(
                    cfg, out_dir / "flye_fallback",
                    assembler=FlyeAssembler(min_read_length=500),
                    prefix="flye_fallback",
                )
        else:
            result, status = self._run_flye(cfg, out_dir, flye, prefix="flye")

        ctx.assembly = result
        ctx.assembly_status = status
        ctx.assembly_decision["outcome"] = assembly_outcome(ctx)

        if result.success:
            ctx.alignment_input = result.contig_path
            logger.info("  Assembly OK: %d contigs, N50=%d", result.contigs, result.n50)
        else:
            if cfg.require_assembly_success:
                raise RuntimeError(
                    f"{assembler.capitalize()} assembly failed: {result.error_message}. "
                    "Analysis stopped before alignment. Choose no assembly to search the input directly."
                )
            logger.error("  Assembly failed: %s — using raw reads", result.error_message)

    def _run_unicycler(self, cfg, out_dir: Path) -> tuple[AssemblyResult, str]:
        logger.info("  Running Unicycler (mode=%s)", self.unicycler.mode)
        r = self.unicycler.assemble(
            input_fasta=cfg.fasta_path, output_dir=out_dir,
            sample_name=assembly_file_name(cfg.sample_name),
        )
        # Normalise to AssemblyResult so downstream code has one shape.
        result = AssemblyResult(
            success=r.success,
            contig_path=r.contig_path,
            contigs=r.contigs,
            n50=r.n50,
            total_bases=r.total_bases,
            mean_contig_length=r.mean_contig_length,
            assembly_dir=out_dir,
            error_message=r.error_message,
            contig_lengths=r.contig_lengths,
        )
        return result, "unicycler_success" if r.success else "unicycler_failed"

    def _run_flye(self, cfg, out_dir: Path, assembler: FlyeAssembler, prefix: str) -> tuple[AssemblyResult, str]:
        logger.info("  Running Flye")
        r = assembler.assemble(
            input_fasta=cfg.fasta_path, output_dir=out_dir,
            sample_name=assembly_file_name(cfg.sample_name),
        )
        return r, f"{prefix}_{'success' if r.success else 'failed'}"


def assembly_file_name(sample_name: str) -> str:
    """The sample name made safe for assembler paths: Flye refuses read paths with spaces.

    Letters, digits, '.', '-' and '_' are kept; every other run of characters becomes '_'.
    Names of the evaluation runs contain only these characters, so their paths are unchanged.
    A changed name gets a short hash of the original, because two different names can
    clean to the same text ("T4 — MRSA252", "T4 MRSA252"), and the assembler empties its
    output folder before it starts, which would delete the other run's contigs.
    """
    safe = re.sub(r"[^A-Za-z0-9._-]+", "_", sample_name).strip("._") or "sample"
    if safe == sample_name:
        return safe
    return f"{safe}_{hashlib.sha256(sample_name.encode('utf-8')).hexdigest()[:8]}"


def assembly_outcome(ctx: PipelineContext) -> dict:
    """What the assembly step actually produced, for the decision record."""
    asm = ctx.assembly if (ctx.assembly and ctx.assembly.success) else None
    return {
        "status": ctx.assembly_status,
        "searched": "contigs" if asm else "input sequences",
        "contigs": asm.contigs if asm else None,
        "n50": asm.n50 if asm else None,
        "total_bases": asm.total_bases if asm else None,
        "error": (ctx.assembly.error_message or None)
                 if (ctx.assembly and not ctx.assembly.success) else None,
    }


# ── 3. Register sample ────────────────────────────────────────────────────

class RegisterSampleStep(PipelineStep):
    """Persist sample metadata (read stats + assembly stats) and get its id."""

    stage = Stage.REGISTER
    name = "Register sample"

    def __init__(self, db: DatabaseManager):
        self.db = db

    def execute(self, ctx: PipelineContext) -> None:
        asm = ctx.assembly if (ctx.assembly and ctx.assembly.success) else None
        sample = self.db.register_sample(
            name=ctx.config.sample_name,
            file_path=str(ctx.config.fasta_path),
            description=ctx.config.description,
            total_reads=ctx.stats.total_reads,
            total_bases=ctx.stats.total_bases,
            mean_read_length=ctx.stats.mean_read_length,
            n50=ctx.stats.n50,
            mean_gc_content=ctx.stats.mean_gc_content,
            # Detected from content by read_statistics; the column existed but nothing
            # populated it, so every sample read 'unknown format' (F1).
            source_format=getattr(ctx.stats.detected_format, "value",
                                  str(ctx.stats.detected_format)),
            mean_quality=ctx.stats.mean_quality,
            assembly_performed=ctx.assembly_status != "skipped",
            assembly_path=str(asm.contig_path) if asm else None,
            assembly_contigs=asm.contigs if asm else 0,
            assembly_n50=asm.n50 if asm else None,
            assembly_total_bases=asm.total_bases if asm else None,
            assembly_mean_contig_length=asm.mean_contig_length if asm else None,
            assembly_status=ctx.assembly_status,
        )
        ctx.sample_id = sample.id
        logger.info("  Sample id=%d", sample.id)


# ── 4. Alignment (one instance per reference database) ────────────────────

@dataclass(frozen=True)
class AlignmentTarget:
    """A reference database to align against."""
    hit_type: str          # "VF" or "AMR" — stored on each AlignmentHit row
    label: str
    default_db: Path

    def blast_db(self, cfg) -> Path:
        override = cfg.vfdb_blast_db if self.hit_type == "VF" else cfg.card_blast_db
        return override or self.default_db

    def enabled(self, cfg) -> bool:
        return cfg.align_virulence if self.hit_type == "VF" else cfg.align_resistance


# Index prefixes are derived from the reference FASTA paths in settings rather than
# written out again here. The CARD prefix was previously hardcoded with its stem
# duplicated ("...model.nucleotide_fasta_protein_homolog_model.fasta.blastdb"), which
# pointed at a file that never existed; because nothing built the index on demand, the
# error surfaced only as a non-zero exit from blastn (docs/AUDIT_FINDINGS.md F16).
VIRULENCE = AlignmentTarget(
    hit_type="VF",
    label="VFDB (virulence factors)",
    default_db=settings.VFDB_FASTA.with_suffix(settings.VFDB_FASTA.suffix + ".blastdb"),
)

RESISTANCE = AlignmentTarget(
    hit_type="AMR",
    label="CARD (antibiotic resistance)",
    default_db=settings.CARD_FASTA.with_suffix(settings.CARD_FASTA.suffix + ".blastdb"),
)


class AlignmentStep(PipelineStep):
    """
    BLAST/DIAMOND the reads (or contigs) against one reference database.

    One class, instantiated twice — the VFDB and CARD passes were previously
    two near-identical blocks inside run().
    """

    stage = Stage.ALIGNMENT

    def __init__(self, aligner: AlignmentWrapper, target: AlignmentTarget):
        self.aligner = aligner
        self.target = target
        self.name = f"Align vs {target.label}"

    def should_run(self, ctx: PipelineContext) -> bool:
        return self.target.enabled(ctx.config)

    def execute(self, ctx: PipelineContext) -> None:
        cfg = ctx.config
        hits, rows = self.aligner.align_sample(
            sample_path=ctx.alignment_input,
            blast_db_path=self.target.blast_db(cfg),
            sample_id=ctx.sample_id,
            hit_type=self.target.hit_type,
            tool=cfg.alignment_tool,
            word_size=cfg.word_size,
            min_identity=cfg.min_identity,
            min_coverage=cfg.min_gene_coverage,
        )
        if self.target.hit_type == "VF":
            ctx.vf_hits, ctx.vf_rows = hits, rows
        else:
            ctx.amr_hits, ctx.amr_rows = hits, rows
        logger.info("  %s hits stored: %d", self.target.hit_type, hits)


# ── 5. Classification ─────────────────────────────────────────────────────

class ClassificationStep(PipelineStep):
    """Normalise the stored hits by abundance and assign a risk level per category.

    Abundance is reads per kb of reference gene per Gb sequenced, not TPM, which is
    defined for RNA-seq transcript pools (docs/AUDIT_FINDINGS.md F9).
    """

    stage = Stage.CLASSIFY
    name = "Classify pathogenicity"

    def __init__(self, classifier: PathogenicityClassifier):
        self.classifier = classifier

    def execute(self, ctx: PipelineContext) -> None:
        classification = self.classifier.classify_sample(ctx.sample_id)
        ctx.classification = classification
        ctx.profiles = classification.profiles

        # Risk is a property of the sample, not of a single category, so it is logged
        # once here rather than per row. Abundance is reported as reads/kb/Gb; the TPM
        # this step used to log was a transcript measure that does not apply to DNA
        # read counts (docs/AUDIT_FINDINGS.md F9).
        logger.info("  Categories found: %d", len(ctx.profiles))
        for p in ctx.profiles:
            logger.info(
                "    %-28s  source=%-5s genes=%d  hits=%d  reads/kb/Gb=%.2f",
                p.category, p.source, p.unique_genes, p.hit_count,
                p.reads_per_kb_per_gb,
            )
        risk = classification.risk
        logger.info("  Sample risk: %s (%.1f/100)", risk.risk_level, risk.risk_score)
        for line in risk.rationale:
            logger.info("    - %s", line)
        if not ctx.profiles:
            logger.info(
                "  Negative result: no virulence or resistance determinants passed "
                "the detection thresholds. This is a finding, not a failure."
            )


# ── 6. Reporting ──────────────────────────────────────────────────────────

class ReportingStep(PipelineStep):
    """
    Write every output artefact: alignment-quality histograms, category bars,
    risk dashboard, JSON export.

    All plotting lives here — the alignment-quality histograms used to be
    emitted mid-alignment. Consequence: stopping before Stage.REPORT produces
    no files at all, which is the point of stopping early.
    """

    stage = Stage.REPORT
    name = "Generate reports"

    def __init__(self, reporter: PathogenicityReporter):
        self.reporter = reporter

    def execute(self, ctx: PipelineContext) -> None:
        name = ctx.config.sample_name

        # Written before the "no profiles" return so that a run with zero hits still
        # records which assembler ran and why (the website shows it on the sample page).
        if ctx.assembly_decision is None:   # assembler="none": AssemblyStep was skipped
            ctx.assembly_decision = decision_record(ctx.config.assembler)
            ctx.assembly_decision["outcome"] = assembly_outcome(ctx)
        self.reporter.export_assembly_decision(ctx.assembly_decision, name)

        for rows, hit_type in ((ctx.vf_rows, "VF"), (ctx.amr_rows, "AMR")):
            if rows:
                self.reporter.plot_alignment_quality(
                    hits_data=[{"pident": h.pident, "bitscore": h.bitscore} for h in rows],
                    sample_name=name,
                    hit_type=hit_type,
                    pident_cutoff=(settings.BLAST_MIN_IDENTITY if ctx.config.min_identity is None
                                   else ctx.config.min_identity),
                    min_gene_coverage=(settings.BLAST_MIN_GENE_COVERAGE
                                       if ctx.config.min_gene_coverage is None
                                       else ctx.config.min_gene_coverage),
                    max_evalue=settings.BLAST_EVALUE,
                )

        if not ctx.profiles:
            logger.info("  No category profiles: reporting the negative result")

        # Assembled input makes reads/kb/Gb uninterpretable (F25); the reporter needs
        # to be told so the chart and the JSON export disclose it, as the web UI does.
        interpretable = (getattr(ctx.classification, "input_kind", "unknown") == "reads"
                         and not (ctx.assembly and ctx.assembly.success))
        if ctx.profiles:
            self.reporter.plot_category_bar(ctx.profiles, name,
                                            abundance_interpretable=interpretable)
        self.reporter.plot_risk_dashboard(ctx.profiles, name,
                                          risk=getattr(ctx.classification, "risk", None),
                                          assembly_decision=ctx.assembly_decision,
                                          abundance_interpretable=interpretable)
        ctx.json_path = self.reporter.export_json(ctx.profiles, name,
                                                  abundance_interpretable=interpretable,
                                                  assembly_decision=ctx.assembly_decision)
        ctx.report_path = settings.RESULTS_DIR / f"{name}_risk_dashboard.html"
        logger.info("  Reports saved to %s", settings.RESULTS_DIR)
