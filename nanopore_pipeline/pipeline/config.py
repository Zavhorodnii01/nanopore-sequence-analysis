"""
Pipeline configuration — everything the run needs, in one immutable object.

Replaces the 12 loose keyword arguments that `PipelineRunner.run()` used to
take. Adding a knob no longer changes the runner's signature.
"""

from __future__ import annotations

from dataclasses import dataclass
from enum import IntEnum
from pathlib import Path
from typing import Optional

from config import settings

# Assembler choices. "none" = align raw reads directly; "auto" = choose from coverage
# (needs genome_size_bp, see assembly/selector.py).
ASSEMBLERS = ("none", "flye", "unicycler", "auto")
ALIGNMENT_TOOLS = ("blastn", "diamond")


class Stage(IntEnum):
    """
    Pipeline stages in execution order.

    Ordered so `stop_after` can be a simple comparison: any step whose stage
    is greater than `config.stop_after` is not executed.
    """
    READ_STATS = 1   # parse FASTA, compute N50 / GC% / read counts
    ASSEMBLY   = 2   # optional: reads -> contigs (Flye / Unicycler)
    REGISTER   = 3   # persist sample metadata
    ALIGNMENT  = 4   # BLAST/DIAMOND vs VFDB and CARD
    CLASSIFY   = 5   # abundance (reads/kb/Gb) + risk scoring
    REPORT     = 6   # HTML charts + JSON export


@dataclass(frozen=True)
class PipelineConfig:
    """Immutable description of one pipeline run."""

    # ── Input ────────────────────────────────────────────────────────────
    sample_name: str
    fasta_path: Path
    description: str = ""

    # ── Where to stop (default: run everything) ──────────────────────────
    stop_after: Stage = Stage.REPORT

    # ── Assembly (Stage.ASSEMBLY) ────────────────────────────────────────
    # One field instead of the old perform_assembly + assembler pair, which
    # allowed the contradictory state (perform_assembly=True, assembler="none").
    assembler: str = "none"
    # A failed assembly stops the run before alignment (default, as on the website).
    # No other assembler is started and the raw reads are not searched in its place,
    # so a result always comes from the route that was requested. A caller that wants
    # the earlier behaviour (record the failure, then search the raw reads) must set
    # this to False explicitly.
    require_assembly_success: bool = True
    # Expected genome size, needed by assembler="auto" to estimate coverage. None means
    # unknown (e.g. a mixed sample); "auto" then aligns the raw reads.
    genome_size_bp: Optional[int] = None
    # What the user declared for assembler="auto" ("single_isolate" or
    # "mixed_or_unknown"); recorded in the decision so the report states it.
    sample_composition: Optional[str] = None
    # The assembler the caller already showed the user for assembler="auto" (the website
    # previews the decision before the job starts). AssemblyStep recomputes the decision
    # from the reads it parsed and refuses to run a different assembler.
    expected_auto_assembler: Optional[str] = None

    # ── Alignment (Stage.ALIGNMENT) ──────────────────────────────────────
    alignment_tool: str = "blastn"
    word_size: int = settings.BLAST_WORD_SIZE   # 7 for Nanopore, 11 for clean refs
    align_virulence: bool = True                # VFDB
    align_resistance: bool = True               # CARD
    vfdb_blast_db: Optional[Path] = None        # None -> settings default
    card_blast_db: Optional[Path] = None        # None -> settings default
    # Detection thresholds. Exposed per-run because they are the main lever on the
    # sensitivity/specificity trade-off and the API contract lets a caller set them;
    # None means "use the settings default", so a run that does not specify them is
    # reproducible from settings alone.
    min_identity: Optional[float] = None        # percent identity, None -> settings
    min_gene_coverage: Optional[float] = None   # percent of reference gene covered

    def __post_init__(self) -> None:
        # Validate values only; file existence is checked by the runner.
        if self.assembler not in ASSEMBLERS:
            raise ValueError(f"assembler must be one of {ASSEMBLERS}, got {self.assembler!r}")
        if self.alignment_tool not in ALIGNMENT_TOOLS:
            raise ValueError(f"alignment_tool must be one of {ALIGNMENT_TOOLS}, got {self.alignment_tool!r}")
        if not self.sample_name:
            raise ValueError("sample_name must not be empty")
        if self.genome_size_bp is not None and self.genome_size_bp <= 0:
            raise ValueError(f"genome_size_bp must be positive, got {self.genome_size_bp!r}")
        if self.expected_auto_assembler is not None and (
                self.assembler != "auto"
                or self.expected_auto_assembler not in ("none", "flye", "unicycler")):
            raise ValueError("expected_auto_assembler needs assembler='auto' and one of "
                             f"none/flye/unicycler, got {self.expected_auto_assembler!r}")
        for name in ("min_identity", "min_gene_coverage"):
            value = getattr(self, name)
            if value is not None and not 0.0 <= value <= 100.0:
                raise ValueError(f"{name} must be a percentage in [0, 100], got {value!r}")
        object.__setattr__(self, "fasta_path", Path(self.fasta_path))

    @property
    def assembly_enabled(self) -> bool:
        return self.assembler != "none"
