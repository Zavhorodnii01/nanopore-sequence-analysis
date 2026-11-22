"""
Unicycler Assembler Wrapper
~~~~~~~~~~~~~~~~~~~~~~~~~~~
Wraps Unicycler hybrid/long-read assembler for Nanopore data.
Best suited for single bacterial isolates; produces polished circular contigs.

Unlike Flye, Unicycler does not require a genome size estimate and handles
graph-based assembly internally. For pure long-read input, use --mode bold
(aggressive) or --mode normal (balanced).

Note: For complex metagenomics samples, Flye is preferred. Unicycler excels
at clean single-isolate assemblies.
"""

from __future__ import annotations

import shutil
import subprocess
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

from config import settings
from nanopore_pipeline.utils.fasta_parser import compute_fasta_stats
from nanopore_pipeline.utils.logging_config import setup_logging
from nanopore_pipeline.utils.sequence_io import filter_reads_to_fasta

logger = setup_logging("assembly.unicycler")

# Valid Unicycler assembly modes
VALID_MODES = ("conservative", "normal", "bold")


@dataclass
class UnicyclerResult:
    """Result container for Unicycler assembly operation."""
    success: bool
    contig_path: Optional[Path] = None
    contigs: int = 0
    n50: int = 0
    total_bases: int = 0
    mean_contig_length: float = 0.0
    error_message: str = ""
    contig_lengths: list = field(default_factory=list)


class UnicyclerAssembler:
    """
    Wrapper for Unicycler de novo assembler.

    Unicycler is optimized for:
    - Single bacterial isolates (not metagenomics)
    - Long Nanopore reads (long-read only mode)
    - Hybrid assembly when short reads are also available

    Mode guide:
      conservative — fewer misassemblies, may miss some sequence
      normal       — balanced (default)
      bold         — more contiguous, higher misassembly risk
    """

    def __init__(
        self,
        mode: str = "normal",
        threads: int = None,
        min_read_length: int = settings.ASSEMBLY_MIN_READ_LENGTH,
    ):
        if mode not in VALID_MODES:
            raise ValueError(
                f"Invalid Unicycler mode '{mode}'. Must be one of: {VALID_MODES}"
            )
        self.mode = mode
        # Default to 1 thread if not specified; callers can pass os.cpu_count()
        self.threads = threads if threads is not None else 1
        # Same default as FlyeAssembler so both tools are given identical reads.
        self.min_read_length = min_read_length
        logger.info(
            "UnicyclerAssembler initialized: mode=%s, threads=%d, min_read_length=%d",
            self.mode, self.threads, self.min_read_length,
        )

    # Known install locations for unicycler binary
    _UNICYCLER_PATHS = [
        "/opt/homebrew/Caskroom/miniconda/base/envs/bioinfo/bin/unicycler",
        "/opt/homebrew/Caskroom/miniconda/base/bin/unicycler",
        "/opt/miniconda3/envs/bioinfo/bin/unicycler",
    ]

    @staticmethod
    def is_available() -> bool:
        """Check if Unicycler is available in PATH or known conda env locations."""
        if shutil.which("unicycler"):
            return True
        return any(Path(p).exists() for p in UnicyclerAssembler._UNICYCLER_PATHS)

    @staticmethod
    def _binary() -> str:
        """Return the unicycler binary path."""
        found = shutil.which("unicycler")
        if found:
            return found
        for p in UnicyclerAssembler._UNICYCLER_PATHS:
            if Path(p).exists():
                return p
        return "unicycler"

    def assemble(
        self,
        input_fasta: Path,
        output_dir: Path,
        sample_name: str,
    ) -> UnicyclerResult:
        """
        Run Unicycler long-read assembly on Nanopore reads.

        Args:
            input_fasta: Path to FASTA/FASTQ file with Nanopore reads
            output_dir: Directory for assembly output (will be created)
            sample_name: Sample identifier (for logging)

        Returns:
            UnicyclerResult with assembly metadata or error details
        """
        input_fasta = Path(input_fasta)
        output_dir = Path(output_dir)

        # ── Prerequisite checks ───────────────────────────────────────────
        if not input_fasta.exists():
            error_msg = f"Input FASTA not found: {input_fasta}"
            logger.error(error_msg)
            return UnicyclerResult(success=False, error_message=error_msg)

        if not self.is_available():
            error_msg = (
                "Unicycler not found in PATH. "
                "Install with: conda install -c bioconda unicycler"
            )
            logger.error(error_msg)
            return UnicyclerResult(success=False, error_message=error_msg)

        # ── Create output directory (wipe stale runs to avoid racon conflicts) ──
        import shutil as _shutil
        if output_dir.exists():
            _shutil.rmtree(output_dir)
        output_dir.mkdir(parents=True, exist_ok=True)

        # ── Filter short reads (identical filter to FlyeAssembler) ────────
        filtered_fasta = output_dir / f"{sample_name}_filtered.fasta"
        retained, total = filter_reads_to_fasta(
            input_fasta, filtered_fasta, self.min_read_length,
        )
        logger.info(
            "Retained %d of %d reads >= %d bp", retained, total, self.min_read_length,
        )
        if retained == 0:
            error_msg = f"No reads >= {self.min_read_length}bp remaining after filtering"
            logger.error(error_msg)
            return UnicyclerResult(success=False, error_message=error_msg)

        # ── Build Unicycler command ───────────────────────────────────────
        cmd = [
            self._binary(),
            "-l", str(filtered_fasta),
            "-o", str(output_dir),
            "-t", str(self.threads),
            "--mode", self.mode,
        ]

        logger.info("Running Unicycler assembly for sample '%s'", sample_name)
        logger.info("Command: %s", " ".join(cmd))

        # ── Run Unicycler ─────────────────────────────────────────────────
        log_file = output_dir / "unicycler_run.log"
        try:
            with open(log_file, "w", encoding="utf-8") as log_fh:
                result = subprocess.run(
                    cmd,
                    stdout=log_fh,
                    stderr=subprocess.STDOUT,
                    check=False,
                    text=True,
                )

            if result.returncode != 0:
                error_msg = (
                    f"Unicycler exited with code {result.returncode}. "
                    f"Check log: {log_file}"
                )
                logger.error(error_msg)

                # Surface last 20 lines of log for quick diagnosis
                with open(log_file, "r", encoding="utf-8") as log_fh:
                    lines = log_fh.readlines()
                    error_context = "".join(lines[-20:])
                    logger.error("Unicycler error context:\n%s", error_context)

                return UnicyclerResult(success=False, error_message=error_msg)

        except subprocess.TimeoutExpired:
            # Unicycler has no built-in timeout param; guard with OS-level signal
            error_msg = "Unicycler assembly timed out"
            logger.error(error_msg)
            return UnicyclerResult(success=False, error_message=error_msg)
        except Exception as e:
            error_msg = f"Unicycler assembly failed: {str(e)}"
            logger.exception(error_msg)
            return UnicyclerResult(success=False, error_message=error_msg)

        # ── Verify output ─────────────────────────────────────────────────
        contig_path = output_dir / "assembly.fasta"
        if not contig_path.exists():
            error_msg = (
                f"Unicycler completed but no assembly.fasta produced in {output_dir}"
            )
            logger.error(error_msg)
            return UnicyclerResult(success=False, error_message=error_msg)

        # ── Compute assembly statistics ───────────────────────────────────
        try:
            stats = compute_fasta_stats(contig_path)

            if stats.total_reads == 0:
                error_msg = "Unicycler produced an empty assembly.fasta"
                logger.error(error_msg)
                return UnicyclerResult(
                    success=False,
                    error_message=error_msg,
                    contig_path=contig_path,
                )

            logger.info(
                "Assembly successful: %d contigs, N50=%d, total_bases=%d",
                stats.total_reads, stats.n50, stats.total_bases,
            )

            return UnicyclerResult(
                success=True,
                contig_path=contig_path,
                contigs=stats.total_reads,
                n50=stats.n50,
                total_bases=stats.total_bases,
                mean_contig_length=stats.mean_read_length,
                contig_lengths=stats.read_lengths,
            )

        except Exception as e:
            error_msg = f"Failed to compute assembly statistics: {str(e)}"
            logger.exception(error_msg)
            return UnicyclerResult(
                success=False,
                error_message=error_msg,
                contig_path=contig_path,
            )
