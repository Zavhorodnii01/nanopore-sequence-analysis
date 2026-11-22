"""
Choose an assembler (or none) from read coverage, before assembling.

Evidence behind the rule (run_titration.py, run_gene_recovery.py): at very low coverage
assembly loses genes that the raw reads still carry (contigs cover too little of the
genome), so reads are aligned directly. Above the cut-off an assembler is used.

Coverage needs the genome size, so the caller must supply it; for an unknown genome or a
mixed sample coverage cannot be estimated and the safe choice is no assembly.

The thresholds in ``config.settings`` come from the real-read coverage titration on one
strain (Sakai, one run per cell) and sit between the tested levels, so re-check them on other
strains and read chemistries before treating them as general.

Read accuracy is deliberately NOT used. The Phred mean is not a reliable accuracy estimate
(it is descriptive only elsewhere in this project) and the comparison runs did not show an
accuracy effect: two samples with the same read identity differed only in coverage.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence

from config import settings


@dataclass(frozen=True)
class AssemblerChoice:
    assembler: str          # "none", "flye" or "unicycler"
    coverage: float | None  # estimated coverage, None when it cannot be computed
    reason: str


def estimate_coverage(read_lengths: Sequence[int], genome_size_bp: int | None,
                      min_read_length: int = settings.ASSEMBLY_MIN_READ_LENGTH) -> float | None:
    """Coverage of the reads that assemblers actually receive (>= ``min_read_length``)."""
    if not genome_size_bp or genome_size_bp <= 0:
        return None
    return sum(n for n in read_lengths if n >= min_read_length) / genome_size_bp


def choose_assembler(read_lengths: Sequence[int], genome_size_bp: int | None,
                     min_read_length: int = settings.ASSEMBLY_MIN_READ_LENGTH) -> AssemblerChoice:
    coverage = estimate_coverage(read_lengths, genome_size_bp, min_read_length)
    if coverage is None:
        return AssemblerChoice(
            "none", None,
            "genome size unknown, so coverage cannot be estimated; aligning raw reads")
    if coverage < settings.AUTO_MIN_ASSEMBLY_COVERAGE:
        return AssemblerChoice(
            "none", coverage,
            f"coverage {coverage:.1f}x is below {settings.AUTO_MIN_ASSEMBLY_COVERAGE:g}x; "
            "assembly would lose genes, aligning raw reads")
    if coverage >= settings.AUTO_UNICYCLER_MIN_COVERAGE:
        return AssemblerChoice(
            "unicycler", coverage,
            f"coverage {coverage:.1f}x is at least {settings.AUTO_UNICYCLER_MIN_COVERAGE:g}x")
    return AssemblerChoice(
        "flye", coverage,
        f"coverage {coverage:.1f}x is between {settings.AUTO_MIN_ASSEMBLY_COVERAGE:g}x "
        f"and {settings.AUTO_UNICYCLER_MIN_COVERAGE:g}x")
