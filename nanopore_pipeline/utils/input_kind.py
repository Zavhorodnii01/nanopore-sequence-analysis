"""Decide whether a sample is raw reads or assembled sequence.

This distinction changes what the results can legitimately claim. With reads, the
number of alignments to a reference gene is a depth signal and abundance
normalisation (reads per kb per Gb) is meaningful. With an assembly, each gene is
hit once per contig regardless of its copy number or coverage in the original
sample, so abundance figures are an artefact of gene length and must not be
presented as quantitative.

The project's own MRSA reference is the motivating case: one 2.9 Mb contig,
`total_reads = 1`. Without this distinction the pipeline reported abundances up to
2.9e7 "reads per kb per Gb" and a "low sequencing depth (1 reads)" caveat, both of
which are nonsense for an assembly.

Detection is a documented heuristic on read-length statistics, not a claim about the
file format — both reads and assemblies are distributed as FASTA.
"""

from __future__ import annotations

import logging

logger = logging.getLogger(__name__)

# Mean sequence length above which the input is treated as assembled. Oxford Nanopore
# read-length means are typically 1-20 kb; ultra-long protocols push individual reads
# past 100 kb but the *mean* stays well below 50 kb. A mean above this threshold
# therefore indicates contigs rather than reads. Deliberately conservative: a
# borderline case is reported as "reads", which keeps the stricter depth caveats.
ASSEMBLY_MEAN_LENGTH_BP = 50_000

# A handful of very long sequences is an assembly even if the mean is dragged down by
# short contigs.
ASSEMBLY_MAX_SEQUENCES = 100
ASSEMBLY_N50_BP = 100_000


def classify_input(total_reads: int | None, mean_read_length: float | None,
                   n50: int | None = None) -> str:
    """Return ``"reads"``, ``"assembly"`` or ``"unknown"``.

    ``"unknown"`` is returned when statistics are missing, rather than guessing;
    callers keep read-oriented wording in that case.
    """
    if not total_reads or not mean_read_length or total_reads <= 0:
        return "unknown"

    if mean_read_length >= ASSEMBLY_MEAN_LENGTH_BP:
        return "assembly"

    if (total_reads <= ASSEMBLY_MAX_SEQUENCES
            and n50 and n50 >= ASSEMBLY_N50_BP):
        return "assembly"

    return "reads"


def abundance_is_interpretable(input_kind: str) -> bool:
    """Abundance is only meaningful when alignment counts reflect sequencing depth."""
    return input_kind == "reads"
