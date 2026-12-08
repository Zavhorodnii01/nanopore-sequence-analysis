"""
Sequence input/output with explicit format detection.

Rationale
---------
The original implementation exposed a FASTA-only parser that treated every line
not starting with ``>`` as sequence.  Two files in ``data/samples`` are FASTQ
content carrying a ``.fasta`` extension; parsing them under FASTA rules consumed
quality strings as nucleotides and ``+`` separators as records, which inflated the
apparent mean read length of one sample to 602 kb and reduced its apparent read
count from ~5,000 to 550.  Every downstream statistic derived from those files was
wrong.

This module therefore refuses to guess.  It sniffs the first non-blank character
of a file (``>`` = FASTA, ``@`` = FASTQ), parses under the corresponding grammar,
and validates the residue alphabet.  A file whose extension disagrees with its
content is parsed according to its *content* and the disagreement is logged, so a
mislabelled file can never again be silently misread.

References
----------
Cock PJA, Fields CJ, Goto N, Heuer ML, Rice PM (2010) The Sanger FASTQ file format
for sequences with quality scores, and the Solexa/Illumina FASTQ variants.
Nucleic Acids Research 38(6):1767-1771.
"""

from __future__ import annotations

import gzip
from collections import Counter
from contextlib import contextmanager
import logging
import random
from dataclasses import dataclass, field
from tempfile import TemporaryDirectory
from enum import Enum
from pathlib import Path
from typing import IO, Iterator, Sequence

logger = logging.getLogger(__name__)

# IUPAC nucleotide codes (Cornish-Bowden 1985, NAR 13:3021-3030) plus gap/stop
# characters that legitimately occur in reference FASTA files.
IUPAC_NUCLEOTIDES = set("ACGTURYKMSWBDHVN")
_ALLOWED_EXTRA = set("-.*")
VALID_NUCLEOTIDE_CHARS = IUPAC_NUCLEOTIDES | {c.lower() for c in IUPAC_NUCLEOTIDES} | _ALLOWED_EXTRA


class SequenceFormat(str, Enum):
    """Detected on-disk sequence format."""

    FASTA = "fasta"
    FASTQ = "fastq"


class SequenceFormatError(ValueError):
    """Raised when a file cannot be parsed under the format its content implies."""


@dataclass(frozen=True)
class SequenceRecord:
    """A single sequence record.

    ``quality`` is populated only for FASTQ input and is retained so that
    quality-aware filtering remains possible; it is never treated as sequence.
    """

    id: str
    description: str
    sequence: str
    quality: str | None = None

    @property
    def header(self) -> str:
        """The original header line without its ``>``/``@`` marker.

        Reference-database parsers match against the whole header, since VFDB and
        CARD encode their structured fields across both the identifier and the
        description (e.g. ``VFG000676(gb|NP_388174) (plcA) ... [VFC0001]``).
        """
        return f"{self.id} {self.description}".strip() if self.description else self.id

    @property
    def length(self) -> int:
        return len(self.sequence)

    @property
    def gc_content(self) -> float:
        """GC fraction over unambiguous G/C/A/T positions.

        Ambiguity codes and gaps are excluded from the denominator rather than
        counted as AT, which would bias GC downward in reference sequences that
        contain N runs.
        """
        seq = self.sequence.upper()
        gc = seq.count("G") + seq.count("C")
        at = seq.count("A") + seq.count("T")
        denom = gc + at
        return (gc / denom) if denom else 0.0

    @property
    def mean_quality(self) -> float | None:
        """Mean Phred score, or ``None`` for FASTA input.

        Note that averaging Phred scores arithmetically overestimates quality;
        this value is reported for description only and is not used for filtering.
        """
        if not self.quality:
            return None
        return sum(ord(c) - 33 for c in self.quality) / len(self.quality)


@dataclass
class SequenceStats:
    """Summary statistics for a sequence file."""

    total_records: int
    total_bases: int
    mean_length: float
    median_length: int
    min_length: int
    max_length: int
    n50: int
    mean_gc_content: float
    detected_format: SequenceFormat
    # Base-weighted mean Phred over the whole file; None for FASTA input, which
    # carries no quality scores. Averaging Phred scores arithmetically overestimates
    # quality (they are log-scaled), so this is descriptive only and is never used to
    # filter reads or hits.
    mean_quality: float | None = None
    # The basecaller's own predicted error rate: the mean over all bases of
    # 10^(-Q/10), the error probability each Phred score stands for. Unlike the
    # arithmetic mean Phred above, this is the correct average. It is still a
    # prediction by the basecaller, not a measurement against a reference genome.
    # None for FASTA input. Descriptive only, never used to filter.
    expected_error_rate: float | None = None
    lengths: list[int] = field(default_factory=list, repr=False)

    # Retained for backwards compatibility with the original FastaStats API.
    @property
    def total_reads(self) -> int:
        return self.total_records

    @property
    def mean_read_length(self) -> float:
        return self.mean_length

    @property
    def min_read_length(self) -> int:
        return self.min_length

    @property
    def max_read_length(self) -> int:
        return self.max_length

    @property
    def read_lengths(self) -> list[int]:
        return self.lengths

    def as_dict(self) -> dict:
        return {
            "total_records": self.total_records,
            "total_bases": self.total_bases,
            "mean_length": round(self.mean_length, 2),
            "median_length": self.median_length,
            "min_length": self.min_length,
            "max_length": self.max_length,
            "n50": self.n50,
            "mean_gc_content": round(self.mean_gc_content, 4),
            "detected_format": self.detected_format.value,
        }


def _open_text(path: Path) -> IO[str]:
    """Open plain or gzip-compressed text transparently."""
    with open(path, "rb") as probe:
        magic = probe.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt", errors="replace")
    return open(path, "r", errors="replace")


def detect_format(path: Path) -> SequenceFormat:
    """Determine the format from file content, never from the file extension.

    Raises
    ------
    SequenceFormatError
        If the first non-blank character is neither ``>`` nor ``@``.
    """
    path = Path(path)
    with _open_text(path) as fh:
        for line in fh:
            stripped = line.strip()
            if not stripped:
                continue
            if stripped.startswith(">"):
                detected = SequenceFormat.FASTA
            elif stripped.startswith("@"):
                detected = SequenceFormat.FASTQ
            else:
                raise SequenceFormatError(
                    f"{path.name}: first record starts with {stripped[:1]!r}; "
                    "expected '>' (FASTA) or '@' (FASTQ)."
                )
            break
        else:
            raise SequenceFormatError(f"{path.name}: file is empty.")

    suffix = path.suffix.lower()
    implied = {
        ".fasta": SequenceFormat.FASTA, ".fa": SequenceFormat.FASTA,
        ".fas": SequenceFormat.FASTA, ".fna": SequenceFormat.FASTA,
        ".fastq": SequenceFormat.FASTQ, ".fq": SequenceFormat.FASTQ,
    }.get(suffix)
    if implied is not None and implied is not detected:
        logger.warning(
            "%s has extension '%s' implying %s but its content is %s; "
            "parsing as %s. Rename the file to avoid downstream confusion.",
            path.name, suffix, implied.value, detected.value, detected.value,
        )
    return detected


def _validate_alphabet(seq: str, record_id: str, path_name: str, checked: int) -> None:
    """Reject sequences containing non-nucleotide characters.

    Only the first ``VALIDATE_FIRST_N`` records are checked in full, because
    validating every base of a multi-gigabyte file costs more than it detects:
    format corruption is visible in the first records or not at all.
    """
    bad = {c for c in seq if c not in VALID_NUCLEOTIDE_CHARS}
    if bad:
        sample = "".join(sorted(bad))[:20]
        raise SequenceFormatError(
            f"{path_name}: record {record_id!r} (record #{checked}) contains "
            f"non-nucleotide characters {sample!r}. This is the signature of FASTQ "
            "quality strings being read as sequence, or of a protein FASTA supplied "
            "where nucleotides were expected."
        )


VALIDATE_FIRST_N = 100


def parse_fasta_records(fh: IO[str], path_name: str, validate: bool) -> Iterator[SequenceRecord]:
    header: str | None = None
    chunks: list[str] = []
    n = 0
    for line in fh:
        line = line.rstrip("\r\n")
        if line.startswith(">"):
            if header is not None:
                seq = "".join(chunks)
                n += 1
                if validate and n <= VALIDATE_FIRST_N:
                    _validate_alphabet(seq, header.split()[0] if header else "", path_name, n)
                yield _make_record(header, seq)
            header = line[1:]
            chunks = []
        elif line:
            chunks.append(line)
    if header is not None:
        seq = "".join(chunks)
        n += 1
        if validate and n <= VALIDATE_FIRST_N:
            _validate_alphabet(seq, header.split()[0] if header else "", path_name, n)
        yield _make_record(header, seq)


def parse_fastq_records(fh: IO[str], path_name: str, validate: bool) -> Iterator[SequenceRecord]:
    """Parse strict 4-line FASTQ.

    Multi-line FASTQ is not supported deliberately: it is ambiguous (a quality
    line may begin with '@') and no modern basecaller emits it. A malformed file
    raises rather than being silently truncated.
    """
    n = 0
    while True:
        header = fh.readline()
        if not header:
            return
        header = header.rstrip("\r\n")
        if not header:
            continue
        if not header.startswith("@"):
            raise SequenceFormatError(
                f"{path_name}: expected '@' at start of FASTQ record #{n + 1}, got {header[:30]!r}. "
                "The file may use multi-line FASTQ, which is not supported."
            )
        seq = fh.readline().rstrip("\r\n")
        plus = fh.readline()
        qual = fh.readline().rstrip("\r\n")
        if not plus.startswith("+"):
            raise SequenceFormatError(
                f"{path_name}: expected '+' separator in FASTQ record #{n + 1}, got {plus[:30]!r}."
            )
        if len(seq) != len(qual):
            raise SequenceFormatError(
                f"{path_name}: FASTQ record #{n + 1} has sequence length {len(seq)} "
                f"but quality length {len(qual)}."
            )
        n += 1
        if validate and n <= VALIDATE_FIRST_N:
            _validate_alphabet(seq, header[1:].split()[0], path_name, n)
        yield _make_record(header[1:], seq, qual)


def _make_record(header: str, sequence: str, quality: str | None = None) -> SequenceRecord:
    parts = header.split(None, 1)
    rec_id = parts[0] if parts else ""
    desc = parts[1] if len(parts) > 1 else ""
    return SequenceRecord(id=rec_id, description=desc, sequence=sequence, quality=quality)


def parse_sequences(
    path: Path | str,
    fmt: SequenceFormat | None = None,
    validate: bool = True,
) -> Iterator[SequenceRecord]:
    """Stream records from a FASTA or FASTQ file, detecting the format by content.

    Parameters
    ----------
    path
        File to read; gzip-compressed input is handled transparently.
    fmt
        Force a format instead of detecting it. Used by tests.
    validate
        Check the residue alphabet of the first ``VALIDATE_FIRST_N`` records.

    Yields
    ------
    SequenceRecord
    """
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"Sequence file not found: {path}")
    detected = fmt or detect_format(path)
    with _open_text(path) as fh:
        parser = parse_fasta_records if detected is SequenceFormat.FASTA else parse_fastq_records
        yield from parser(fh, path.name, validate)


# Backwards-compatible alias: existing call sites import ``parse_fasta``.
def parse_fasta(path: Path | str) -> Iterator[SequenceRecord]:
    """Deprecated alias for :func:`parse_sequences` retained for existing callers."""
    yield from parse_sequences(path)


def compute_n50(lengths: Sequence[int]) -> int:
    """N50: the length L such that sequences of length >= L cover >= 50% of total bases.

    Computed by descending-sort and cumulative sum, which is the standard
    definition (Miller, Koren & Sutton 2010, Genomics 95:315-327).
    """
    if not lengths:
        return 0
    ordered = sorted(lengths, reverse=True)
    half = sum(ordered) / 2
    cumulative = 0
    for length in ordered:
        cumulative += length
        if cumulative >= half:
            return length
    return ordered[-1]


def compute_stats(path: Path | str, validate: bool = True) -> SequenceStats:
    """Single-pass summary statistics over a sequence file."""
    path = Path(path)
    detected = detect_format(path)
    lengths: list[int] = []
    total_bases = 0
    gc = 0
    at = 0
    qual_sum = 0.0
    qual_bases = 0
    qual_counts: Counter[str] = Counter()
    for record in parse_sequences(path, fmt=detected, validate=validate):
        seq = record.sequence.upper()
        lengths.append(len(seq))
        total_bases += len(seq)
        gc += seq.count("G") + seq.count("C")
        at += seq.count("A") + seq.count("T")
        if record.quality:
            qual_sum += sum(ord(c) - 33 for c in record.quality)
            qual_bases += len(record.quality)
            qual_counts.update(record.quality)

    if not lengths:
        raise SequenceFormatError(f"{path.name}: no sequence records found.")

    ordered = sorted(lengths)
    mid = len(ordered) // 2
    median = ordered[mid] if len(ordered) % 2 else (ordered[mid - 1] + ordered[mid]) // 2
    return SequenceStats(
        total_records=len(lengths),
        total_bases=total_bases,
        mean_length=total_bases / len(lengths),
        median_length=median,
        min_length=ordered[0],
        max_length=ordered[-1],
        n50=compute_n50(lengths),
        # PERCENT, not a fraction. The whole project uses percent for this field:
        # docs/API_CONTRACT.md shows 33.1, the frontend appends '%' to it, the
        # reporter formats it as '%', and SequenceRecord.gc_content is a fraction on
        # purpose. Returning a fraction here silently renders 50 % GC as "0.5%".
        mean_gc_content=(100.0 * gc / (gc + at)) if (gc + at) else 0.0,
        detected_format=detected,
        # Base-weighted, so long reads are not under-counted relative to short ones.
        mean_quality=(qual_sum / qual_bases) if qual_bases else None,
        expected_error_rate=(
            sum(n * 10 ** (-(ord(c) - 33) / 10) for c, n in qual_counts.items()) / qual_bases
            if qual_bases else None),
        lengths=lengths,
    )


# Read-length cut-offs shown on the website, so a user can see how many reads and
# bases a minimum-read-length filter keeps before choosing it. The assembly filter
# offers the same values (ASSEMBLY_READ_LENGTH_CHOICES in config/settings.py).
LENGTH_CUTOFFS = (500, 1000, 2000, 5000)


def length_breakdown(lengths: Sequence[int], cutoffs: Sequence[int] = LENGTH_CUTOFFS) -> list[dict]:
    """Reads and bases at or above each cut-off: ``[{"min_length", "reads", "bases"}]``."""
    return [{"min_length": cut,
             "reads": sum(1 for n in lengths if n >= cut),
             "bases": sum(n for n in lengths if n >= cut)} for cut in cutoffs]


def write_fasta(records: Iterator[SequenceRecord] | list[SequenceRecord],
                path: Path | str, line_width: int = 60) -> int:
    """Write records as wrapped FASTA. Returns the number of records written."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    n = 0
    with open(path, "w") as fh:
        for rec in records:
            header = f">{rec.id} {rec.description}".rstrip()
            fh.write(header + "\n")
            seq = rec.sequence
            for i in range(0, len(seq), line_width):
                fh.write(seq[i:i + line_width] + "\n")
            n += 1
    return n


def filter_reads_to_fasta(input_path: Path | str, output_path: Path | str,
                          min_length: int) -> tuple[int, int]:
    """Copy reads of at least ``min_length`` bases into a FASTA file.

    Reads FASTA or FASTQ (detected by content) and always writes FASTA, so every
    assembler is handed identical, correctly parsed input. Returns
    ``(retained, total)`` read counts.
    """
    total = 0

    def _kept() -> Iterator[SequenceRecord]:
        nonlocal total
        for rec in parse_sequences(input_path):
            total += 1
            if rec.length >= min_length:
                yield rec

    retained = write_fasta(_kept(), output_path)
    return retained, total


def needs_fasta_conversion(path: Path | str) -> bool:
    """True when ``blastn -query`` cannot read the file as it is.

    BLAST reads plain FASTA only. FASTQ (detected from the content, whatever the file
    is called) and gzip-compressed files must be converted first. Plain FASTA, which
    includes assembler contigs and reference genomes, is used unchanged.
    """
    path = Path(path)
    with open(path, "rb") as probe:
        if probe.read(2) == b"\x1f\x8b":
            return True
    return detect_format(path) is SequenceFormat.FASTQ


@contextmanager
def fasta_for_search(path: Path | str) -> Iterator[Path]:
    """Yield a file that the sequence search can read: ``path`` itself or a FASTA copy.

    FASTQ and gzip input is converted with every read kept
    (``filter_reads_to_fasta(path, copy, 0)``, the conversion the website's staged
    workflow applies before its search). The copy lives in a temporary folder that is
    removed when the ``with`` block ends. Plain FASTA is passed through untouched, so
    its search results do not change.

    Before this, a FASTQ file reached ``blastn -query`` as it was. BLAST read every
    quality line that starts with '>' as a FASTA header, so the search ran on
    fragments of reads and quality strings instead of the reads.
    """
    path = Path(path)
    if not needs_fasta_conversion(path):
        yield path
        return
    with TemporaryDirectory(prefix="nanopore-search-input-") as tmp:
        converted = Path(tmp) / f"{path.name}.search.fasta"
        kept, total = filter_reads_to_fasta(path, converted, 0)
        logger.info("Converted %s to FASTA for the search (%d of %d reads)", path.name, kept, total)
        yield converted


def subsample_to_coverages(input_path: Path | str, genome_size: int,
                           coverages: Sequence[float], out_dir: Path | str,
                           min_length: int, seed: int = 1) -> dict[float, dict | None]:
    """Write nested, reproducible random read subsets that target given coverages.

    Only reads of at least ``min_length`` bases are used, and coverage is measured on
    those reads (total bases / ``genome_size``). Each read gets one uniform draw ``u``
    and joins the subset for coverage ``c`` when ``u < c * genome_size / total_bases``,
    so the same seed always gives the same subsets and a lower-coverage subset is
    contained in every higher one. A coverage the input cannot reach maps to ``None``.
    Reads are written as FASTA with only their id as header.

    Returns ``{coverage: {"path", "reads", "bases", "actual_coverage"}}``.
    """
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    total_bases = sum(r.length for r in parse_sequences(input_path)
                      if r.length >= min_length)
    prob = {c: c * genome_size / total_bases for c in coverages} if total_bases else {}
    reachable = sorted(c for c, p in prob.items() if p <= 1.0)

    paths = {c: out_dir / f"cov{c:g}x.fasta" for c in reachable}
    counts = {c: [0, 0] for c in reachable}
    handles = {c: open(paths[c], "w", encoding="utf-8") for c in reachable}
    rng = random.Random(seed)
    try:
        for rec in parse_sequences(input_path):
            if rec.length < min_length:
                continue
            u = rng.random()
            for c in reachable:
                if u < prob[c]:
                    handles[c].write(f">{rec.id}\n{rec.sequence}\n")
                    counts[c][0] += 1
                    counts[c][1] += rec.length
    finally:
        for fh in handles.values():
            fh.close()

    result: dict[float, dict | None] = {}
    for c in coverages:
        if c in paths:
            n, b = counts[c]
            result[c] = {"path": str(paths[c]), "reads": n, "bases": b,
                         "actual_coverage": round(b / genome_size, 2)}
        else:
            logger.warning("Input has only %.1fx usable coverage; cannot reach %gx.",
                           total_bases / genome_size, c)
            result[c] = None
    return result
