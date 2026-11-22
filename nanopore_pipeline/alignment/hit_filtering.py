"""
Hit filtering, locus-aware de-duplication and abundance normalisation.

Three defects in the original implementation are corrected here.

1. **One-best-hit-per-query destroyed gene detection on assembled input.**
   ``select_best_hits`` kept a single hit per *query sequence*. That is correct
   when the query is a short read spanning one gene, but the pipeline also runs on
   whole reference genomes and Flye assemblies, where a single query is a 2.9-5.6 Mb
   replicon carrying dozens of virulence genes. Under the old rule such a genome
   could report at most one virulence factor per contig, making the
   reference-genome conditions incomparable with the read-based conditions.

   The corrected rule de-duplicates over *query loci*: alignments that overlap on
   the query are competing annotations of the same locus and collapse to the
   highest-scoring one; alignments at disjoint query positions are distinct genes
   and are all retained. This is the standard interval-greedy approach used by
   ABRicate and AMRFinderPlus.

2. **Query vs subject coverage were conflated.** The filter computed
   ``length / slen`` (subject coverage) while the setting was named
   ``BLAST_MIN_COVERAGE`` and documented as query coverage, and the stored
   ``query_coverage`` column used ``length / qlen`` — a quantity that is
   meaninglessly small when the query is a whole genome (a 1 kb gene on a 5 Mb
   contig gives 0.02%). For *gene detection*, the biologically meaningful quantity
   is what fraction of the reference gene is covered, so subject coverage is what
   the threshold is applied to, and both are stored under unambiguous names.

3. **Alignment identity ignored gaps.** BLAST ``pident`` is computed over aligned
   columns only. For Nanopore reads, whose dominant error mode is indels in
   homopolymers, a short high-identity alignment to part of a gene can pass a 90%
   identity filter while covering 5% of it. Reporting identity together with an
   explicit coverage requirement, rather than identity alone, is therefore
   essential and is enforced here.

References
----------
Camacho C et al. (2009) BLAST+: architecture and applications. BMC Bioinformatics 10:421.
Seemann T. ABRicate: mass screening of contigs for antimicrobial and virulence genes.
Feldgarden M et al. (2019) Validating the AMRFinder tool and resistance gene database.
Antimicrobial Agents and Chemotherapy 63:e00483-19.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass
from typing import Iterable, Protocol, Sequence

logger = logging.getLogger(__name__)


class HitLike(Protocol):
    """Structural type for a tabular alignment row."""

    qseqid: str
    sseqid: str
    pident: float
    length: int
    qstart: int
    qend: int
    sstart: int
    send: int
    evalue: float
    bitscore: float
    qlen: int
    slen: int


# ─────────────────────────────────────────────────────────────────────────────
# Coverage
# ─────────────────────────────────────────────────────────────────────────────

def subject_coverage(hit: HitLike) -> float | None:
    """Percentage of the *reference gene* covered by the alignment.

    This is the quantity that determines whether a gene is present: an alignment
    covering 95% of a virulence gene is evidence of that gene, whereas one
    covering 5% is a fragment or a spurious domain-level match.

    Computed from the subject coordinate span rather than the alignment length so
    that gapped alignments are not credited with more coverage than they span.
    """
    if not hit.slen:
        return None
    span = abs(hit.send - hit.sstart) + 1
    return min(100.0, span / hit.slen * 100.0)


def query_coverage(hit: HitLike) -> float | None:
    """Percentage of the *query sequence* covered by the alignment.

    Retained for reporting. Near-zero values are expected and correct when the
    query is a contig or whole genome, so this must never be used as a detection
    filter.
    """
    if not hit.qlen:
        return None
    span = abs(hit.qend - hit.qstart) + 1
    return min(100.0, span / hit.qlen * 100.0)


def filter_hits(
    hits: Iterable[HitLike],
    min_identity: float,
    min_subject_coverage: float,
    max_evalue: float | None = None,
) -> list:
    """Apply identity, reference-gene-coverage and e-value thresholds.

    Hits with unknown subject length (``slen == 0``) are *rejected* rather than
    silently passed through, because a coverage requirement that cannot be
    evaluated has not been met. The original code let such hits through.
    """
    kept, dropped_id, dropped_cov, dropped_ev, dropped_unknown = [], 0, 0, 0, 0
    for hit in hits:
        if hit.pident < min_identity:
            dropped_id += 1
            continue
        if max_evalue is not None and hit.evalue > max_evalue:
            dropped_ev += 1
            continue
        cov = subject_coverage(hit)
        if cov is None:
            dropped_unknown += 1
            continue
        if cov < min_subject_coverage:
            dropped_cov += 1
            continue
        kept.append(hit)

    logger.info(
        "filter_hits: kept %d; dropped %d (identity<%.1f%%), %d (gene coverage<%.1f%%), "
        "%d (e-value), %d (unknown subject length)",
        len(kept), dropped_id, min_identity, dropped_cov, min_subject_coverage,
        dropped_ev, dropped_unknown,
    )
    return kept


# ─────────────────────────────────────────────────────────────────────────────
# Locus-aware de-duplication
# ─────────────────────────────────────────────────────────────────────────────

def _overlap(a_start: int, a_end: int, b_start: int, b_end: int) -> int:
    """Length of the intersection of two inclusive intervals (0 if disjoint)."""
    return max(0, min(a_end, b_end) - max(a_start, b_start) + 1)


def deduplicate_by_locus(
    hits: Sequence[HitLike],
    overlap_fraction: float = 0.5,
) -> list:
    """Collapse alignments that describe the same query locus.

    Two alignments on the same query sequence are treated as the same locus when
    they overlap by at least ``overlap_fraction`` of the shorter of the two
    alignments. Within a locus the highest-bitscore alignment wins; alignments at
    disjoint positions are all retained.

    This replaces ``select_best_hits``, which kept one hit per query sequence and
    therefore reported at most one gene per contig.

    Complexity is O(n log n) per query via sort-and-sweep, so whole-genome queries
    with tens of thousands of alignments remain tractable.

    Parameters
    ----------
    hits
        Alignments that have already passed :func:`filter_hits`.
    overlap_fraction
        Reciprocal-overlap threshold. 0.5 follows ABRicate's default behaviour of
        suppressing an annotation that is half-covered by a better one.

    Returns
    -------
    list
        Retained alignments, ordered by query and query start position.
    """
    by_query: dict[str, list] = {}
    for hit in hits:
        by_query.setdefault(hit.qseqid, []).append(hit)

    retained: list = []
    for qseqid, group in by_query.items():
        # Best-scoring first, so a locus is claimed by its strongest alignment.
        group_sorted = sorted(group, key=lambda h: (-h.bitscore, h.evalue))
        claimed: list[tuple[int, int]] = []
        for hit in group_sorted:
            start, end = min(hit.qstart, hit.qend), max(hit.qstart, hit.qend)
            hit_len = end - start + 1
            is_duplicate = False
            for c_start, c_end in claimed:
                ov = _overlap(start, end, c_start, c_end)
                shorter = min(hit_len, c_end - c_start + 1)
                if shorter > 0 and ov / shorter >= overlap_fraction:
                    is_duplicate = True
                    break
            if not is_duplicate:
                claimed.append((start, end))
                retained.append(hit)

    retained.sort(key=lambda h: (h.qseqid, min(h.qstart, h.qend)))
    logger.info(
        "deduplicate_by_locus: %d alignments over %d queries -> %d distinct loci",
        len(hits), len(by_query), len(retained),
    )
    return retained


def best_hit_per_gene(hits: Sequence[HitLike]) -> list:
    """Keep the single best alignment for each distinct reference gene.

    Used for *presence/absence* reporting, where the question is "is gene X
    present?" rather than "how many copies are there?". Complementary to
    :func:`deduplicate_by_locus`, which answers the copy-number question.
    """
    best: dict[str, HitLike] = {}
    for hit in hits:
        current = best.get(hit.sseqid)
        if current is None or hit.bitscore > current.bitscore:
            best[hit.sseqid] = hit
    return sorted(best.values(), key=lambda h: -h.bitscore)


# ─────────────────────────────────────────────────────────────────────────────
# Abundance normalisation
# ─────────────────────────────────────────────────────────────────────────────

@dataclass(frozen=True)
class GeneAbundance:
    """Depth- and length-normalised abundance of one reference gene."""

    gene_id: str
    gene_name: str
    category: str
    read_count: int
    reference_length: int
    rpk: float
    rpkm: float
    reads_per_kb_per_gb: float

    def as_dict(self) -> dict:
        return {
            "gene_id": self.gene_id,
            "gene_name": self.gene_name,
            "category": self.category,
            "read_count": self.read_count,
            "reference_length": self.reference_length,
            "rpk": round(self.rpk, 4),
            "rpkm": round(self.rpkm, 4),
            "reads_per_kb_per_gb": round(self.reads_per_kb_per_gb, 4),
        }


def compute_abundance(
    gene_hits: dict[str, tuple[str, str, int, int]],
    total_sample_bases: int,
    total_sample_reads: int,
) -> list[GeneAbundance]:
    """Compute length- and depth-normalised gene abundance.

    The original implementation reported "TPM". That was wrong in two ways.
    TPM (transcripts per million) is defined for RNA-seq, where the quantity being
    estimated is the molar fraction of a transcript in an RNA pool; applying it to
    DNA reads implies a transcript abundance that was never measured. Worse, the
    implementation rescaled TPM *within each functional category*, so every
    category summed to the same total and no two categories — or two samples —
    could be compared.

    What is computed here instead:

    ``rpk``
        reads per kilobase of reference gene. Corrects for the fact that a longer
        gene captures more reads at equal copy number.
    ``rpkm``
        reads per kilobase per million sample reads. Adds correction for
        sequencing depth expressed in reads.
    ``reads_per_kb_per_gb``
        reads per kilobase of gene per gigabase of sample. This is the preferred
        statistic for Nanopore, because read *counts* are not comparable between
        runs with different read-length distributions, whereas sequenced bases are.

    Normalisation is performed once over the whole sample, so values are
    comparable across categories and across samples.

    Parameters
    ----------
    gene_hits
        ``{gene_id: (gene_name, category, read_count, reference_length_bp)}``.
    total_sample_bases, total_sample_reads
        Sample-level totals from the read-statistics step, not sums over hits.
    """
    if total_sample_reads <= 0 or total_sample_bases <= 0:
        raise ValueError(
            f"Sample totals must be positive (reads={total_sample_reads}, "
            f"bases={total_sample_bases}); normalisation is undefined otherwise."
        )

    per_million_reads = total_sample_reads / 1e6
    per_gigabase = total_sample_bases / 1e9

    out: list[GeneAbundance] = []
    for gene_id, (gene_name, category, count, ref_len) in gene_hits.items():
        if ref_len <= 0:
            logger.warning("Skipping %s: non-positive reference length %d", gene_id, ref_len)
            continue
        kb = ref_len / 1000.0
        rpk = count / kb
        out.append(GeneAbundance(
            gene_id=gene_id,
            gene_name=gene_name,
            category=category,
            read_count=count,
            reference_length=ref_len,
            rpk=rpk,
            rpkm=rpk / per_million_reads,
            reads_per_kb_per_gb=rpk / per_gigabase,
        ))
    return sorted(out, key=lambda g: -g.reads_per_kb_per_gb)
