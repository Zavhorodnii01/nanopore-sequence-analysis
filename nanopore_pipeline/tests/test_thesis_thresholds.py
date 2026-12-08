"""The pipeline's default detection thresholds, as stated in the thesis (Table tab:params).

The thresholds decide which alignments become detections: identity of at least 70 %,
coverage of the reference gene of at least 60 % and an e-value of at most 1e-10, each
inclusive. ``test_hit_filtering.py`` tests the filter with thresholds passed in by the
test, so a changed default or a boundary that flips side for coverage or e-value would
not make it fail. These tests go through the defaults the search step uses
(``AlignmentWrapper.filter_hits`` and ``config.settings``) and put a hit exactly on each
boundary and just outside it.
"""

from __future__ import annotations

import pytest

from config import settings
from nanopore_pipeline.alignment import hit_filtering
from nanopore_pipeline.alignment.wrapper import AlignmentWrapper, BlastHitRow


def hit(pident: float = 99.0, covered: int = 1000, slen: int = 1000, evalue: float = 0.0) -> BlastHitRow:
    """One alignment covering ``covered`` bases of a reference gene of length ``slen``."""
    return BlastHitRow(qseqid="contig_1", sseqid="geneA", pident=pident, length=covered,
                       mismatch=0, gapopen=0, qstart=1, qend=covered, sstart=1, send=covered,
                       evalue=evalue, bitscore=1800.0, qlen=2_900_000, slen=slen)


def kept_by_default(h: BlastHitRow) -> bool:
    return AlignmentWrapper.filter_hits([h]) == [h]


class TestStatedValues:
    def test_settings_hold_the_values_reported_in_the_thesis(self):
        assert settings.BLAST_MIN_IDENTITY == 70.0
        assert settings.BLAST_MIN_GENE_COVERAGE == 60.0
        assert settings.BLAST_EVALUE == 1e-10


class TestDefaultIdentity:
    def test_hit_at_exactly_70_percent_is_kept(self):
        assert kept_by_default(hit(pident=70.0))

    def test_hit_just_below_70_percent_is_dropped(self):
        assert not kept_by_default(hit(pident=69.99))


class TestDefaultGeneCoverage:
    def test_hit_covering_exactly_60_percent_of_the_gene_is_kept(self):
        assert kept_by_default(hit(covered=600, slen=1000))

    def test_hit_covering_just_under_60_percent_is_dropped(self):
        assert not kept_by_default(hit(covered=599, slen=1000))

    def test_coverage_is_measured_on_the_reference_gene_not_the_query(self):
        # A whole gene inside a 2.9 Mb contig: 100 % of the gene, about 0.03 % of the query.
        assert kept_by_default(hit(covered=1000, slen=1000))


class TestDefaultEvalue:
    def test_hit_at_exactly_1e_10_is_kept(self):
        assert kept_by_default(hit(evalue=1e-10))

    def test_hit_just_above_1e_10_is_dropped(self):
        assert not kept_by_default(hit(evalue=1.1e-10))


class TestInclusiveBoundariesInTheFilterItself:
    """The same three boundaries on ``hit_filtering.filter_hits`` with explicit values."""

    @pytest.mark.parametrize("h", [hit(pident=70.0), hit(covered=600), hit(evalue=1e-10)],
                             ids=["identity", "coverage", "evalue"])
    def test_a_hit_exactly_on_a_boundary_passes(self, h):
        assert hit_filtering.filter_hits([h], 70.0, 60.0, 1e-10) == [h]
