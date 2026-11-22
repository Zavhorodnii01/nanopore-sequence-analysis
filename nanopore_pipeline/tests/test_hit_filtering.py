"""Tests for `nanopore_pipeline.alignment.hit_filtering`.

This module decides which alignments become detections, so an error here changes what
the pipeline reports as present. It had no tests. These cover the decisions that are easy
to get wrong and whose failure would be silent: which coverage denominator is used,
rejection of hits whose coverage cannot be evaluated, reverse-strand coordinates, and the
difference between collapsing competing annotations of one locus and discarding genuinely
distinct genes.

Coordinates follow BLAST tabular convention: 1-based and inclusive, with sstart > send on
a reverse-strand alignment.
"""

from __future__ import annotations

from dataclasses import dataclass

import pytest

from nanopore_pipeline.alignment.hit_filtering import (
    best_hit_per_gene, compute_abundance, deduplicate_by_locus, filter_hits,
    query_coverage, subject_coverage,
)


@dataclass
class Hit:
    """A tabular alignment row with defaults, so each test sets only what it means."""
    qseqid: str = "contig_1"
    sseqid: str = "geneA"
    pident: float = 99.0
    length: int = 1000
    qstart: int = 1
    qend: int = 1000
    sstart: int = 1
    send: int = 1000
    evalue: float = 0.0
    bitscore: float = 1800.0
    qlen: int = 2_900_000
    slen: int = 1000


class TestSubjectCoverage:
    def test_full_length_alignment_is_100_percent(self):
        assert subject_coverage(Hit(sstart=1, send=1000, slen=1000)) == 100.0

    def test_partial_alignment_is_the_covered_fraction(self):
        # A 500 bp span of a 1000 bp gene is 50% of the gene.
        assert subject_coverage(Hit(sstart=1, send=500, slen=1000)) == pytest.approx(50.0)

    def test_reverse_strand_span_is_measured_by_magnitude(self):
        """sstart > send is a minus-strand hit, not a negative-length one."""
        forward = subject_coverage(Hit(sstart=1, send=500, slen=1000))
        reverse = subject_coverage(Hit(sstart=500, send=1, slen=1000))
        assert reverse == forward

    def test_span_uses_coordinates_not_alignment_length(self):
        """A gapped alignment must not be credited with more coverage than it spans."""
        # length=900 (with gaps) but the subject span is only 100 bp of a 1000 bp gene.
        assert subject_coverage(Hit(sstart=1, send=100, slen=1000, length=900)) \
            == pytest.approx(10.0)

    def test_coverage_is_capped_at_100_percent(self):
        """Coordinates inconsistent with slen must not yield >100%."""
        assert subject_coverage(Hit(sstart=1, send=2000, slen=1000)) == 100.0

    def test_unknown_subject_length_returns_none_not_zero(self):
        """None means 'cannot be evaluated'; 0.0 would mean 'evaluated as no coverage'."""
        assert subject_coverage(Hit(slen=0)) is None

    def test_single_base_alignment_counts_as_one_base(self):
        # Inclusive coordinates: sstart == send spans 1 base, not 0.
        assert subject_coverage(Hit(sstart=7, send=7, slen=100)) == pytest.approx(1.0)


class TestQueryCoverage:
    def test_low_query_coverage_is_expected_for_a_genome_query(self):
        """A 1 kb gene on a 2.9 Mb contig covers ~0.03% of the query.

        This is why query coverage must never gate detection — documented on the
        function and asserted here so a future change has to confront the number.
        """
        assert query_coverage(Hit(qstart=1, qend=1000, qlen=2_900_000)) < 0.1

    def test_unknown_query_length_returns_none(self):
        assert query_coverage(Hit(qlen=0)) is None


class TestFilterHits:
    def test_keeps_a_hit_that_passes_every_threshold(self):
        kept = filter_hits([Hit(pident=99.0)], min_identity=90.0,
                           min_subject_coverage=80.0)
        assert len(kept) == 1

    def test_drops_below_identity_threshold(self):
        kept = filter_hits([Hit(pident=85.0)], min_identity=90.0,
                           min_subject_coverage=80.0)
        assert kept == []

    def test_threshold_is_inclusive_at_the_boundary(self):
        """A hit exactly at the threshold passes; '<' not '<='."""
        kept = filter_hits([Hit(pident=90.0)], min_identity=90.0,
                           min_subject_coverage=80.0)
        assert len(kept) == 1

    def test_drops_below_gene_coverage_threshold(self):
        # 300 bp of a 1000 bp gene = 30% coverage: a fragment, not a gene call.
        kept = filter_hits([Hit(sstart=1, send=300, slen=1000)],
                           min_identity=90.0, min_subject_coverage=80.0)
        assert kept == []

    def test_rejects_hits_whose_coverage_cannot_be_evaluated(self):
        """slen == 0 means the coverage requirement was never met, so the hit goes.

        Passing it through would let an unverifiable hit become a detection.
        """
        kept = filter_hits([Hit(slen=0)], min_identity=90.0, min_subject_coverage=80.0)
        assert kept == []

    def test_evalue_filter_applies_only_when_requested(self):
        weak = Hit(evalue=1e-3)
        assert filter_hits([weak], 90.0, 80.0) != []
        assert filter_hits([weak], 90.0, 80.0, max_evalue=1e-10) == []

    def test_empty_input_yields_empty_output(self):
        assert filter_hits([], 90.0, 80.0) == []


class TestDeduplicateByLocus:
    def test_competing_annotations_of_one_locus_collapse_to_the_best(self):
        """The supervisor's case: one gene matching several database entries."""
        hits = [
            Hit(sseqid="variant_a", qstart=1, qend=1000, bitscore=1800.0),
            Hit(sseqid="variant_b", qstart=1, qend=1000, bitscore=1500.0),
            Hit(sseqid="variant_c", qstart=10, qend=990, bitscore=1400.0),
        ]
        kept = deduplicate_by_locus(hits)
        assert [h.sseqid for h in kept] == ["variant_a"]

    def test_disjoint_loci_on_one_contig_are_all_retained(self):
        """The F-series regression: a 2.9 Mb contig carries many genes.

        Keeping one hit per query sequence would report at most one gene per contig.
        """
        hits = [
            Hit(sseqid="geneA", qstart=1, qend=1000, bitscore=1800.0),
            Hit(sseqid="geneB", qstart=5000, qend=6000, bitscore=1700.0),
            Hit(sseqid="geneC", qstart=9000, qend=10_000, bitscore=1600.0),
        ]
        kept = deduplicate_by_locus(hits)
        assert {h.sseqid for h in kept} == {"geneA", "geneB", "geneC"}

    def test_adjacent_non_overlapping_genes_both_survive(self):
        """mecA and mecR1 are adjacent in the SCCmec cassette.

        Both are present in the real MRSA run's stored hits; this pins that behaviour.
        """
        hits = [
            Hit(sseqid="mecA", qstart=1, qend=2007, bitscore=3700.0),
            Hit(sseqid="mecR1", qstart=2100, qend=3861, bitscore=3000.0),
        ]
        assert {h.sseqid for h in deduplicate_by_locus(hits)} == {"mecA", "mecR1"}

    def test_reverse_strand_locus_is_not_mistaken_for_an_overlap(self):
        """qstart > qend on a minus-strand alignment must be normalised first.

        Comparing raw coordinates would treat the interval as inverted and could
        misjudge the overlap.
        """
        hits = [
            Hit(sseqid="geneA", qstart=1, qend=1000, bitscore=1800.0),
            Hit(sseqid="geneB", qstart=3000, qend=2001, bitscore=1700.0),
        ]
        assert len(deduplicate_by_locus(hits)) == 2

    def test_overlap_below_the_fraction_keeps_both(self):
        # 100 bp shared between two 1000 bp alignments = 10% of the shorter.
        hits = [
            Hit(sseqid="geneA", qstart=1, qend=1000, bitscore=1800.0),
            Hit(sseqid="geneB", qstart=901, qend=1900, bitscore=1700.0),
        ]
        assert len(deduplicate_by_locus(hits, overlap_fraction=0.5)) == 2

    def test_overlap_is_reciprocal_against_the_shorter_alignment(self):
        """A short alignment fully inside a long one is 100% covered by it.

        Using the longer alignment as denominator would keep the contained fragment.
        """
        hits = [
            Hit(sseqid="long", qstart=1, qend=5000, bitscore=9000.0),
            Hit(sseqid="short", qstart=2000, qend=2100, bitscore=200.0),
        ]
        assert [h.sseqid for h in deduplicate_by_locus(hits)] == ["long"]

    def test_different_query_sequences_never_compete(self):
        """Same coordinates on different reads are different loci."""
        hits = [
            Hit(qseqid="read_1", sseqid="geneA", qstart=1, qend=1000, bitscore=1800.0),
            Hit(qseqid="read_2", sseqid="geneA", qstart=1, qend=1000, bitscore=1700.0),
        ]
        assert len(deduplicate_by_locus(hits)) == 2

    def test_output_is_ordered_by_query_then_position(self):
        hits = [
            Hit(qseqid="c2", qstart=100, qend=200, bitscore=300.0),
            Hit(qseqid="c1", qstart=900, qend=1000, bitscore=400.0),
            Hit(qseqid="c1", qstart=100, qend=200, bitscore=500.0),
        ]
        kept = deduplicate_by_locus(hits)
        assert [(h.qseqid, min(h.qstart, h.qend)) for h in kept] == [
            ("c1", 100), ("c1", 900), ("c2", 100),
        ]

    def test_ties_are_broken_by_evalue_so_output_is_deterministic(self):
        hits = [
            Hit(sseqid="worse", qstart=1, qend=1000, bitscore=1800.0, evalue=1e-5),
            Hit(sseqid="better", qstart=1, qend=1000, bitscore=1800.0, evalue=0.0),
        ]
        assert [h.sseqid for h in deduplicate_by_locus(hits)] == ["better"]


class TestBestHitPerGene:
    def test_keeps_one_alignment_per_reference_gene(self):
        hits = [
            Hit(sseqid="geneA", qstart=1, qend=1000, bitscore=1000.0),
            Hit(sseqid="geneA", qstart=5000, qend=6000, bitscore=1800.0),
            Hit(sseqid="geneB", qstart=9000, qend=10_000, bitscore=900.0),
        ]
        kept = best_hit_per_gene(hits)
        assert [(h.sseqid, h.bitscore) for h in kept] == [
            ("geneA", 1800.0), ("geneB", 900.0),
        ]

    def test_collapses_copies_that_locus_dedup_deliberately_keeps(self):
        """The two functions answer different questions, so they must differ here.

        Two copies at disjoint loci: presence/absence reports one gene, copy-number
        reporting keeps both.
        """
        hits = [
            Hit(sseqid="geneA", qstart=1, qend=1000, bitscore=1800.0),
            Hit(sseqid="geneA", qstart=50_000, qend=51_000, bitscore=1750.0),
        ]
        assert len(best_hit_per_gene(hits)) == 1
        assert len(deduplicate_by_locus(hits)) == 2

    def test_empty_input_yields_empty_output(self):
        assert best_hit_per_gene([]) == []


class TestComputeAbundance:
    """`gene_hits` is {gene_id: (gene_name, category, read_count, reference_length_bp)}."""

    @staticmethod
    def _hits(**genes):
        return genes

    def test_raises_when_depth_totals_are_not_positive(self):
        """Normalisation is undefined without depth, so this must not return 0.0.

        Returning zero would present "not measurable" as "measured, none present".
        """
        with pytest.raises(ValueError, match="normalisation is undefined"):
            compute_abundance({"g1": ("geneA", "Exotoxin", 10, 1000)},
                              total_sample_bases=0, total_sample_reads=0)

    def test_skips_references_of_non_positive_length(self):
        """rpk divides by gene length, so a zero-length reference cannot be normalised."""
        result = compute_abundance({"g1": ("geneA", "Exotoxin", 10, 0)},
                                   total_sample_bases=10_000_000,
                                   total_sample_reads=1000)
        assert result == []

    def test_longer_gene_gets_lower_rpk_at_equal_read_count(self):
        """Length normalisation is the point of rpk: a longer gene captures more reads."""
        result = compute_abundance(
            {"short": ("s", "Exotoxin", 10, 500),
             "long": ("l", "Exotoxin", 10, 5000)},
            total_sample_bases=10_000_000, total_sample_reads=1000,
        )
        by_id = {g.gene_id: g for g in result}
        assert by_id["short"].rpk == pytest.approx(10 / 0.5)
        assert by_id["long"].rpk == pytest.approx(10 / 5.0)
        assert by_id["short"].rpk > by_id["long"].rpk

    def test_rpk_rpkm_and_per_gb_use_the_documented_denominators(self):
        """Pinned arithmetic: 10 reads on a 1 kb gene, 1e6 reads, 1e9 bases."""
        result = compute_abundance(
            {"g1": ("geneA", "Exotoxin", 10, 1000)},
            total_sample_bases=1_000_000_000, total_sample_reads=1_000_000,
        )
        gene = result[0]
        assert gene.rpk == pytest.approx(10.0)          # 10 reads / 1 kb
        assert gene.rpkm == pytest.approx(10.0)         # / 1.0 million reads
        assert gene.reads_per_kb_per_gb == pytest.approx(10.0)  # / 1.0 Gb

    def test_normalisation_is_sample_wide_so_categories_stay_comparable(self):
        """The bug this replaced rescaled within each category, so all categories
        summed to the same total and none could be compared."""
        result = compute_abundance(
            {"a": ("geneA", "Exotoxin", 100, 1000),
             "b": ("geneB", "Adherence", 10, 1000)},
            total_sample_bases=1_000_000_000, total_sample_reads=1_000_000,
        )
        by_cat = {g.category: g.reads_per_kb_per_gb for g in result}
        assert by_cat["Exotoxin"] == pytest.approx(10 * by_cat["Adherence"])

    def test_results_are_sorted_by_the_preferred_statistic(self):
        result = compute_abundance(
            {"lo": ("lo", "Exotoxin", 1, 1000), "hi": ("hi", "Exotoxin", 99, 1000)},
            total_sample_bases=1_000_000_000, total_sample_reads=1_000_000,
        )
        assert [g.gene_id for g in result] == ["hi", "lo"]

    def test_empty_input_yields_empty_output(self):
        assert compute_abundance({}, total_sample_bases=10_000_000,
                                 total_sample_reads=1000) == []
