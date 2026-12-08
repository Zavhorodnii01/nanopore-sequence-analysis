"""Read statistics of step 1 (``compute_n50`` and ``compute_stats``) on inputs with known answers.

N50 is the length L such that reads of length at least L hold at least half of all bases
(Miller, Koren & Sutton 2010). The examples are asymmetric, so N50 counted from the short
end gives a different number. GC content is a percentage of G+C among A, C, G and T.
"""

from __future__ import annotations

import pytest

from nanopore_pipeline.utils.sequence_io import SequenceFormat, compute_n50, compute_stats


class TestN50:
    @pytest.mark.parametrize("lengths, expected", [
        ([2, 3, 4, 5, 6, 7, 8, 9, 10], 8),        # 54 bases; 10 + 9 + 8 = 27 reaches half
        ([100, 200, 300, 400, 1000], 1000),        # one long read holds exactly half
        ([1000, 100, 400, 300, 200], 1000),        # input order does not matter
        ([500, 500, 500, 500], 500),
        ([7], 7),
    ])
    def test_known_values(self, lengths, expected):
        assert compute_n50(lengths) == expected

    def test_no_reads_gives_zero(self):
        assert compute_n50([]) == 0


class TestComputeStats:
    def test_fasta_summary(self, tmp_path):
        path = tmp_path / "reads.fasta"
        path.write_text(">r1\nGGGGCCCCAA\n>r2\nAAAATTTT\n>r3\n" + "G" * 20 + "AT" * 10 + "\n")
        s = compute_stats(path)
        assert s.detected_format is SequenceFormat.FASTA
        assert (s.total_records, s.total_bases) == (3, 58)
        assert (s.min_length, s.median_length, s.max_length) == (8, 10, 40)
        assert s.mean_length == pytest.approx(58 / 3)
        assert s.n50 == 40
        # G+C = 8 + 0 + 20 = 28 of 58 bases
        assert s.mean_gc_content == pytest.approx(100 * 28 / 58)

    def test_fastq_summary_counts_bases_not_quality_characters(self, tmp_path):
        path = tmp_path / "reads.fastq"
        path.write_text("@r1\nACGTACGTAC\n+\n" + "I" * 10 + "\n@r2\nGGGG\n+\n" + "#" * 4 + "\n")
        s = compute_stats(path)
        assert s.detected_format is SequenceFormat.FASTQ
        assert (s.total_records, s.total_bases, s.n50) == (2, 14, 10)
        # G+C = 5 + 4 = 9 of 14 bases
        assert s.mean_gc_content == pytest.approx(100 * 9 / 14)
