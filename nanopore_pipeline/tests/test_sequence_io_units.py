"""Unit conventions for SequenceStats fields.

These exist because a migration from the older FASTA-only parser silently changed
`mean_gc_content` from percent to a fraction, which would have rendered 50 % GC as
"0.5%" in the UI without any error anywhere. The unit is part of the contract
(docs/API_CONTRACT.md shows 33.1) and is asserted here so it cannot drift again.
"""

from __future__ import annotations

import pytest

from nanopore_pipeline.utils.sequence_io import compute_stats


def _write(tmp_path, name: str, text: str):
    path = tmp_path / name
    path.write_text(text)
    return path


class TestGcUnit:
    def test_mean_gc_content_is_percent_not_fraction(self, tmp_path):
        # 10 G/C out of 20 bases -> 50 %, not 0.5.
        path = _write(tmp_path, "half.fasta", ">r1\nGCGCGCGCGCATATATATAT\n")
        assert compute_stats(path).mean_gc_content == pytest.approx(50.0)

    def test_all_gc_is_one_hundred(self, tmp_path):
        path = _write(tmp_path, "gc.fasta", ">r1\nGCGCGCGCGC\n")
        assert compute_stats(path).mean_gc_content == pytest.approx(100.0)

    def test_gc_is_base_weighted_not_mean_of_per_read_values(self, tmp_path):
        """A long AT read and a short GC read: the base-weighted answer is not 50 %.

        The older parser averaged per-read GC fractions, which over-weights short
        reads. 2 GC bases out of 22 is 9.09 %, whereas the unweighted mean of the two
        reads' values would be 50 %.
        """
        path = _write(tmp_path, "weighted.fasta", ">short\nGC\n>long\n" + "AT" * 10 + "\n")
        assert compute_stats(path).mean_gc_content == pytest.approx(100 * 2 / 22, abs=1e-6)


class TestMeanQualityUnit:
    def test_fasta_has_no_mean_quality(self, tmp_path):
        """FASTA carries no quality scores; None means 'not measured', not zero."""
        path = _write(tmp_path, "plain.fasta", ">r1\nACGT\n")
        assert compute_stats(path).mean_quality is None

    def test_fastq_mean_quality_is_phred(self, tmp_path):
        # 'I' is Phred 40 under the Sanger/Illumina-1.8 offset of 33.
        path = _write(tmp_path, "q.fastq", "@r1\nACGT\n+\nIIII\n")
        assert compute_stats(path).mean_quality == pytest.approx(40.0)

    def test_mean_quality_is_base_weighted(self, tmp_path):
        path = _write(tmp_path, "q2.fastq", "@a\nAC\n+\nII\n@b\nACGTACGTAC\n+\n!!!!!!!!!!\n")
        # (2*40 + 10*0) / 12
        assert compute_stats(path).mean_quality == pytest.approx(80 / 12, abs=1e-6)


# ── subsample_to_coverages ────────────────────────────────────────────────

def _make_reads(path, n=2000, length=1000, short=50):
    with open(path, "w", encoding="utf-8") as fh:
        for i in range(n):
            fh.write(f">r{i} desc\n{'ACGT' * (length // 4)}\n")
        for i in range(short):                       # reads below min_length
            fh.write(f">short{i}\n{'A' * 100}\n")


def test_subsample_hits_target_nested_and_reproducible(tmp_path):
    from nanopore_pipeline.utils.sequence_io import subsample_to_coverages, parse_sequences
    src = tmp_path / "reads.fasta"
    _make_reads(src)                                  # 2 Mb usable, genome 100 kb => 20x
    kw = dict(genome_size=100_000, coverages=[2, 5, 10], min_length=500)

    a = subsample_to_coverages(src, out_dir=tmp_path / "a", seed=7, **kw)
    b = subsample_to_coverages(src, out_dir=tmp_path / "b", seed=7, **kw)
    c = subsample_to_coverages(src, out_dir=tmp_path / "c", seed=8, **kw)

    for cov in (2, 5, 10):
        assert abs(a[cov]["actual_coverage"] - cov) <= 0.2 * cov          # near the target
    ids = {cov: {r.id for r in parse_sequences(a[cov]["path"])} for cov in (2, 5, 10)}
    assert ids[2] <= ids[5] <= ids[10]                                    # nested
    assert not any(i.startswith("short") for i in ids[10])                # min_length applied
    assert open(a[5]["path"]).read() == open(b[5]["path"]).read()         # same seed, same reads
    assert open(a[5]["path"]).read() != open(c[5]["path"]).read()         # other seed differs


def test_subsample_unreachable_coverage_is_none(tmp_path):
    from nanopore_pipeline.utils.sequence_io import subsample_to_coverages
    src = tmp_path / "reads.fasta"
    _make_reads(src)                                  # only 20x available
    res = subsample_to_coverages(src, 100_000, [5, 50], tmp_path / "o", min_length=500)
    assert res[5] is not None and res[50] is None
