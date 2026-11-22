"""
Tests for the Alignment Wrapper (parsing and filtering only -- no external tools).
"""

import tempfile
from pathlib import Path

import pytest

from nanopore_pipeline.alignment.wrapper import AlignmentWrapper, BlastHitRow


@pytest.fixture
def blast6_file(tmp_path: Path) -> Path:
    """BLAST tabular output (outfmt 6 with qlen/slen)."""
    rows = [
        "read1\tVF001\t95.0\t100\t5\t0\t1\t100\t1\t100\t1e-50\t200\t150\t120",
        "read2\tVF002\t60.0\t30\t12\t0\t1\t30\t1\t30\t1e-5\t50\t100\t80",
        "read3\tVF003\t85.0\t80\t12\t0\t1\t80\t1\t80\t1e-30\t150\t90\t100",
    ]
    out = tmp_path / "test.blast6"
    out.write_text("\n".join(rows) + "\n")
    return out


class TestParseBlast6:
    def test_parse_count(self, blast6_file: Path):
        wrapper = AlignmentWrapper.__new__(AlignmentWrapper)
        hits = wrapper.parse_blast6(blast6_file)
        assert len(hits) == 3

    def test_parse_fields(self, blast6_file: Path):
        wrapper = AlignmentWrapper.__new__(AlignmentWrapper)
        hits = wrapper.parse_blast6(blast6_file)
        h = hits[0]
        assert h.qseqid == "read1"
        assert h.sseqid == "VF001"
        assert h.pident == pytest.approx(95.0)
        assert h.length == 100
        assert h.evalue == pytest.approx(1e-50)
        assert h.qlen == 150
        assert h.slen == 120


class TestFilterHits:
    def test_identity_filter(self, blast6_file: Path):
        wrapper = AlignmentWrapper.__new__(AlignmentWrapper)
        hits = wrapper.parse_blast6(blast6_file)
        filtered = wrapper.filter_hits(hits, min_identity=70.0, min_coverage=0)
        # read1 (95%) and read3 (85%) pass; read2 (60%) fails
        assert len(filtered) == 2

    def test_coverage_filter(self, blast6_file: Path):
        wrapper = AlignmentWrapper.__new__(AlignmentWrapper)
        hits = wrapper.parse_blast6(blast6_file)
        filtered = wrapper.filter_hits(hits, min_identity=0, min_coverage=60)
        # read1: 100/150=66.7% pass; read2: 30/100=30% fail; read3: 80/90=88.9% pass
        assert len(filtered) == 2
        ids = {h.qseqid for h in filtered}
        assert "read1" in ids
        assert "read3" in ids

    def test_combined_filter(self, blast6_file: Path):
        wrapper = AlignmentWrapper.__new__(AlignmentWrapper)
        hits = wrapper.parse_blast6(blast6_file)
        filtered = wrapper.filter_hits(hits, min_identity=90.0, min_coverage=60)
        # Only read1 passes both
        assert len(filtered) == 1
        assert filtered[0].qseqid == "read1"

    def test_empty_input(self):
        wrapper = AlignmentWrapper.__new__(AlignmentWrapper)
        filtered = wrapper.filter_hits([], min_identity=70, min_coverage=50)
        assert filtered == []

class TestStoreHitsIsIdempotent:
    """F31: re-running alignment for a sample must not append a second copy.

    The shipped database had exactly three identical copies of every hit row for
    five benchmark samples (test1/test3: 915 rows for 305 distinct hits; test4:
    330 for 110), because ``store_hits`` appended without clearing prior rows
    for the sample. Every hit count derived from that table was inflated 3x.
    """

    @staticmethod
    def _rows() -> list[BlastHitRow]:
        return [
            BlastHitRow("read1", "VF001", 95.0, 100, 5, 0, 1, 100, 1, 100, 1e-50, 200.0, 150, 120),
            BlastHitRow("read2", "VF002", 88.0, 90, 8, 0, 1, 90, 1, 90, 1e-30, 150.0, 120, 100),
        ]

    @pytest.fixture
    def wrapper_and_sample(self, tmp_path: Path):
        from nanopore_pipeline.models.database import Sample, init_db, get_session_factory
        url = f"sqlite:///{tmp_path / 'hits.db'}"
        init_db(url)
        factory = get_session_factory(url)
        with factory() as session:
            sample = Sample(sample_name="idem_check")
            session.add(sample)
            session.commit()
            sample_id = sample.id
        return AlignmentWrapper(url), sample_id, factory

    def test_second_run_replaces_rather_than_appends(self, wrapper_and_sample):
        from nanopore_pipeline.models.database import AlignmentHit
        wrapper, sample_id, factory = wrapper_and_sample
        wrapper.store_hits(self._rows(), sample_id, "VF")
        wrapper.store_hits(self._rows(), sample_id, "VF")
        with factory() as session:
            n = session.query(AlignmentHit).filter_by(sample_id=sample_id).count()
        assert n == 2, f"re-running alignment duplicated hits: {n} rows for 2 hits"

    def test_replace_is_scoped_to_the_hit_type(self, wrapper_and_sample):
        """Storing AMR hits must not delete the sample's VF hits."""
        from nanopore_pipeline.models.database import AlignmentHit
        wrapper, sample_id, factory = wrapper_and_sample
        wrapper.store_hits(self._rows(), sample_id, "VF")
        wrapper.store_hits(self._rows(), sample_id, "AMR")
        with factory() as session:
            vf = session.query(AlignmentHit).filter_by(sample_id=sample_id, hit_type="VF").count()
            amr = session.query(AlignmentHit).filter_by(sample_id=sample_id, hit_type="AMR").count()
        assert (vf, amr) == (2, 2)

    def test_replace_false_appends(self, wrapper_and_sample):
        """The append path stays available for deliberate chunked writes."""
        from nanopore_pipeline.models.database import AlignmentHit
        wrapper, sample_id, factory = wrapper_and_sample
        wrapper.store_hits(self._rows(), sample_id, "VF")
        wrapper.store_hits(self._rows(), sample_id, "VF", replace=False)
        with factory() as session:
            n = session.query(AlignmentHit).filter_by(sample_id=sample_id).count()
        assert n == 4
