"""FASTQ input reaches the sequence search as FASTA.

blastn reads FASTA only. Two evaluation inputs (T2, T3) were FASTQ files with ``.fasta``
names. When raw reads were searched without assembly, the FASTQ file was handed to
``blastn -query`` unchanged, and BLAST read every quality line that begins with '>' as a
sequence header: the search ran on fragments of reads and quality strings. Read
statistics and assembly already parsed FASTQ by content, so no earlier test sent FASTQ
through the search.

These tests send FASTQ, gzip FASTQ and gzip FASTA through the search path and inspect
the file that BLAST receives: it must be FASTA, hold every read once under its own id,
and plain FASTA must be passed through untouched.
"""

from __future__ import annotations

import gzip
from pathlib import Path

import pytest

import run_gene_recovery
from nanopore_pipeline.alignment.wrapper import AlignmentWrapper
from nanopore_pipeline.db.session import Database
from nanopore_pipeline.pipeline.config import PipelineConfig, Stage
from nanopore_pipeline.pipeline_runner import PipelineRunner
from nanopore_pipeline.utils.sequence_io import (
    SequenceFormat,
    detect_format,
    fasta_for_search,
    needs_fasta_conversion,
    parse_sequences,
)

# (id, sequence, quality). The first quality line starts with '>' (Phred 29), which BLAST
# took for a FASTA header; the second starts with '@', the FASTQ header character.
READS = [
    ("read_1", "ACGTACGTACGGT", ">>>>>>>>>>>>>"),
    ("read_2", "TTGCAAGGCTAAC", "@@@@>>>>##+++"),
    ("read_3", "GGGCCCAAATTTG", "+5>?@ABCDEFGH"),
]


def _fastq_text() -> str:
    return "".join(f"@{rid} sampled\n{seq}\n+\n{qual}\n" for rid, seq, qual in READS)


def _fasta_text() -> str:
    return "".join(f">{rid} sampled\n{seq}\n" for rid, seq, _ in READS)


def _write(path: Path, text: str, compressed: bool = False) -> Path:
    if compressed:
        with gzip.open(path, "wt") as fh:
            fh.write(text)
    else:
        path.write_text(text)
    return path


@pytest.fixture
def fastq_named_fasta(tmp_path) -> Path:
    """FASTQ content under a .fasta name, like the shipped T2 and T3 files."""
    return _write(tmp_path / "reads.fasta", _fastq_text())


def _capture_queries(aligner: AlignmentWrapper, monkeypatch, tmp_path) -> list[dict]:
    """Replace blastn by a recorder of the query file it would have read."""
    seen: list[dict] = []

    def fake_blastn(query_path, db_path, **_kwargs):
        query_path = Path(query_path)
        seen.append({
            "path": query_path,
            "text": query_path.read_text(),
            "format": detect_format(query_path),
            "records": [(r.id, r.sequence) for r in parse_sequences(query_path)],
        })
        out = tmp_path / f"hits_{len(seen)}.blast6"
        out.write_text("")
        return out

    monkeypatch.setattr(aligner, "ensure_blast_db", lambda _db: None)
    monkeypatch.setattr(aligner, "run_blastn", fake_blastn)
    return seen


def _assert_query_is_the_reads_as_fasta(query: dict) -> None:
    assert query["format"] is SequenceFormat.FASTA
    headers = [line for line in query["text"].splitlines() if line.startswith(">")]
    assert headers == [f">{rid} sampled" for rid, _, _ in READS]   # no quality line became a header
    assert not any(line.startswith(("@", "+")) for line in query["text"].splitlines())
    assert query["records"] == [(rid, seq) for rid, seq, _ in READS]


class TestDetection:
    def test_fastq_is_detected_by_content_not_by_name(self, fastq_named_fasta):
        assert needs_fasta_conversion(fastq_named_fasta)

    def test_plain_fasta_needs_no_conversion(self, tmp_path):
        assert not needs_fasta_conversion(_write(tmp_path / "reads.fastq", _fasta_text()))

    @pytest.mark.parametrize("text", [_fastq_text(), _fasta_text()], ids=["fastq", "fasta"])
    def test_gzip_always_needs_conversion(self, tmp_path, text):
        assert needs_fasta_conversion(_write(tmp_path / "reads.gz", text, compressed=True))


class TestFastaForSearch:
    def test_plain_fasta_is_passed_through_unchanged(self, tmp_path):
        fasta = _write(tmp_path / "contigs.fasta", _fasta_text())
        with fasta_for_search(fasta) as query:
            assert query == fasta

    def test_fastq_copy_keeps_every_read_and_is_removed_afterwards(self, fastq_named_fasta):
        with fasta_for_search(fastq_named_fasta) as query:
            assert query != fastq_named_fasta
            assert detect_format(query) is SequenceFormat.FASTA
            assert [(r.id, r.sequence) for r in parse_sequences(query)] == [
                (rid, seq) for rid, seq, _ in READS]
        assert not query.exists() and fastq_named_fasta.exists()


class TestAlignmentReceivesFasta:
    """AlignmentWrapper.align_sample is the single path to blastn for every caller."""

    @pytest.fixture
    def aligner(self, tmp_path) -> AlignmentWrapper:
        return AlignmentWrapper(Database(f"sqlite:///{tmp_path / 'align.db'}"))

    @pytest.mark.parametrize("name,text,compressed", [
        ("reads.fasta", _fastq_text(), False),     # FASTQ named .fasta (T2, T3)
        ("reads.fastq.gz", _fastq_text(), True),   # gzip FASTQ
        ("reads.fasta.gz", _fasta_text(), True),   # gzip FASTA
    ], ids=["fastq-named-fasta", "gzip-fastq", "gzip-fasta"])
    def test_blastn_query_is_fasta(self, aligner, monkeypatch, tmp_path, name, text, compressed):
        reads = _write(tmp_path / name, text, compressed)
        seen = _capture_queries(aligner, monkeypatch, tmp_path)
        aligner.align_sample(sample_path=reads, blast_db_path=tmp_path / "vfdb.blastdb",
                             sample_id=1, hit_type="VF")
        assert len(seen) == 1
        _assert_query_is_the_reads_as_fasta(seen[0])
        assert seen[0]["path"] != reads and not seen[0]["path"].exists()

    def test_plain_fasta_query_is_the_input_file_itself(self, aligner, monkeypatch, tmp_path):
        reads = _write(tmp_path / "reads.fasta", _fasta_text())
        seen = _capture_queries(aligner, monkeypatch, tmp_path)
        aligner.align_sample(sample_path=reads, blast_db_path=tmp_path / "vfdb.blastdb",
                             sample_id=1, hit_type="VF")
        assert seen[0]["path"] == reads and reads.read_text() == _fasta_text()


class TestPipelineSearchesFastqAsFasta:
    """The command-line path: PipelineRunner without assembly, as run_gene_recovery.py runs it."""

    @pytest.fixture
    def runner(self, tmp_path, monkeypatch) -> tuple[PipelineRunner, list[dict]]:
        runner = PipelineRunner(f"sqlite:///{tmp_path / 'runner.db'}")
        return runner, _capture_queries(runner.aligner, monkeypatch, tmp_path)

    def test_both_searches_receive_fasta(self, runner, fastq_named_fasta):
        runner, seen = runner
        runner.run(PipelineConfig(sample_name="fastq_reads", fasta_path=fastq_named_fasta,
                                  assembler="none", stop_after=Stage.ALIGNMENT))
        assert len(seen) == 2                     # VFDB and CARD
        for query in seen:
            _assert_query_is_the_reads_as_fasta(query)

    def test_gene_recovery_script_uses_the_same_path(self, runner, fastq_named_fasta):
        runner, seen = runner
        run_gene_recovery.detected_genes(runner, "gene_recovery_reads", fastq_named_fasta, 11)
        assert len(seen) == 2
        for query in seen:
            _assert_query_is_the_reads_as_fasta(query)
