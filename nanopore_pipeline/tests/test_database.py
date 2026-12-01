"""
Tests for database models and DatabaseManager.
"""

import tempfile
from pathlib import Path

import pytest

from nanopore_pipeline.models.database import (
    Base, Sample, VirulenceFactorEntry, AMREntry,
    init_db, get_session_factory,
)
from nanopore_pipeline.db.manager import DatabaseManager


@pytest.fixture
def db_url(tmp_path: Path) -> str:
    return f"sqlite:///{tmp_path / 'test.db'}"


@pytest.fixture
def db_manager(db_url: str) -> DatabaseManager:
    return DatabaseManager(db_url)


@pytest.fixture
def session_factory(db_url: str):
    init_db(db_url)
    return get_session_factory(db_url)


class TestDatabaseInit:
    def test_tables_created(self, db_url: str):
        engine = init_db(db_url)
        table_names = Base.metadata.tables.keys()
        assert "samples" in table_names
        assert "virulence_factors" in table_names
        assert "amr_entries" in table_names
        assert "alignment_hits" in table_names
        assert "classification_results" in table_names


class TestDatabaseManager:
    def test_register_sample(self, db_manager: DatabaseManager):
        sample = db_manager.register_sample(
            name="test_sample",
            file_path="/tmp/test.fastq",
            description="Test sample",
            total_reads=1000,
        )
        assert sample.id is not None
        assert sample.sample_name == "test_sample"

    def test_duplicate_sample_returns_existing(self, db_manager: DatabaseManager):
        s1 = db_manager.register_sample(name="dup", file_path="/tmp/a.fastq")
        s2 = db_manager.register_sample(name="dup", file_path="/tmp/a.fastq")
        assert s1.id == s2.id

    def test_first_registration_stores_all_values(self, db_manager: DatabaseManager):
        s = db_manager.register_sample(
            name="first", file_path="/tmp/f.fastq", description="d",
            total_reads=10, total_bases=1000, mean_read_length=100.0, n50=120,
            mean_gc_content=0.5, source_format="fastq", mean_quality=12.5,
            assembly_performed=True, assembly_path="/tmp/c.fa", assembly_contigs=3,
            assembly_n50=500, assembly_total_bases=900,
            assembly_mean_contig_length=300.0, assembly_status="success",
        )
        got = db_manager.get_sample("first")
        assert got.id == s.id
        assert (got.total_reads, got.total_bases, got.n50) == (10, 1000, 120)
        assert got.source_format == "fastq" and got.mean_quality == 12.5
        assert got.assembly_performed is True and got.assembly_contigs == 3
        assert got.assembly_status == "success"

    def test_first_registration_defaults(self, db_manager: DatabaseManager):
        db_manager.register_sample(name="bare", file_path="/tmp/b.fq")
        got = db_manager.get_sample("bare")
        assert (got.total_reads, got.total_bases, got.n50) == (0, 0, 0)
        assert got.mean_read_length == 0.0 and got.mean_gc_content == 0.0
        assert got.description == ""
        assert got.assembly_performed is False
        assert got.assembly_contigs == 0 and got.assembly_status == "skipped"

    def test_reregistration_updates_statistics_and_keeps_id(
            self, db_manager: DatabaseManager):
        first = db_manager.register_sample(
            name="rerun", file_path="/tmp/old.fastq", total_reads=10,
            total_bases=1000, mean_read_length=100.0, n50=120, mean_gc_content=0.4,
            source_format="fastq", mean_quality=10.0)
        second = db_manager.register_sample(
            name="rerun", file_path="/tmp/new.fasta", description="new run",
            total_reads=99, total_bases=5000, mean_read_length=50.5, n50=60,
            mean_gc_content=0.6, source_format="fasta", mean_quality=None)
        assert second.id == first.id
        got = db_manager.get_sample("rerun")
        assert got.id == first.id
        assert got.file_path == "/tmp/new.fasta"
        assert got.description == "new run"
        assert (got.total_reads, got.total_bases, got.n50) == (99, 5000, 60)
        assert got.mean_read_length == 50.5 and got.mean_gc_content == 0.6
        assert got.source_format == "fasta"
        assert got.mean_quality is None
        assert len(db_manager.list_samples()) == 1

    def test_reregistration_without_assembly_clears_old_assembly(
            self, db_manager: DatabaseManager):
        db_manager.register_sample(
            name="asm", file_path="/tmp/a.fq", total_reads=5,
            assembly_performed=True, assembly_path="/tmp/c.fa", assembly_contigs=7,
            assembly_n50=900, assembly_total_bases=4000,
            assembly_mean_contig_length=571.4, assembly_status="success")
        db_manager.register_sample(
            name="asm", file_path="/tmp/a.fq", total_reads=5,
            assembly_performed=False, assembly_contigs=0, assembly_status="skipped")
        got = db_manager.get_sample("asm")
        assert got.assembly_performed is False
        assert got.assembly_path is None
        assert got.assembly_contigs == 0
        assert got.assembly_n50 is None
        assert got.assembly_total_bases is None
        assert got.assembly_mean_contig_length is None
        assert got.assembly_status == "skipped"

    def test_reregistration_without_values_keeps_stored_statistics(
            self, db_manager: DatabaseManager):
        """Upload-style call (file_path/description only) must not wipe statistics."""
        db_manager.register_sample(
            name="keep", file_path="/tmp/k.fq", total_reads=42, total_bases=4200,
            mean_read_length=100.0, n50=100, mean_gc_content=0.45,
            source_format="fastq", mean_quality=15.0, description="orig",
            assembly_performed=True, assembly_contigs=2, assembly_status="success")
        db_manager.register_sample(name="keep", file_path="/tmp/k2.fq")
        got = db_manager.get_sample("keep")
        assert got.file_path == "/tmp/k2.fq"
        assert got.description == "orig"
        assert (got.total_reads, got.total_bases, got.n50) == (42, 4200, 100)
        assert got.mean_read_length == 100.0 and got.mean_gc_content == 0.45
        assert got.source_format == "fastq" and got.mean_quality == 15.0
        assert got.assembly_performed is True and got.assembly_contigs == 2
        assert got.assembly_status == "success"

    def test_get_sample(self, db_manager: DatabaseManager):
        db_manager.register_sample(name="lookup_test", file_path="/tmp/x.fq")
        found = db_manager.get_sample("lookup_test")
        assert found is not None
        assert found.sample_name == "lookup_test"

    def test_get_sample_missing(self, db_manager: DatabaseManager):
        assert db_manager.get_sample("nonexistent") is None

    def test_list_samples(self, db_manager: DatabaseManager):
        db_manager.register_sample(name="s1", file_path="/tmp/1.fq")
        db_manager.register_sample(name="s2", file_path="/tmp/2.fq")
        samples = db_manager.list_samples()
        assert len(samples) == 2


class TestVFDBLoading:
    def test_load_vfdb_from_file(self, db_manager: DatabaseManager, tmp_path: Path):
        fasta = tmp_path / "vfdb_test.nucleotide_fasta_protein_homolog_model.fasta"
        fasta.write_text(
            ">VFG000001 (fimA) fimbrial adhesin [Escherichia coli]\n"
            "ATCGATCGATCGATCGATCG\n"
            ">VFG000002 (hlyA) alpha-hemolysin exotoxin [E. coli]\n"
            "GCTAGCTAGCTAGCTAGCTA\n"
        )
        count = db_manager.load_vfdb(fasta)
        assert count == 2

    def test_categorisation_adherence(self, db_manager: DatabaseManager, tmp_path: Path):
        fasta = tmp_path / "vfdb_adh.nucleotide_fasta_protein_homolog_model.fasta"
        fasta.write_text(
            ">VFG_ADH (fimA) fimbrial adhesin [E. coli]\n"
            "ATCGATCG\n"
        )
        db_manager.load_vfdb(fasta)
        session = db_manager._session()
        entry = session.query(VirulenceFactorEntry).filter_by(vfdb_id="VFG_ADH").first()
        assert entry.category == "Adherence"
        session.close()

    def test_categorisation_exotoxin(self, db_manager: DatabaseManager, tmp_path: Path):
        fasta = tmp_path / "vfdb_tox.nucleotide_fasta_protein_homolog_model.fasta"
        fasta.write_text(
            ">VFG_TOX (stx) shiga toxin [E. coli]\n"
            "GCTAGCTA\n"
        )
        db_manager.load_vfdb(fasta)
        session = db_manager._session()
        entry = session.query(VirulenceFactorEntry).filter_by(vfdb_id="VFG_TOX").first()
        assert entry.category == "Exotoxin"
        session.close()

    def test_no_duplicates_on_reload(self, db_manager: DatabaseManager, tmp_path: Path):
        fasta = tmp_path / "vfdb_dup.nucleotide_fasta_protein_homolog_model.fasta"
        fasta.write_text(">VFG_DUP (gene) product [Org]\nATCG\n")
        db_manager.load_vfdb(fasta)
        db_manager.load_vfdb(fasta)
        session = db_manager._session()
        count = session.query(VirulenceFactorEntry).filter_by(vfdb_id="VFG_DUP").count()
        assert count == 1
        session.close()
