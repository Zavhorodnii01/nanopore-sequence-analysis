"""
Unit and integration tests for the assembly module (Flye wrapper).
"""

from pathlib import Path
from unittest.mock import Mock, patch, MagicMock
import tempfile
import shutil
import pytest

from nanopore_pipeline.assembly.flye_wrapper import FlyeAssembler, AssemblyResult
from nanopore_pipeline.assembly.unicycler_wrapper import UnicyclerAssembler
from config import settings
from nanopore_pipeline.utils.fasta_parser import SequenceRecord


class TestFlyeAssembler:
    """Unit tests for FlyeAssembler class."""

    def test_init_default_params(self):
        """Test assembler initialization with default parameters."""
        assembler = FlyeAssembler()
        assert assembler.genome_size == "5m"
        assert assembler.min_overlap == 1000
        assert assembler.iterations == 1
        assert assembler.threads >= 1
        assert assembler.meta_mode is True
        assert assembler.min_read_length == 1000
        assert assembler.timeout == 3600

    def test_init_custom_params(self):
        """Test assembler initialization with custom parameters."""
        assembler = FlyeAssembler(
            genome_size="3m",
            min_overlap=500,
            iterations=2,
            threads=8,
            meta_mode=False,
            min_read_length=2000,
            timeout=7200,
        )
        assert assembler.genome_size == "3m"
        assert assembler.min_overlap == 500
        assert assembler.iterations == 2
        assert assembler.threads == 8
        assert assembler.meta_mode is False
        assert assembler.min_read_length == 2000
        assert assembler.timeout == 7200

    def test_check_flye_installed(self):
        """Test Flye installation check."""
        assembler = FlyeAssembler()

        # Flye is looked up in PATH *and* at known conda-env locations, so a machine
        # with Flye installed outside PATH must still report it as available. Mocking
        # only shutil.which (as this test previously did) fails on exactly those
        # machines - the test, not the implementation, was wrong.
        with patch("shutil.which", return_value=None), \
                patch.object(Path, "exists", return_value=False):
            assert assembler._check_flye_installed() is False

        with patch("shutil.which", return_value=None), \
                patch.object(Path, "exists", return_value=True):
            assert assembler._check_flye_installed() is True

        # Mock shutil.which to simulate Flye installed
        with patch("shutil.which", return_value="/usr/bin/flye"):
            assert assembler._check_flye_installed() is True

    def test_filter_short_reads(self, tmp_path):
        """Test filtering of short reads."""
        assembler = FlyeAssembler(min_read_length=1000)

        # Create test input FASTA with mixed lengths
        input_fasta = tmp_path / "input.fasta"
        with open(input_fasta, "w", encoding="utf-8") as f:
            f.write(">read1 short\n")
            f.write("A" * 500 + "\n")  # 500bp - should be filtered
            f.write(">read2 long\n")
            f.write("G" * 1500 + "\n")  # 1500bp - should pass
            f.write(">read3 exact\n")
            f.write("C" * 1000 + "\n")  # 1000bp - should pass (equal to threshold)
            f.write(">read4 short\n")
            f.write("T" * 100 + "\n")  # 100bp - should be filtered

        output_fasta = tmp_path / "output.fasta"

        # Run filter
        retained = assembler._filter_short_reads(input_fasta, output_fasta)

        # Check retained count
        assert retained == 2

        # Check output content
        with open(output_fasta, "r", encoding="utf-8") as f:
            content = f.read()
            assert "read2" in content
            assert "read3" in content
            assert "read1" not in content
            assert "read4" not in content

    def test_assemble_missing_input(self, tmp_path):
        """Test assembly with missing input file."""
        assembler = FlyeAssembler()
        missing_file = tmp_path / "nonexistent.fasta"
        output_dir = tmp_path / "output"

        result = assembler.assemble(
            input_fasta=missing_file,
            output_dir=output_dir,
            sample_name="test",
        )

        assert result.success is False
        assert "not found" in result.error_message.lower()

    def test_assemble_flye_not_installed(self, tmp_path):
        """Test assembly when Flye is not installed."""
        assembler = FlyeAssembler()

        # Create dummy input file
        input_fasta = tmp_path / "input.fasta"
        with open(input_fasta, "w", encoding="utf-8") as f:
            f.write(">read1\n")
            f.write("A" * 2000 + "\n")

        output_dir = tmp_path / "output"

        # Mock Flye not installed
        with patch.object(assembler, "_check_flye_installed", return_value=False):
            result = assembler.assemble(
                input_fasta=input_fasta,
                output_dir=output_dir,
                sample_name="test",
            )

        assert result.success is False
        assert "flye not found" in result.error_message.lower()

    def test_assemble_no_reads_after_filtering(self, tmp_path):
        """Test assembly when all reads are filtered out."""
        assembler = FlyeAssembler(min_read_length=1000)

        # Create input with only short reads
        input_fasta = tmp_path / "input.fasta"
        with open(input_fasta, "w", encoding="utf-8") as f:
            f.write(">read1\n")
            f.write("A" * 500 + "\n")
            f.write(">read2\n")
            f.write("G" * 300 + "\n")

        output_dir = tmp_path / "output"

        # Mock Flye installed
        with patch.object(assembler, "_check_flye_installed", return_value=True):
            result = assembler.assemble(
                input_fasta=input_fasta,
                output_dir=output_dir,
                sample_name="test",
            )

        assert result.success is False
        assert "no reads" in result.error_message.lower()

    def test_assemble_timeout(self, tmp_path):
        """Test assembly timeout handling."""
        assembler = FlyeAssembler(timeout=1)  # 1 second timeout

        # Create valid input
        input_fasta = tmp_path / "input.fasta"
        with open(input_fasta, "w", encoding="utf-8") as f:
            f.write(">read1\n")
            f.write("A" * 2000 + "\n")

        output_dir = tmp_path / "output"

        # Mock Flye installed and subprocess to timeout
        with patch.object(assembler, "_check_flye_installed", return_value=True):
            with patch("subprocess.run") as mock_run:
                import subprocess
                mock_run.side_effect = subprocess.TimeoutExpired(cmd="flye", timeout=1)

                result = assembler.assemble(
                    input_fasta=input_fasta,
                    output_dir=output_dir,
                    sample_name="test",
                )

        assert result.success is False
        assert "timed out" in result.error_message.lower()

    def test_assemble_nonzero_exit(self, tmp_path):
        """Test assembly when Flye exits with error."""
        assembler = FlyeAssembler()

        # Create valid input
        input_fasta = tmp_path / "input.fasta"
        with open(input_fasta, "w", encoding="utf-8") as f:
            f.write(">read1\n")
            f.write("A" * 2000 + "\n")

        output_dir = tmp_path / "output"

        # Mock Flye installed and subprocess returning error
        with patch.object(assembler, "_check_flye_installed", return_value=True):
            with patch("subprocess.run") as mock_run:
                mock_result = MagicMock()
                mock_result.returncode = 1
                mock_run.return_value = mock_result

                result = assembler.assemble(
                    input_fasta=input_fasta,
                    output_dir=output_dir,
                    sample_name="test",
                )

        assert result.success is False
        assert "exited with code 1" in result.error_message

    def test_cleanup_intermediate_files(self, tmp_path):
        """Test cleanup of intermediate assembly files."""
        assembler = FlyeAssembler()

        # Create mock assembly directory structure
        assembly_dir = tmp_path / "assembly"
        assembly_dir.mkdir()

        # Create intermediate directories
        intermediate_dirs = [
            "00-assembly",
            "10-consensus",
            "20-repeat",
            "30-contigger",
            "40-polishing",
        ]

        for dirname in intermediate_dirs:
            dirpath = assembly_dir / dirname
            dirpath.mkdir()
            # Add a dummy file
            (dirpath / "dummy.txt").write_text("test")

        # Create files to keep
        (assembly_dir / "assembly.fasta").write_text(">contig1\nATGC\n")
        (assembly_dir / "flye_run.log").write_text("log content")

        # Run cleanup
        assembler.cleanup_intermediate_files(assembly_dir)

        # Check intermediate dirs removed
        for dirname in intermediate_dirs:
            assert not (assembly_dir / dirname).exists()

        # Check kept files still exist
        assert (assembly_dir / "assembly.fasta").exists()
        assert (assembly_dir / "flye_run.log").exists()


@pytest.mark.integration
class TestFlyeAssemblerIntegration:
    """Integration tests requiring actual Flye installation."""

    @pytest.mark.skipif(
        shutil.which("flye") is None,
        reason="Flye not installed"
    )
    def test_assemble_small_dataset(self, tmp_path):
        """
        Integration test with real Flye on a tiny dataset.
        Note: This test requires Flye to be installed.
        """
        assembler = FlyeAssembler()

        # Create a small test dataset (3 reads, minimal overlap)
        input_fasta = tmp_path / "test_reads.fasta"
        with open(input_fasta, "w", encoding="utf-8") as f:
            # Read 1: 2000bp
            f.write(">read1\n")
            f.write("ATGC" * 500 + "\n")
            # Read 2: 2500bp (overlaps with read1)
            f.write(">read2\n")
            f.write("GCTA" * 625 + "\n")
            # Read 3: 3000bp
            f.write(">read3\n")
            f.write("CGAT" * 750 + "\n")

        output_dir = tmp_path / "assembly_output"

        result = assembler.assemble(
            input_fasta=input_fasta,
            output_dir=output_dir,
            sample_name="test_integration",
        )

        # Note: Flye may fail on such a tiny dataset, which is expected
        # This test mainly checks that the wrapper handles it gracefully
        if result.success:
            # If it succeeds (unlikely), validate output
            assert result.contig_path.exists()
            assert result.contigs > 0
            assert result.n50 > 0
        else:
            # Failure is acceptable for tiny dataset
            assert result.error_message != ""
            assert result.assembly_dir == output_dir


# ── Shared read filter: Flye and Unicycler must see identical reads ───────

def _write_fastq_named_fasta(path: Path) -> None:
    """FASTQ content in a '.fasta' file, as in data/samples.

    The quality lines deliberately start with '>' and '@' - the characters that
    made the old '>'-only parser read quality strings as reads.
    """
    with open(path, "w", encoding="utf-8") as f:
        f.write("@long1 ref,+strand\n" + "A" * 1500 + "\n+\n" + ">" * 1500 + "\n")
        f.write("@short1 ref,+strand\n" + "C" * 400 + "\n+\n" + "@" * 400 + "\n")
        f.write("@long2 ref,+strand\n" + "G" * 1200 + "\n+\n" + "I" * 1200 + "\n")


class TestSharedReadFilter:
    """Both assemblers use sequence_io.filter_reads_to_fasta."""

    def test_default_min_read_length_is_shared(self):
        assert FlyeAssembler().min_read_length == settings.ASSEMBLY_MIN_READ_LENGTH
        assert UnicyclerAssembler().min_read_length == settings.ASSEMBLY_MIN_READ_LENGTH

    def test_flye_filter_parses_fastq_content_correctly(self, tmp_path):
        """Regression: '>'-only parser turned quality strings into fake reads."""
        src = tmp_path / "reads.fasta"
        _write_fastq_named_fasta(src)
        out = tmp_path / "out.fasta"

        retained = FlyeAssembler(min_read_length=1000)._filter_short_reads(src, out)

        assert retained == 2
        text = out.read_text(encoding="utf-8")
        assert text.count(">") == 2            # two headers, no quality junk
        assert "@" not in text                 # Flye rejects '@' in headers
        assert "long1" in text and "long2" in text and "short1" not in text

    def test_flye_and_unicycler_filter_identically(self, tmp_path):
        """The same input must yield byte-identical filtered files."""
        src = tmp_path / "reads.fasta"
        _write_fastq_named_fasta(src)
        flye_out = tmp_path / "flye_filtered.fasta"
        FlyeAssembler(min_read_length=1000)._filter_short_reads(src, flye_out)

        captured = {}

        def fake_run(cmd, **kwargs):
            captured["cmd"] = cmd
            captured["filtered"] = Path(cmd[cmd.index("-l") + 1]).read_text(encoding="utf-8")
            return MagicMock(returncode=1)  # stop after command is built

        asm = UnicyclerAssembler(min_read_length=1000)
        with patch.object(UnicyclerAssembler, "is_available", return_value=True), \
                patch("subprocess.run", side_effect=fake_run):
            asm.assemble(src, tmp_path / "uni_out", "s")

        assert captured["filtered"] == flye_out.read_text(encoding="utf-8")
        assert captured["cmd"][captured["cmd"].index("-l") + 1].endswith("s_filtered.fasta")

    def test_unicycler_no_reads_after_filtering(self, tmp_path):
        src = tmp_path / "reads.fasta"
        src.write_text(">r1\n" + "A" * 300 + "\n", encoding="utf-8")

        with patch.object(UnicyclerAssembler, "is_available", return_value=True), \
                patch("subprocess.run") as mock_run:
            result = UnicyclerAssembler(min_read_length=1000).assemble(
                src, tmp_path / "out", "s",
            )

        assert result.success is False
        assert "no reads" in result.error_message.lower()
        mock_run.assert_not_called()
