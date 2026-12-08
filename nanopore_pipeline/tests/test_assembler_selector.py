"""assembler="auto": coverage-based choice and its wiring into AssemblyStep."""

from pathlib import Path
from unittest.mock import MagicMock, patch

import pytest

from config import settings
from nanopore_pipeline.assembly.flye_wrapper import AssemblyResult
from nanopore_pipeline.assembly.selector import choose_assembler, estimate_coverage
from nanopore_pipeline.pipeline.config import PipelineConfig
from nanopore_pipeline.pipeline.context import PipelineContext
from nanopore_pipeline.pipeline.steps import AssemblyStep

GENOME = 5_000_000


def _lengths(coverage: float, read_len: int = 10_000) -> list[int]:
    return [read_len] * int(coverage * GENOME / read_len)


class TestChooseAssembler:
    def test_coverage_counts_only_reads_that_assemblers_receive(self):
        lengths = [10_000] * 100 + [500] * 1000          # 500 bp reads are filtered out
        assert estimate_coverage(lengths, 1_000_000, min_read_length=1000) == pytest.approx(1.0)

    def test_unknown_genome_size_means_no_assembly(self):
        c = choose_assembler(_lengths(30), None)
        assert (c.assembler, c.coverage) == ("none", None)
        assert "unknown" in c.reason

    def test_low_coverage_aligns_raw_reads(self):
        low = settings.AUTO_MIN_ASSEMBLY_COVERAGE - 1
        assert choose_assembler(_lengths(low), GENOME).assembler == "none"

    def test_middle_coverage_uses_flye(self):
        mid = (settings.AUTO_MIN_ASSEMBLY_COVERAGE + settings.AUTO_UNICYCLER_MIN_COVERAGE) / 2
        assert choose_assembler(_lengths(mid), GENOME).assembler == "flye"

    def test_high_coverage_uses_unicycler(self):
        high = settings.AUTO_UNICYCLER_MIN_COVERAGE + 5
        assert choose_assembler(_lengths(high), GENOME).assembler == "unicycler"

    def test_cutoffs_are_inclusive_at_the_upper_assembler(self):
        assert choose_assembler(_lengths(settings.AUTO_MIN_ASSEMBLY_COVERAGE), GENOME).assembler == "flye"
        assert choose_assembler(_lengths(settings.AUTO_UNICYCLER_MIN_COVERAGE), GENOME).assembler == "unicycler"


    def test_lower_cutoff_is_8x(self):
        assert settings.AUTO_MIN_ASSEMBLY_COVERAGE == 8.0
        assert choose_assembler(_lengths(7.9), GENOME).assembler == "none"
        assert choose_assembler(_lengths(8.0), GENOME).assembler == "flye"


class TestConfig:
    def test_there_is_no_assembler_fallback_option(self, tmp_path):
        cfg = PipelineConfig(sample_name="s", fasta_path=tmp_path / "x.fa", assembler="unicycler")
        assert not hasattr(cfg, "assembly_fallback")

    def test_a_failed_assembly_stops_the_run_by_default(self, tmp_path):
        """The command-line default matches the website: no silent switch to raw reads."""
        cfg = PipelineConfig(sample_name="s", fasta_path=tmp_path / "x.fa", assembler="unicycler")
        assert cfg.require_assembly_success is True

    def test_auto_is_accepted(self, tmp_path):
        cfg = PipelineConfig(sample_name="s", fasta_path=tmp_path / "x.fa",
                             assembler="auto", genome_size_bp=5_000_000)
        assert cfg.assembly_enabled

    def test_unknown_assembler_still_rejected(self, tmp_path):
        with pytest.raises(ValueError):
            PipelineConfig(sample_name="s", fasta_path=tmp_path / "x.fa", assembler="magic")

    @pytest.mark.parametrize("bad", [0, -5])
    def test_genome_size_must_be_positive(self, tmp_path, bad):
        with pytest.raises(ValueError):
            PipelineConfig(sample_name="s", fasta_path=tmp_path / "x.fa", genome_size_bp=bad)


def _ctx(tmp_path, coverage, genome_size=GENOME, **options):
    cfg = PipelineConfig(sample_name="s", fasta_path=tmp_path / "reads.fa",
                         assembler="auto", genome_size_bp=genome_size, **options)
    ctx = PipelineContext(config=cfg)
    ctx.stats.lengths = _lengths(coverage)
    ctx.alignment_input = cfg.fasta_path
    return ctx


def _ok(tmp_path):
    return AssemblyResult(success=True, contig_path=tmp_path / "c.fa", contigs=3, n50=1000,
                          total_bases=3000, mean_contig_length=1000.0)


class TestAssemblyStepAuto:
    def test_low_coverage_skips_assembly_and_keeps_raw_reads(self, tmp_path):
        flye, uni = MagicMock(), MagicMock()
        ctx = _ctx(tmp_path, settings.AUTO_MIN_ASSEMBLY_COVERAGE - 1)
        AssemblyStep(flye, uni).execute(ctx)
        assert ctx.assembly is None and ctx.assembly_status == "skipped"
        assert ctx.alignment_input == ctx.config.fasta_path
        flye.assert_not_called(); uni.assemble.assert_not_called()

    def test_high_coverage_runs_unicycler(self, tmp_path):
        flye, uni = MagicMock(), MagicMock()
        uni.mode = "normal"
        uni.assemble.return_value = MagicMock(success=True, contig_path=tmp_path / "c.fa",
                                              contigs=3, n50=1000, total_bases=3000,
                                              mean_contig_length=1000.0, error_message="",
                                              contig_lengths=[1000])
        ctx = _ctx(tmp_path, settings.AUTO_UNICYCLER_MIN_COVERAGE + 5)
        AssemblyStep(flye, uni).execute(ctx)
        uni.assemble.assert_called_once()
        assert ctx.assembly_status == "unicycler_success"
        assert ctx.alignment_input == tmp_path / "c.fa"

    def test_middle_coverage_runs_flye_in_isolate_mode_with_genome_size(self, tmp_path):
        flye, uni = MagicMock(), MagicMock()
        flye.threads = 4
        mid = (settings.AUTO_MIN_ASSEMBLY_COVERAGE + settings.AUTO_UNICYCLER_MIN_COVERAGE) / 2
        ctx = _ctx(tmp_path, mid)
        with patch("nanopore_pipeline.pipeline.steps.FlyeAssembler") as flye_cls:
            flye_cls.return_value.assemble.return_value = _ok(tmp_path)
            AssemblyStep(flye, uni).execute(ctx)
        flye_cls.assert_called_once_with(threads=4, meta_mode=False, genome_size="5.0m")
        assert ctx.assembly_status == "flye_success"
        uni.assemble.assert_not_called()

    @staticmethod
    def _failing_unicycler():
        flye, uni = MagicMock(), MagicMock()
        uni.mode = "normal"
        uni.assemble.return_value = MagicMock(
            success=False, contig_path=None, contigs=0, n50=0, total_bases=0,
            mean_contig_length=0.0, error_message="miniasm assembly failed", contig_lengths=[])
        return flye, uni

    def test_failed_unicycler_is_recorded_and_the_run_stops(self, tmp_path):
        """Default (command line and website alike): no Flye, no raw reads, the run stops."""
        flye, uni = self._failing_unicycler()
        ctx = _ctx(tmp_path, settings.AUTO_UNICYCLER_MIN_COVERAGE + 5)
        assert ctx.config.require_assembly_success is True
        with pytest.raises(RuntimeError, match="Unicycler assembly failed.*stopped before alignment"):
            AssemblyStep(flye, uni).execute(ctx)
        uni.assemble.assert_called_once()
        flye.assemble.assert_not_called()
        assert ctx.assembly_status == "unicycler_failed"
        assert ctx.assembly_decision["outcome"]["status"] == "unicycler_failed"

    def test_raw_reads_continue_only_when_the_caller_asks_for_it(self, tmp_path):
        flye, uni = self._failing_unicycler()
        ctx = _ctx(tmp_path, settings.AUTO_UNICYCLER_MIN_COVERAGE + 5,
                   require_assembly_success=False)
        AssemblyStep(flye, uni).execute(ctx)
        flye.assemble.assert_not_called()
        assert ctx.assembly_status == "unicycler_failed"
        assert ctx.alignment_input == ctx.config.fasta_path   # the raw reads continue

    def test_unknown_genome_size_skips_assembly(self, tmp_path):
        flye, uni = MagicMock(), MagicMock()
        ctx = _ctx(tmp_path, 40, genome_size=None)
        AssemblyStep(flye, uni).execute(ctx)
        assert ctx.assembly is None and ctx.assembly_status == "skipped"
