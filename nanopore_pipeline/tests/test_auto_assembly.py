"""Automatic assembler selection on the website: preview, validation, job record, report file.

No assembler, BLAST or real analysis runs here. Tool availability is patched, the pipeline
run is replaced by a fake, and every file goes to tmp_path.
"""
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import MagicMock, Mock

import pytest

from config import settings
from nanopore_pipeline.api.jobs import Job
from nanopore_pipeline.assembly.flye_wrapper import FlyeAssembler
from nanopore_pipeline.assembly.selector import (
    AssemblerChoice, choose_assembler, decision_record, summarise_decision,
)
from nanopore_pipeline.assembly.unicycler_wrapper import UnicyclerAssembler
from nanopore_pipeline.models.database import Sample
from nanopore_pipeline.pipeline.config import PipelineConfig
from nanopore_pipeline.pipeline.context import PipelineContext
from nanopore_pipeline.pipeline.steps import AssemblyStep, ReportingStep
from nanopore_pipeline.pipeline_runner import PipelineRunner
from nanopore_pipeline.tests.test_api_contract import client  # noqa: F401

GENOME = 100_000            # smallest accepted genome size keeps the test files small
READ = "ACGT" * 250         # 1000 bp, exactly the assemblers' minimum read length

STAGES = ['read_statistics', 'assembly', 'sample_registration', 'alignment_virulence',
          'alignment_amr', 'classification', 'report']


def _reads(path: Path, coverage: float) -> Path:
    n = int(coverage * GENOME / len(READ))
    path.write_text("".join(f">r{i}\n{READ}\n" for i in range(n)))
    return path


@pytest.fixture
def api(client, tmp_path, monkeypatch):  # noqa: F811
    """Contract client plus helpers; results and read-length cache isolated per test."""
    from nanopore_pipeline.api import endpoints, routes
    monkeypatch.setattr(settings, "RESULTS_DIR", tmp_path / "results")
    (tmp_path / "results").mkdir()
    monkeypatch.setattr(routes, "_LENGTHS_CACHE", {})
    monkeypatch.setattr(FlyeAssembler, "_check_flye_installed", lambda _: True)
    monkeypatch.setattr(UnicyclerAssembler, "is_available", lambda: True)
    sid = client.sample_ids[0]

    def use_reads(coverage: float) -> None:
        path = _reads(tmp_path / f"reads_{coverage:g}x.fasta", coverage)
        session = endpoints._database.session()
        try:
            session.get(Sample, sid).file_path = str(path)
            session.commit()
        finally:
            session.close()

    client.sid = sid
    client.use_reads = use_reads
    return client


def _fake_run(monkeypatch, observed):
    """Replace the pipeline run and job submission; record config, stages and decision."""
    from nanopore_pipeline.api import routes

    def run(self, config, *, on_stage=None):
        observed["config"] = config
        for stage in STAGES:
            on_stage(stage)
        return SimpleNamespace(report_path=None, assembly_decision=None)

    def submit(sample_id, work):
        job = Job(job_id="auto-test", sample_id=sample_id)
        observed["job"] = job
        work(job)
        return job

    monkeypatch.setattr(PipelineRunner, "run", run)
    monkeypatch.setattr(routes.jobs, "submit", submit)
    observed["stages"] = []
    monkeypatch.setattr(routes.jobs, "advance", lambda job, stage: observed["stages"].append(stage))


def _preview(api, **params):
    return api.get(f"/api/samples/{api.sid}/assembly-decision", params=params)


# ── Preview endpoint ───────────────────────────────────────────────────────

class TestPreview:
    @pytest.mark.parametrize("coverage, expected", [(5, "none"), (15, "flye"), (30, "unicycler")])
    def test_single_isolate_follows_the_coverage_rule(self, api, coverage, expected):
        api.use_reads(coverage)
        r = _preview(api, sample_composition="single_isolate", genome_size_bp=GENOME)
        assert r.status_code == 200, r.text
        body = r.json()
        assert body["selected"] == expected
        assert body["requested"] == "auto" and body["decided_by"] == "automatic"
        assert body["estimated_coverage"] == pytest.approx(coverage)
        assert body["assembler_input_bases"] == coverage * GENOME
        assert body["thresholds"] == {
            "min_assembly_coverage": settings.AUTO_MIN_ASSEMBLY_COVERAGE,
            "unicycler_min_coverage": settings.AUTO_UNICYCLER_MIN_COVERAGE}
        # The cut-offs must never be presented as validated.
        assert body["provisional"] is True
        assert "not validated" in body["threshold_basis"].lower()
        assert "provisional" in body["reason"]
        assert body["selected_tool_available"] == (None if expected == "none" else True)

    def test_mixed_or_unknown_searches_reads_and_says_why(self, api):
        api.use_reads(30)                     # even at high coverage
        body = _preview(api, sample_composition="mixed_or_unknown").json()
        assert body["selected"] == "none"
        assert body["estimated_coverage"] is None and body["genome_size_bp"] is None
        assert "unknown" in body["reason"] and "not evidence" in body["reason"]
        assert body["provisional"] is True

    def test_flye_is_isolate_mode_with_the_given_genome_size(self, api):
        api.use_reads(15)
        body = _preview(api, sample_composition="single_isolate", genome_size_bp=GENOME).json()
        assert (body["flye_mode"], body["flye_genome_size"]) == ("isolate", "0.1m")

    def test_unavailable_tool_is_reported(self, api, monkeypatch):
        monkeypatch.setattr(UnicyclerAssembler, "is_available", lambda: False)
        api.use_reads(30)
        body = _preview(api, sample_composition="single_isolate", genome_size_bp=GENOME).json()
        assert body["selected"] == "unicycler" and body["selected_tool_available"] is False

    @pytest.mark.parametrize("params", [
        {"sample_composition": "single_isolate"},                              # no size
        {"sample_composition": "single_isolate", "genome_size_bp": 50_000},     # too small
        {"sample_composition": "single_isolate", "genome_size_bp": 25_000_000}, # too large
        {"sample_composition": "mixed_or_unknown", "genome_size_bp": GENOME},   # size for a mix
    ])
    def test_inconsistent_inputs_are_rejected(self, api, params):
        api.use_reads(15)
        r = _preview(api, **params)
        assert r.status_code == 422
        assert "genome" in r.json()["detail"]

    def test_composition_is_required(self, api):
        assert _preview(api).status_code == 422


# ── Analyse request ────────────────────────────────────────────────────────

class TestAnalyseAuto:
    def _post(self, api, body):
        return api.post(f"/api/samples/{api.sid}/analyse", json=body)

    def test_auto_flye_runs_with_the_previewed_decision(self, api, monkeypatch):
        api.use_reads(15)
        observed = {}
        _fake_run(monkeypatch, observed)
        r = self._post(api, {"assembler": "auto", "sample_composition": "single_isolate",
                             "genome_size_bp": GENOME})
        assert r.status_code == 202, r.text
        cfg = observed["config"]
        assert (cfg.assembler, cfg.expected_auto_assembler) == ("auto", "flye")
        assert (cfg.genome_size_bp, cfg.sample_composition) == (GENOME, "single_isolate")
        assert cfg.require_assembly_success is True and cfg.assembly_fallback is False
        assembly = r.json()["assembly"]
        assert assembly["selected"] == "flye" and assembly["provisional"] is True
        assert "assembly" in observed["stages"]

    def test_auto_mixed_aligns_reads_and_hides_the_assembly_stage(self, api, monkeypatch):
        api.use_reads(30)
        observed = {}
        _fake_run(monkeypatch, observed)
        r = self._post(api, {"assembler": "auto", "sample_composition": "mixed_or_unknown"})
        assert r.status_code == 202, r.text
        cfg = observed["config"]
        assert cfg.expected_auto_assembler == "none" and cfg.require_assembly_success is False
        assert r.json()["assembly"]["selected"] == "none"
        assert "assembly" not in observed["stages"]

    def test_unavailable_automatic_choice_fails_before_a_job(self, api, monkeypatch):
        from nanopore_pipeline.api import routes
        monkeypatch.setattr(UnicyclerAssembler, "is_available", lambda: False)
        submit = Mock()
        monkeypatch.setattr(routes.jobs, "submit", submit)
        api.use_reads(30)
        r = self._post(api, {"assembler": "auto", "sample_composition": "single_isolate",
                             "genome_size_bp": GENOME})
        assert r.status_code == 503
        assert "Automatic selection chose Unicycler" in r.json()["detail"]
        submit.assert_not_called()

    @pytest.mark.parametrize("body", [
        {"assembler": "auto"},
        {"assembler": "auto", "sample_composition": "single_isolate"},
        {"assembler": "flye", "genome_size_bp": GENOME},
        {"assembler": "none", "sample_composition": "mixed_or_unknown"},
    ])
    def test_invalid_combinations_are_rejected_without_a_job(self, api, monkeypatch, body):
        from nanopore_pipeline.api import routes
        submit = Mock()
        monkeypatch.setattr(routes.jobs, "submit", submit)
        api.use_reads(15)
        assert self._post(api, body).status_code == 422
        submit.assert_not_called()

    def test_explicit_choice_is_recorded_as_the_users(self, api, monkeypatch):
        api.use_reads(15)
        observed = {}
        _fake_run(monkeypatch, observed)
        assembly = self._post(api, {"assembler": "unicycler"}).json()["assembly"]
        assert (assembly["selected"], assembly["decided_by"]) == ("unicycler", "user")
        assert assembly["provisional"] is False and assembly["thresholds"] is None


# ── Pipeline side ──────────────────────────────────────────────────────────

def _auto_ctx(tmp_path, coverage, expected=None, genome=GENOME):
    cfg = PipelineConfig(sample_name="s", fasta_path=tmp_path / "reads.fa", assembler="auto",
                         genome_size_bp=genome, sample_composition="single_isolate",
                         expected_auto_assembler=expected)
    ctx = PipelineContext(config=cfg)
    ctx.stats.lengths = [len(READ)] * int(coverage * genome / len(READ))
    ctx.alignment_input = cfg.fasta_path
    return ctx


class TestAssemblyStepAuto:
    def test_refuses_to_run_a_different_assembler_than_was_shown(self, tmp_path):
        flye, uni = MagicMock(), MagicMock()
        ctx = _auto_ctx(tmp_path, 30, expected="flye")      # now chooses Unicycler
        with pytest.raises(RuntimeError, match="was shown"):
            AssemblyStep(flye, uni).execute(ctx)
        uni.assemble.assert_not_called()

    def test_decision_is_recorded_before_the_assembler_starts(self, tmp_path):
        flye, uni = MagicMock(), MagicMock()
        uni.mode = "normal"
        seen = {}

        def assemble(**_):
            seen["decision"] = dict(ctx.assembly_decision)
            return MagicMock(success=True, contig_path=tmp_path / "c.fa", contigs=2, n50=900,
                             total_bases=1800, mean_contig_length=900.0, error_message="",
                             contig_lengths=[900, 900])
        uni.assemble.side_effect = assemble
        ctx = _auto_ctx(tmp_path, 30, expected="unicycler")
        AssemblyStep(flye, uni).execute(ctx)
        assert seen["decision"]["selected"] == "unicycler"
        assert ctx.assembly_decision["outcome"]["searched"] == "contigs"
        assert ctx.alignment_input == tmp_path / "c.fa"

    def test_low_coverage_outcome_says_input_was_searched(self, tmp_path):
        ctx = _auto_ctx(tmp_path, 5, expected="none")
        AssemblyStep(MagicMock(), MagicMock()).execute(ctx)
        assert ctx.assembly_decision["outcome"] == {
            "status": "skipped", "searched": "input sequences", "contigs": None,
            "n50": None, "total_bases": None, "error": None}


def test_already_assembled_input_is_explained(tmp_path):
    choice = choose_assembler([2_900_000], 2_900_000, input_kind="assembly")
    assert choice.assembler == "none" and "already looks like assembled" in choice.reason


def test_report_step_records_decision_even_without_hits(tmp_path):
    from nanopore_pipeline.reporter.visualisation import PathogenicityReporter
    cfg = PipelineConfig(sample_name="nohits", fasta_path=tmp_path / "r.fa")
    ctx = PipelineContext(config=cfg)
    ReportingStep(PathogenicityReporter(output_dir=tmp_path)).execute(ctx)
    import json
    stored = json.loads((tmp_path / "nohits_assembly_decision.json").read_text())
    assert (stored["requested"], stored["selected"]) == ("none", "none")
    assert stored["outcome"]["searched"] == "input sequences"


def test_sample_detail_shows_the_last_stored_decision(api):
    import json
    record = decision_record("auto", AssemblerChoice("flye", 15.0, "estimated coverage", 1_500_000),
                             sample_composition="single_isolate", genome_size_bp=GENOME)
    (Path(settings.RESULTS_DIR) / "sample_a_assembly_decision.json").write_text(json.dumps(record))
    body = api.get(f"/api/samples/{api.sid}").json()
    assert body["assembly_decision"]["selected"] == "flye"
    assert body["assembly_decision"]["provisional"] is True
    # A sample with no recorded run says so rather than inventing a decision.
    other = api.get(f"/api/samples/{api.sample_ids[1]}").json()
    assert other["assembly_decision"] is None


# ── Decision record and summary ────────────────────────────────────────────

class TestDecisionRecord:
    def test_user_flye_states_metagenome_default(self):
        d = decision_record("flye")
        assert (d["decided_by"], d["provisional"]) == ("user", False)
        assert d["flye_mode"] == ("metagenome" if settings.FLYE_META_MODE else "isolate")
        assert d["flye_genome_size"] == settings.FLYE_GENOME_SIZE

    def test_auto_needs_a_choice(self):
        with pytest.raises(ValueError):
            decision_record("auto")

    def test_summary_carries_the_provisional_basis(self):
        d = decision_record("auto", AssemblerChoice("none", None, "genome size unknown", 10),
                            sample_composition="mixed_or_unknown")
        text = summarise_decision(d)
        assert "automatic selection" in text and settings.AUTO_THRESHOLD_BASIS in text

    def test_missing_record_is_stated(self):
        assert "not recorded" in summarise_decision(None)
