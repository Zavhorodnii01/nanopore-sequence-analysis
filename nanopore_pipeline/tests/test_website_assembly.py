"""Website assembly requests and strict pipeline behaviour, with no external runs."""
from types import SimpleNamespace
from unittest.mock import Mock

import pytest

from nanopore_pipeline.api.jobs import Job, JobRegistry
from nanopore_pipeline.assembly.flye_wrapper import AssemblyResult, FlyeAssembler
from nanopore_pipeline.assembly.unicycler_wrapper import UnicyclerAssembler
from nanopore_pipeline.pipeline.config import PipelineConfig
from nanopore_pipeline.pipeline.steps import (
    AlignmentStep, AssemblyStep, ReadStatsStep, VIRULENCE, RESISTANCE,
)
from nanopore_pipeline.pipeline_runner import PipelineRunner
from nanopore_pipeline.tests.test_api_contract import client  # noqa: F401


@pytest.mark.parametrize('body, expected', [({}, 'none'), ({'assembler': 'none'}, 'none'),
    ({'assembler': 'flye'}, 'flye'), ({'assembler': 'unicycler'}, 'unicycler')])
def test_analysis_forwards_assembly_choice(client, monkeypatch, body, expected):
    from nanopore_pipeline.api import routes
    monkeypatch.setattr(FlyeAssembler, '_check_flye_installed', lambda _: True)
    monkeypatch.setattr(UnicyclerAssembler, 'is_available', lambda: True)
    observed = {}
    stages = []

    def run(self, config, *, on_stage=None):
        observed['config'] = config
        for stage in ['read_statistics', 'assembly', 'sample_registration', 'alignment_virulence',
                      'alignment_amr', 'classification', 'report']:
            on_stage(stage)
        return SimpleNamespace(report_path=None)

    def submit(sample_id, work):
        job = Job(job_id='assembly-test', sample_id=sample_id)
        observed['result'] = work(job)
        return job

    monkeypatch.setattr(PipelineRunner, 'run', run)
    monkeypatch.setattr(routes.jobs, 'submit', submit)
    monkeypatch.setattr(routes.jobs, 'advance', lambda job, stage: stages.append(stage))
    response = client.post(f'/api/samples/{client.sample_ids[0]}/analyse', json=body)
    assert response.status_code == 202
    config = observed['config']
    assert config.assembler == expected
    assert config.require_assembly_success is (expected != 'none')
    assert stages == ['read_statistics', 'assembly', 'alignment_virulence', 'alignment_amr',
                      'classification', 'report']


@pytest.mark.parametrize('assembler', ['flye', 'unicycler'])
def test_unavailable_assembler_rejected_without_job(client, monkeypatch, assembler):
    from nanopore_pipeline.api import routes
    monkeypatch.setattr(FlyeAssembler, '_check_flye_installed', lambda _: False)
    monkeypatch.setattr(UnicyclerAssembler, 'is_available', lambda: False)
    submit = Mock()
    monkeypatch.setattr(routes.jobs, 'submit', submit)
    response = client.post(f'/api/samples/{client.sample_ids[0]}/analyse',
                           json={'assembler': assembler})
    assert response.status_code == 503
    assert 'not installed' in response.json()['detail']
    submit.assert_not_called()


def test_invalid_assembler_rejected(client):
    response = client.post(f'/api/samples/{client.sample_ids[0]}/analyse',
                           json={'assembler': 'automatic-magic'})
    assert response.status_code == 422


def runner_with_assembly(tmp_path, monkeypatch, success):
    input_path = tmp_path / 'reads.fasta'
    input_path.write_text('>r1\nACGTACGT\n>r2\nACGTACGT\n')
    contigs = tmp_path / 'contigs.fasta'
    contigs.write_text('>contig1\nACGTACGT\n')
    runner = PipelineRunner(f'sqlite:///{tmp_path / "runner.db"}')
    result = AssemblyResult(success=success, contig_path=contigs if success else None,
                            contigs=1 if success else 0, error_message='' if success else 'no contigs')
    assembly = AssemblyStep(Mock(), Mock())
    monkeypatch.setattr(assembly, '_run_flye', lambda *args, **kwargs: (result, 'flye_success' if success else 'flye_failed'))
    aligner = Mock()
    queries = []
    def align(ctx):
        queries.append(ctx.alignment_input)
    vf = AlignmentStep(aligner, VIRULENCE)
    amr = AlignmentStep(aligner, RESISTANCE)
    monkeypatch.setattr(vf, 'execute', align)
    monkeypatch.setattr(amr, 'execute', align)
    runner.steps = [ReadStatsStep(), assembly, vf, amr]
    return runner, input_path, contigs, queries


def test_successful_assembly_aligns_contigs_and_reports_stage_order(tmp_path, monkeypatch):
    runner, reads, contigs, queries = runner_with_assembly(tmp_path, monkeypatch, True)
    stages = []
    runner.run(PipelineConfig(sample_name='assembled', fasta_path=reads, assembler='flye',
                             require_assembly_success=True), on_stage=stages.append)
    assert queries == [contigs, contigs]
    assert stages == ['read_statistics', 'assembly', 'alignment_virulence', 'alignment_amr']


def test_strict_failure_stops_before_alignment_and_fails_job(tmp_path, monkeypatch):
    runner, reads, _, queries = runner_with_assembly(tmp_path, monkeypatch, False)
    registry = JobRegistry(max_workers=1)
    job = registry.submit(1, lambda job: runner.run(PipelineConfig(
        sample_name='failed', fasta_path=reads, assembler='flye', require_assembly_success=True),
        on_stage=lambda stage: registry.advance(job, stage)))
    registry._pool.shutdown(wait=True)
    assert job.status == 'failed'
    assert job.stage == 'assembly'
    assert 'no contigs' in job.error
    assert 'before alignment' in job.error
    assert queries == []


def test_command_line_default_also_stops_after_a_failed_assembly(tmp_path, monkeypatch):
    runner, reads, _, queries = runner_with_assembly(tmp_path, monkeypatch, False)
    with pytest.raises(RuntimeError, match='before alignment'):
        runner.run(PipelineConfig(sample_name='cli', fasta_path=reads, assembler='flye'))
    assert queries == []


def test_assembly_failure_aligns_reads_only_when_the_caller_opts_out(tmp_path, monkeypatch):
    runner, reads, _, queries = runner_with_assembly(tmp_path, monkeypatch, False)
    runner.run(PipelineConfig(sample_name='legacy', fasta_path=reads, assembler='flye',
                              require_assembly_success=False))
    assert queries == [reads, reads]


def test_no_assembly_skips_assembly_stage(tmp_path, monkeypatch):
    runner, reads, _, queries = runner_with_assembly(tmp_path, monkeypatch, False)
    stages = []
    runner.run(PipelineConfig(sample_name='direct', fasta_path=reads), on_stage=stages.append)
    assert queries == [reads, reads]
    assert stages == ['read_statistics', 'alignment_virulence', 'alignment_amr']
