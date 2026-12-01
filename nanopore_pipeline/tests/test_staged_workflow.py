"""Interactive workflow isolation and sequencing, without external assemblers/BLAST."""
from pathlib import Path
from types import SimpleNamespace
import time

import pytest

from nanopore_pipeline.tests.test_api_contract import client  # noqa: F401


def wait_idle(client, wid):
    deadline = time.monotonic() + 5
    while time.monotonic() < deadline:
        state = client.get(f'/api/workflows/{wid}').json()
        if state['status'] != 'running':
            return state
        time.sleep(.01)
    pytest.fail('workflow did not finish')


def test_stages_use_the_exact_assembly_and_isolated_sample(client, monkeypatch, tmp_path):
    from nanopore_pipeline.api import routes
    from nanopore_pipeline.api import staged_workflow
    from nanopore_pipeline.pipeline import steps
    from nanopore_pipeline.pipeline_runner import PipelineRunner

    monkeypatch.setattr(routes, '_assembler_available', lambda _: True)
    contig = tmp_path / 'unique_contigs.fasta'
    contig.write_text('>c\nACGT\n')
    seen = []
    def assemble(self, ctx):
        seen.append(('assembly', ctx.stats.total_records))
        ctx.assembly = SimpleNamespace(success=True, contig_path=contig)
        ctx.alignment_input = contig
        ctx.assembly_status = 'unicycler_success'
        ctx.assembly_decision = {'requested': 'unicycler', 'selected': 'unicycler',
                                 'outcome': {'searched': 'contigs'}}
    monkeypatch.setattr(steps.AssemblyStep, 'execute', assemble)
    def register(w, request, database):
        seen.append(('register', w.context.config.sample_name))
        w.context.sample_id = 99
    monkeypatch.setattr(staged_workflow, '_create_result_sample', register)
    monkeypatch.setattr(staged_workflow, '_finish_result_sample', lambda sample_id, database: None)
    def align(self, ctx):
        seen.append((self.target.hit_type, ctx.alignment_input))
    monkeypatch.setattr(steps.AlignmentStep, 'execute', align)
    monkeypatch.setattr(steps.ClassificationStep, 'execute', lambda self, ctx: None)
    monkeypatch.setattr(steps.ReportingStep, 'execute', lambda self, ctx: None)
    monkeypatch.setattr(PipelineRunner, '__init__', lambda self, db: (
        setattr(self, 'db', object()), setattr(self, 'aligner', object()),
        setattr(self, 'classifier', object()), setattr(self, 'reporter', object()),
        setattr(self, 'database', object())) and None)

    created = client.post(f'/api/samples/{client.sample_ids[0]}/workflows', json={})
    assert created.status_code == 201
    wid = created.json()['workflow_id']
    assert client.post(f'/api/workflows/{wid}/alignment', json={}).status_code == 409
    assert client.post(f'/api/workflows/{wid}/statistics', json={}).status_code == 202
    state = wait_idle(client, wid)
    assert state['statistics']['total_records'] == 1
    assert client.post(f'/api/workflows/{wid}/assembly', json={'assembler': 'unicycler'}).status_code == 202
    state = wait_idle(client, wid)
    assert state['assembly']['selected'] == 'unicycler'
    assert client.post(f'/api/workflows/{wid}/alignment', json={'run_virulence': True, 'run_amr': False}).status_code == 202
    state = wait_idle(client, wid)
    assert state['status'] == 'idle', state
    assert state['alignment']['searched'] == 'contigs'
    assert state['alignment']['result_sample_id'] == 99
    assert state['alignment']['amr_hits'] is None
    assert state['alignment']['report_path'] is None
    assert seen[-1] == ('VF', contig)
    assert all(item[0] != 'AMR' for item in seen)
    assert seen[1][1].startswith(f'workflow_{client.sample_ids[0]}_')
    assert client.post(f'/api/workflows/{wid}/alignment', json={}).status_code == 409


def test_changed_input_prevents_downstream_use(client):
    from nanopore_pipeline.api import staged_workflow as workflow
    wid = client.post(f'/api/samples/{client.sample_ids[0]}/workflows').json()['workflow_id']
    assert client.post(f'/api/workflows/{wid}/statistics').status_code == 202
    assert wait_idle(client, wid)['statistics'] is not None
    path = workflow._workflows[wid].source
    path.write_text('>changed\nACGTACGT\n')
    assert client.post(f'/api/workflows/{wid}/assembly', json={'assembler': 'none'}).status_code == 202
    state = wait_idle(client, wid)
    assert state['status'] == 'failed'
    assert 'input file changed' in state['error']


def test_preview_reuses_completed_statistics(client, monkeypatch):
    from nanopore_pipeline.api import staged_workflow as workflow
    wid = client.post(f'/api/samples/{client.sample_ids[0]}/workflows').json()['workflow_id']
    url = f'/api/workflows/{wid}/assembly-decision?sample_composition=single_isolate&genome_size_bp=2900000'
    assert client.get(url).status_code == 409
    assert client.post(f'/api/workflows/{wid}/statistics').status_code == 202
    assert wait_idle(client, wid)['statistics'] is not None
    monkeypatch.setattr(workflow, 'compute_stats', lambda *a: pytest.fail('must not re-read'))
    preview = client.get(url)
    assert preview.status_code == 200
    assert preview.json()['selected'] == 'none'
    assert preview.json()['provisional'] is True
    assert preview.json()['total_reads'] == 1


def test_input_changed_during_statistics_fails_without_publishing_results(client, monkeypatch):
    from nanopore_pipeline.api import staged_workflow as workflow
    original = workflow.compute_stats
    def mutate_after_read(path):
        stats = original(path)
        path.write_text('>new\nACGT\n')
        return stats
    monkeypatch.setattr(workflow, 'compute_stats', mutate_after_read)
    wid = client.post(f'/api/samples/{client.sample_ids[0]}/workflows').json()['workflow_id']
    assert client.post(f'/api/workflows/{wid}/statistics').status_code == 202
    state = wait_idle(client, wid)
    assert state['status'] == 'failed'
    assert state['statistics'] is None
    assert 'input file changed' in state['error']


def test_running_stage_cannot_be_restarted_or_previewed(client, monkeypatch):
    import threading
    from nanopore_pipeline.api import staged_workflow as workflow
    entered, release = threading.Event(), threading.Event()
    original = workflow.compute_stats
    def slow_stats(path):
        entered.set()
        assert release.wait(5)
        return original(path)
    monkeypatch.setattr(workflow, 'compute_stats', slow_stats)
    wid = client.post(f'/api/samples/{client.sample_ids[0]}/workflows').json()['workflow_id']
    try:
        assert client.post(f'/api/workflows/{wid}/statistics').status_code == 202
        assert entered.wait(2)
        assert client.post(f'/api/workflows/{wid}/statistics').status_code == 409
        assert client.post(f'/api/workflows/{wid}/assembly', json={'assembler': 'none'}).status_code == 409
        assert client.get(f'/api/workflows/{wid}/assembly-decision?sample_composition=mixed_or_unknown').status_code == 409
    finally:
        release.set()
    assert wait_idle(client, wid)['status'] == 'idle'


def test_server_chains_and_stops_on_stage_failure(client, monkeypatch):
    from nanopore_pipeline.api import staged_workflow as workflow
    order = []
    def stats(w):
        order.append('statistics')
        w.statistics = {'total_records': 1}
    def assembly(w, req):
        order.append('assembly')
        raise RuntimeError('assembler failed')
    def align(w, req):
        order.append('alignment')
    monkeypatch.setattr(workflow, '_statistics', stats)
    monkeypatch.setattr(workflow, '_assembly', assembly)
    monkeypatch.setattr(workflow, '_alignment', align)
    wid = client.post(f'/api/samples/{client.sample_ids[0]}/workflows').json()['workflow_id']
    assert client.post(f'/api/workflows/{wid}/run', json={'assembler': 'none'}).status_code == 202
    state = wait_idle(client, wid)
    assert state['status'] == 'failed'
    assert state['stage'] == 'assembly'
    assert order == ['statistics', 'assembly']
    assert state['alignment'] is None


def test_invalid_plan_does_not_start_any_stage(client):
    wid = client.post(f'/api/samples/{client.sample_ids[0]}/workflows').json()['workflow_id']
    response = client.post(f'/api/workflows/{wid}/run', json={
        'assembler': 'none', 'run_virulence': False, 'run_amr': False})
    assert response.status_code == 422
    state = client.get(f'/api/workflows/{wid}').json()
    assert state['status'] == 'idle'
    assert state['statistics'] is None
    assert state['assembly'] is None
    assert state['alignment'] is None


def test_failed_second_database_is_hidden_and_cannot_be_classified(client, monkeypatch):
    from nanopore_pipeline.api import staged_workflow as workflow
    from nanopore_pipeline.pipeline import steps
    def align(self, ctx):
        if self.target.hit_type == 'AMR':
            raise RuntimeError('second search failed')
        ctx.vf_hits = 1
    monkeypatch.setattr(steps.AlignmentStep, 'execute', align)
    wid = client.post(f'/api/samples/{client.sample_ids[0]}/workflows').json()['workflow_id']
    assert client.post(f'/api/workflows/{wid}/run', json={'assembler': 'none'}).status_code == 202
    state = wait_idle(client, wid)
    assert state['status'] == 'failed'
    assert state['alignment'] is None
    result_id = workflow._workflows[wid].context.sample_id
    assert result_id not in [s['id'] for s in client.get('/api/samples').json()]
    for path in ('', '/classification', '/report', '/hits?type=virulence'):
        assert client.get(f'/api/samples/{result_id}{path}').status_code == 409


def test_never_analysed_sample_does_not_get_a_low_risk(client):
    sample_id = client.sample_ids[1]
    response = client.get(f'/api/samples/{sample_id}/classification')
    assert response.status_code == 409


def test_completed_contig_result_discloses_assembly_in_classification(client):
    from nanopore_pipeline.api.endpoints import _get_database
    from nanopore_pipeline.models.database import Sample
    session = _get_database().session()
    try:
        source = session.get(Sample, client.sample_ids[0])
        result = Sample(sample_name='test-contig-workflow', file_path=source.file_path,
                        total_reads=100, total_bases=10000, mean_read_length=100, n50=100,
                        provenance={'staged_workflow': {
                            'status': 'complete', 'run_virulence': True, 'run_amr': True,
                            'searched': 'contigs', 'source_sample_id': source.id}})
        session.add(result)
        session.commit()
        result_id = result.id
    finally:
        session.close()
    response = client.get(f'/api/samples/{result_id}/classification')
    assert response.status_code == 200
    result = response.json()
    assert result['input_kind'] == 'assembly'
    assert result['abundance_interpretable'] is False
    assert any('assembled contigs' in caveat for caveat in result['caveats'])


def test_completed_both_database_zero_hit_search_is_a_real_result(client, monkeypatch, tmp_path):
    from config import settings
    from nanopore_pipeline.pipeline import steps
    from nanopore_pipeline.reporter.visualisation import PathogenicityReporter
    monkeypatch.setattr(settings, 'RESULTS_DIR', tmp_path)
    monkeypatch.setattr(PathogenicityReporter, '__init__', lambda self, output_dir=None:
                        setattr(self, 'output_dir', tmp_path))
    monkeypatch.setattr(steps.AlignmentStep, 'execute', lambda self, ctx: None)
    wid = client.post(f'/api/samples/{client.sample_ids[0]}/workflows').json()['workflow_id']
    assert client.post(f'/api/workflows/{wid}/run', json={'assembler': 'none'}).status_code == 202
    state = wait_idle(client, wid)
    assert state['status'] == 'idle', state
    assert state['alignment']['virulence_hits'] == 0
    assert state['alignment']['amr_hits'] == 0
    result_id = state['alignment']['result_sample_id']
    assert client.get(f'/api/samples/{result_id}/classification').status_code == 200
    assert client.get(f'/api/samples/{result_id}/report').status_code == 200


def test_real_blastn_on_temporary_fastq_and_reference(client, monkeypatch, tmp_path):
    import os
    import random
    from config import settings
    from nanopore_pipeline.api import endpoints
    from nanopore_pipeline.models.database import VirulenceFactorEntry
    from nanopore_pipeline.pipeline import steps
    from nanopore_pipeline.reporter.visualisation import PathogenicityReporter

    tools_dir = Path('/opt/homebrew/Caskroom/miniconda/base/envs/bioinfo/bin')
    if not (tools_dir / 'blastn').exists() or not (tools_dir / 'makeblastdb').exists():
        pytest.skip('BLAST+ binaries unavailable')
    monkeypatch.setenv('PATH', str(tools_dir) + os.pathsep + os.environ.get('PATH', ''))
    monkeypatch.setattr(settings, 'RESULTS_DIR', tmp_path)
    def reporter_init(self, output_dir=None):
        self.output_dir = tmp_path
    monkeypatch.setattr(PathogenicityReporter, '__init__', reporter_init)

    rng = random.Random(108)
    sequence = ''.join(rng.choices('ACGT', k=250))
    ref = tmp_path / 'vf.fasta'
    ref.write_text('>VFG000001\n' + sequence + '\n')
    monkeypatch.setattr(steps, 'VIRULENCE', steps.AlignmentTarget(
        'VF', 'test reference', Path(str(ref) + '.blastdb')))
    session = endpoints._get_database().session()
    try:
        sample = session.get(__import__('nanopore_pipeline.models.database', fromlist=['Sample']).Sample,
                             client.sample_ids[0])
        source = Path(sample.file_path)
        source.write_text('@read1\n' + sequence + '\n+\n' + 'I' * len(sequence) + '\n')
        session.add(VirulenceFactorEntry(vfdb_id='VFG000001', sequence_id='VFG000001',
                                        gene_name='test-gene', category='Adherence',
                                        sequence=sequence, seq_length=len(sequence)))
        session.commit()
    finally:
        session.close()
    wid = client.post(f'/api/samples/{client.sample_ids[0]}/workflows').json()['workflow_id']
    assert client.post(f'/api/workflows/{wid}/run', json={
        'assembler': 'none', 'run_virulence': True, 'run_amr': False,
        'min_identity': 80, 'min_coverage': 60}).status_code == 202
    state = wait_idle(client, wid)
    assert state['status'] == 'idle', state
    assert state['statistics']['detected_format'] == 'fastq'
    assert state['alignment']['searched'] == 'input sequences'
    assert state['alignment']['virulence_hits'] > 0
    assert state['alignment']['result_sample_id'] != client.sample_ids[0]
    assert state['alignment']['amr_hits'] is None
    assert state['alignment']['report_path'] is None
    result_id = state['alignment']['result_sample_id']
    assert client.get(f'/api/samples/{result_id}/classification').status_code == 409
    assert client.get(f'/api/samples/{result_id}/report').status_code == 409
    assert client.get(f'/api/samples/{result_id}/hits?type=amr').status_code == 409
    assert client.get(f'/api/samples/{result_id}').json()['hit_counts']['amr'] is None


@pytest.mark.parametrize('selected,missing', [('virulence', 'amr'), ('amr', 'virulence')])
def test_partial_zero_hit_run_does_not_generate_combined_result(client, monkeypatch, selected, missing):
    from nanopore_pipeline.pipeline import steps
    monkeypatch.setattr(steps.AlignmentStep, 'execute', lambda self, ctx: None)
    monkeypatch.setattr(steps.ClassificationStep, 'execute', lambda *a: pytest.fail('must not classify'))
    monkeypatch.setattr(steps.ReportingStep, 'execute', lambda *a: pytest.fail('must not report'))
    wid = client.post(f'/api/samples/{client.sample_ids[0]}/workflows').json()['workflow_id']
    body = {'assembler': 'none', 'run_virulence': selected == 'virulence',
            'run_amr': selected == 'amr'}
    assert client.post(f'/api/workflows/{wid}/run', json=body).status_code == 202
    state = wait_idle(client, wid)
    assert state['status'] == 'idle', state
    result = state['alignment']
    assert result[f'{selected}_hits'] == 0
    assert result[f'{missing}_hits'] is None
    assert result['report_path'] is None
    result_id = result['result_sample_id']
    assert client.get(f'/api/samples/{result_id}/classification').status_code == 409
    assert client.get(f'/api/samples/{result_id}/report').status_code == 409
    assert client.get(f'/api/samples/{result_id}/hits?type={missing}').status_code == 409
    detail = client.get(f'/api/samples/{result_id}').json()
    assert detail['hit_counts'][missing] is None
    assert detail['provenance']['staged_workflow']['status'] == 'complete'
    plan = detail['provenance']['staged_workflow']
    from config import settings
    assert plan['selected_assembler'] == 'none'
    assert plan['min_identity'] is None
    assert plan['effective_min_identity'] == settings.BLAST_MIN_IDENTITY
    assert plan['effective_min_coverage'] == settings.BLAST_MIN_GENE_COVERAGE


def test_result_sample_can_be_given_a_readable_name(client, monkeypatch):
    from nanopore_pipeline.api import staged_workflow
    monkeypatch.setattr(staged_workflow, '_workflows', {})
    sid = client.sample_ids[0]
    created = client.post(f'/api/samples/{sid}/workflows', json={'result_name': '  T4 —  MRSA252 '})
    assert created.status_code == 201
    wid = created.json()['workflow_id']
    assert staged_workflow._workflows[wid].context.config.sample_name == 'T4 — MRSA252'
    # Without a name the automatic name is kept.
    auto = client.post(f'/api/samples/{sid}/workflows', json={}).json()['workflow_id']
    assert staged_workflow._workflows[auto].context.config.sample_name.startswith(f'workflow_{sid}_')
    blank = client.post(f'/api/samples/{sid}/workflows', json={'result_name': '   '}).json()['workflow_id']
    assert staged_workflow._workflows[blank].context.config.sample_name.startswith(f'workflow_{sid}_')


def test_result_name_must_be_unique_and_safe(client, monkeypatch):
    from nanopore_pipeline.api import staged_workflow
    monkeypatch.setattr(staged_workflow, '_workflows', {})
    sid = client.sample_ids[0]
    assert client.post(f'/api/samples/{sid}/workflows', json={'result_name': 'T1 — E. coli O157:H7 Sakai'}).status_code == 201
    # A second workflow cannot take the same name.
    assert client.post(f'/api/samples/{sid}/workflows', json={'result_name': 'T1 — E. coli O157:H7 Sakai'}).status_code == 409
    for bad in ('../escape', 'a/b', 'a\\b', '<b>x</b>', '.hidden', 'x' * 101):
        response = client.post(f'/api/samples/{sid}/workflows', json={'result_name': bad})
        assert response.status_code == 422, bad
    # The name of an existing sample is taken as well.
    from nanopore_pipeline.api.routes import _session
    from nanopore_pipeline.models.database import Sample
    session = _session()
    try:
        existing = session.get(Sample, sid).sample_name
    finally:
        session.close()
    assert client.post(f'/api/samples/{sid}/workflows', json={'result_name': existing}).status_code == 409
