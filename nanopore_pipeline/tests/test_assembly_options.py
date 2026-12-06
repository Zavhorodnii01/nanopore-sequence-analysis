"""User-adjustable assembly settings and the extra read statistics of the website workflow.

The central guarantee: a run that changes no setting reproduces the configuration used in
the thesis evaluation exactly (same Flye command, same read filter).
"""
from pathlib import Path

import pytest

from config import settings
from nanopore_pipeline.assembly.flye_wrapper import AssemblyResult, FlyeAssembler
from nanopore_pipeline.assembly.selector import AssemblerChoice, decision_record, summarise_decision
from nanopore_pipeline.assembly.unicycler_wrapper import UnicyclerAssembler
from nanopore_pipeline.api.staged_workflow import AssemblyRequest, FlyeOptions, _assemblers
from nanopore_pipeline.tests.test_api_contract import client  # noqa: F401
from nanopore_pipeline.tests.test_staged_workflow import wait_idle
from nanopore_pipeline.utils.sequence_io import compute_stats, length_breakdown

READS, OUT = Path('reads.fasta'), Path('out')


def evaluated_command(flye: FlyeAssembler) -> list[str]:
    """The Flye command exactly as the evaluated version of the wrapper built it."""
    return [flye._flye_binary(), '--nano-raw', str(READS), '--out-dir', str(OUT),
            '--genome-size', '5m', '--min-overlap', '1000', '--iterations', '1',
            '--threads', str(flye.threads), '--meta']


# ── Defaults reproduce the evaluated configuration ─────────────────────────

def test_default_flye_command_is_the_evaluated_command():
    flye = FlyeAssembler()
    assert flye.command(READS, OUT) == evaluated_command(flye)
    assert flye.min_read_length == 1000


def test_request_without_options_builds_the_evaluated_assemblers():
    for body in ({'assembler': 'flye'}, {'assembler': 'flye', 'flye': {}}):
        flye, _ = _assemblers(AssemblyRequest(**body))
        assert flye.command(READS, OUT) == evaluated_command(flye)
        assert flye.min_read_length == settings.ASSEMBLY_MIN_READ_LENGTH
    _, unicycler = _assemblers(AssemblyRequest(assembler='unicycler'))
    assert unicycler.min_read_length == settings.ASSEMBLY_MIN_READ_LENGTH
    assert unicycler.mode == 'normal'


def test_default_decision_record_is_unchanged_for_manual_flye():
    record = decision_record('flye', flye_settings=FlyeAssembler().settings_record(),
                             min_read_length=1000)
    assert record == decision_record('flye')
    assert (record['flye_mode'], record['flye_genome_size']) == ('metagenome', '5m')
    assert (record['flye_read_type'], record['flye_min_overlap'], record['flye_iterations']) == (
        'nano-raw', 1000, 1)
    assert record['min_read_length'] == 1000 and record['notes'] == []


# ── Changed settings reach the Flye command ────────────────────────────────

def test_changed_flye_options_reach_the_command():
    request = AssemblyRequest(assembler='flye', min_read_length=2000, flye=FlyeOptions(
        read_type='nano-hq', mode='isolate', genome_size_bp=2_900_000, min_overlap=3000,
        iterations=2))
    flye, _ = _assemblers(request)
    cmd = flye.command(READS, OUT)
    assert cmd[1:3] == ['--nano-hq', str(READS)]
    assert cmd[cmd.index('--genome-size') + 1] == '2.9m'
    assert cmd[cmd.index('--min-overlap') + 1] == '3000'
    assert cmd[cmd.index('--iterations') + 1] == '2'
    assert '--meta' not in cmd
    assert flye.min_read_length == 2000


def test_null_min_overlap_lets_flye_choose():
    flye, _ = _assemblers(AssemblyRequest(assembler='flye', flye={'min_overlap': None}))
    assert '--min-overlap' not in flye.command(READS, OUT)
    assert flye.settings_record()['min_overlap'] is None
    text = summarise_decision(decision_record('flye', flye_settings=flye.settings_record()))
    assert 'minimum overlap chosen by Flye' in text


def test_unicycler_read_filter_is_applied():
    _, unicycler = _assemblers(AssemblyRequest(assembler='unicycler', min_read_length=500))
    assert unicycler.min_read_length == 500


def test_unknown_flye_read_type_is_rejected_by_the_wrapper():
    with pytest.raises(ValueError):
        FlyeAssembler(read_type='pacbio-hifi')


# ── Cautions recorded with the decision ────────────────────────────────────

def test_filter_below_flye_minimum_overlap_is_explained():
    settings_record = FlyeAssembler(min_read_length=500).settings_record()
    record = decision_record('flye', flye_settings=settings_record, min_read_length=500)
    assert record['min_read_length'] == 500
    assert any('cannot overlap' in note for note in record['notes'])


def test_unicycler_note_only_for_a_manual_choice():
    assert any('single bacterial isolate' in n for n in decision_record('unicycler')['notes'])
    choice = AssemblerChoice('unicycler', 30.0, 'coverage 30x', 90_000_000)
    assert decision_record('auto', choice, sample_composition='single_isolate',
                           genome_size_bp=3_000_000)['notes'] == []


# ── Request validation ─────────────────────────────────────────────────────

@pytest.mark.parametrize('body', [
    {'assembler': 'unicycler', 'flye': {'mode': 'isolate'}},          # Flye options without Flye
    {'assembler': 'none', 'min_read_length': 500},                     # filter without assembly
    {'assembler': 'auto', 'sample_composition': 'mixed_or_unknown', 'min_read_length': 500},
    {'assembler': 'flye', 'min_read_length': 750},                     # not an offered value
    {'assembler': 'flye', 'flye': {'min_overlap': 500}},               # below Flye's floor
    {'assembler': 'flye', 'flye': {'iterations': 11}},                 # above Flye's maximum
    {'assembler': 'flye', 'flye': {'read_type': 'pacbio-raw'}},        # not a Nanopore type
    {'assembler': 'flye', 'flye': {'genome_size_bp': 50_000}},         # below 0.1 Mb
    {'assembler': 'flye', 'flye': {'polish': True}},                   # unknown field
])
def test_invalid_assembly_options_are_rejected(client, body):
    wid = client.post(f'/api/samples/{client.sample_ids[0]}/workflows', json={}).json()['workflow_id']
    response = client.post(f'/api/workflows/{wid}/assembly', json=body)
    assert response.status_code == 422, response.text


def test_workflow_runs_flye_with_the_requested_settings(client, monkeypatch, tmp_path):
    from nanopore_pipeline.api import routes
    monkeypatch.setattr(routes, '_assembler_available', lambda _: True)
    contig = tmp_path / 'assembly.fasta'
    contig.write_text('>c\nACGTACGT\n')
    used = {}

    def assemble(self, input_fasta, output_dir, sample_name):
        used['settings'] = self.settings_record()
        used['command'] = self.command(Path('filtered.fasta'), Path(output_dir))
        return AssemblyResult(success=True, contig_path=contig, contigs=1, n50=8, total_bases=8,
                              mean_contig_length=8.0)
    monkeypatch.setattr(FlyeAssembler, 'assemble', assemble)

    wid = client.post(f'/api/samples/{client.sample_ids[0]}/workflows', json={}).json()['workflow_id']
    assert client.post(f'/api/workflows/{wid}/statistics').status_code == 202
    wait_idle(client, wid)
    body = {'assembler': 'flye', 'min_read_length': 500,
            'flye': {'read_type': 'nano-hq', 'mode': 'isolate', 'min_overlap': None, 'iterations': 2}}
    assert client.post(f'/api/workflows/{wid}/assembly', json=body).status_code == 202
    state = wait_idle(client, wid)
    assert state['status'] == 'idle', state
    assert used['settings'] == {'read_type': 'nano-hq', 'mode': 'isolate', 'genome_size': '5m',
                                'min_overlap': None, 'iterations': 2, 'min_read_length': 500}
    assert '--meta' not in used['command'] and '--min-overlap' not in used['command']
    decision = state['assembly']
    assert (decision['flye_read_type'], decision['flye_mode'], decision['flye_min_overlap'],
            decision['flye_iterations'], decision['min_read_length']) == (
        'nano-hq', 'isolate', None, 2, 500)
    assert any('cannot overlap' in note for note in decision['notes'])


# ── Read statistics ────────────────────────────────────────────────────────

def test_expected_error_rate_from_fastq_quality(tmp_path):
    fastq = tmp_path / 'reads.fastq'
    # Q40 ('I') = 1 error in 10,000 bases, Q10 ('+') = 1 in 10.
    fastq.write_text('@a\nACGTACGTAC\n+\nIIIIIIIIII\n@b\nACGTACGTAC\n+\n++++++++++\n')
    stats = compute_stats(fastq)
    assert stats.expected_error_rate == pytest.approx((0.0001 + 0.1) / 2)
    # The arithmetic mean Phred (25) would suggest about 0.3 % error, far too optimistic.
    assert stats.mean_quality == pytest.approx(25)


def test_fasta_has_no_quality_based_estimate(tmp_path):
    fasta = tmp_path / 'reads.fasta'
    fasta.write_text('>a\nACGT\n')
    assert compute_stats(fasta).expected_error_rate is None


def test_length_breakdown_counts_reads_and_bases_kept():
    rows = length_breakdown([400, 600, 1000, 1500, 6000])
    assert rows == [
        {'min_length': 500, 'reads': 4, 'bases': 9100},
        {'min_length': 1000, 'reads': 3, 'bases': 8500},
        {'min_length': 2000, 'reads': 1, 'bases': 6000},
        {'min_length': 5000, 'reads': 1, 'bases': 6000},
    ]
    assert [row['min_length'] for row in rows] == list(settings.ASSEMBLY_READ_LENGTH_CHOICES)


def test_workflow_statistics_include_the_new_fields(client):
    wid = client.post(f'/api/samples/{client.sample_ids[0]}/workflows', json={}).json()['workflow_id']
    assert client.post(f'/api/workflows/{wid}/statistics').status_code == 202
    stats = wait_idle(client, wid)['statistics']
    assert 'expected_error_rate' in stats
    assert [row['min_length'] for row in stats['length_breakdown']] == list(
        settings.ASSEMBLY_READ_LENGTH_CHOICES)
    assert {'median_length', 'max_length'} <= set(stats)


# ── Assembly paths ─────────────────────────────────────────────────────────

def test_assembly_paths_have_no_spaces_for_named_runs():
    from nanopore_pipeline.pipeline.steps import assembly_file_name
    import re
    for name in ('T4 — MRSA252', 'T5 Flye isolate 2.9 Mb', '...'):
        assert re.fullmatch(r'[A-Za-z0-9._-]+', assembly_file_name(name))
    assert assembly_file_name('T5 Flye isolate 2.9 Mb').startswith('T5_Flye_isolate_2.9_Mb_')
    # Automatic names, as used in the evaluation, are unchanged.
    assert assembly_file_name('workflow_3_ab12cd') == 'workflow_3_ab12cd'
    assert assembly_file_name('test2_simulated_ecoli') == 'test2_simulated_ecoli'


def test_different_names_never_share_an_assembly_folder():
    from nanopore_pipeline.pipeline.steps import assembly_file_name
    names = ['T4 — MRSA252', 'T4 MRSA252', 'T4_MRSA252', 'T4  MRSA252', 'T4: MRSA252']
    assert len({assembly_file_name(n) for n in names}) == len(names)
