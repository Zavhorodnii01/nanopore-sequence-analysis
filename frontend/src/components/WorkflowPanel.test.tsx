import { beforeEach, describe, expect, it, vi } from 'vitest';
import { render, screen, waitFor } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { WorkflowPanel } from './WorkflowPanel';
import { autoFlyePreviewFixture } from '../test/fixtures';

const api = vi.hoisted(() => ({ create: vi.fn(), get: vi.fn(), stage: vi.fn(), run: vi.fn(), preview: vi.fn() }));
vi.mock('../api/client', () => ({
  createWorkflow: (...args: unknown[]) => api.create(...args),
  getWorkflow: (...args: unknown[]) => api.get(...args),
  startWorkflowStage: (...args: unknown[]) => api.stage(...args),
  runWorkflow: (...args: unknown[]) => api.run(...args),
  getWorkflowAssemblyDecision: (...args: unknown[]) => api.preview(...args),
  reportUrl: (id: number) => `/api/samples/${id}/report`,
  fetchReportFile: vi.fn(),
}));
const empty = { workflow_id: 'wf1', sample_id: 1, status: 'idle', stage: null, error: null, statistics: null, assembly: null, alignment: null };
const withStats = { ...empty, stage: 'statistics', statistics: { total_records: 4, total_bases: 8000, mean_length: 2000, n50: 2200, mean_gc_content: 50, detected_format: 'fasta', mean_quality: null } };
const decision = { requested: 'none', selected: 'none', decided_by: 'user', sample_composition: null, genome_size_bp: null, estimated_coverage: null, assembler_input_bases: null, min_read_length: 1000, reason: 'chosen by user', thresholds: null, provisional: false, threshold_basis: null, flye_mode: null, flye_genome_size: null, outcome: { status: 'skipped', searched: 'input sequences', contigs: null, n50: null, total_bases: null, error: null } };
const withAssembly = { ...withStats, stage: 'assembly', assembly: decision };

describe('WorkflowPanel', () => {
  beforeEach(() => { sessionStorage.clear(); vi.clearAllMocks(); api.create.mockResolvedValue(empty); api.get.mockResolvedValue(empty); });
  it('runs statistics before assembly and carries the result through to alignment', async () => {
    const user = userEvent.setup();
    api.stage.mockImplementation(async (_id: string, stage: string) => {
      if (stage === 'assembly') { api.get.mockResolvedValue(withAssembly); return withAssembly; }
      return withStats;
    });
    api.get.mockResolvedValue(withStats);
    render(<WorkflowPanel sampleId={1} onResult={vi.fn()} />);
    expect(screen.getByRole('button', { name: 'Run assembly step' })).toBeDisabled();
    await user.click(screen.getByRole('button', { name: 'Run read statistics' }));
    expect(await screen.findByText(/4 sequences/)).toBeInTheDocument();
    await user.click(screen.getByRole('button', { name: 'Run assembly step' }));
    await waitFor(() => expect(api.stage).toHaveBeenCalledWith('wf1', 'assembly', { assembler: 'none' }));
    await waitFor(() => expect(screen.getByRole('button', { name: 'Run BLASTN alignment' })).toBeEnabled());
  });
  it('shows a refused request in the step whose button was pressed', async () => {
    const user = userEvent.setup();
    api.create.mockRejectedValue(new Error('The input file of this sample is not on this computer.'));
    render(<WorkflowPanel sampleId={1} onResult={vi.fn()} />);
    await user.click(screen.getByRole('button', { name: 'Run read statistics' }));
    const notice = await screen.findByRole('alert');
    expect(notice).toHaveTextContent('The input file of this sample is not on this computer.');
    expect(notice.closest('.workflow__step')).toHaveTextContent('1. Read statistics');
    expect(screen.getAllByRole('alert')).toHaveLength(1);
    await user.click(screen.getByRole('button', { name: 'Run all three steps' }));
    await waitFor(() => expect(screen.getByRole('alert').closest('.workflow__step')).toBeNull());
  });
  it('starts a single server-owned continuous workflow with chosen options', async () => {
    const user = userEvent.setup();
    api.run.mockResolvedValue({ ...empty, status: 'running', stage: 'statistics' });
    api.get.mockResolvedValue({ ...empty, status: 'running', stage: 'statistics' });
    render(<WorkflowPanel sampleId={1} onResult={vi.fn()} />);
    await user.selectOptions(screen.getByLabelText('Assembly method for step 2'), 'unicycler');
    await user.click(screen.getByLabelText('CARD — resistance genes'));
    await user.click(screen.getByRole('button', { name: 'Run all three steps' }));
    await waitFor(() => expect(api.run).toHaveBeenCalledWith('wf1', expect.objectContaining({ assembler: 'unicycler', run_virulence: true, run_amr: false })));
  });
  it('shows a progress bar under "Run read statistics" until the statistics arrive (W7)', async () => {
    const user = userEvent.setup();
    let finish: (value: unknown) => void = () => {};
    api.stage.mockImplementation(() => new Promise((resolve) => { finish = resolve; }));
    render(<WorkflowPanel sampleId={1} onResult={vi.fn()} />);
    await user.click(screen.getByRole('button', { name: 'Run read statistics' }));
    expect(await screen.findByText('Calculating read statistics…')).toBeInTheDocument();
    expect(screen.queryByText('Not yet calculated in this workflow.')).not.toBeInTheDocument();
    api.get.mockResolvedValue(withStats);
    finish(withStats);
    expect(await screen.findByText(/4 sequences/)).toBeInTheDocument();
    expect(screen.queryByText('Calculating read statistics…')).not.toBeInTheDocument();
  });
  it('defaults the minimum identity to 70 %, the value used in the thesis (BLAST_MIN_IDENTITY)', () => {
    render(<WorkflowPanel sampleId={1} onResult={vi.fn()} />);
    expect(screen.getByLabelText('Minimum identity (%)')).toHaveValue(70);
  });
  it('passes the chosen result name to the server', async () => {
    const user = userEvent.setup();
    api.run.mockResolvedValue({ ...empty, status: 'running', stage: 'statistics' });
    api.get.mockResolvedValue({ ...empty, status: 'running', stage: 'statistics' });
    render(<WorkflowPanel sampleId={1} onResult={vi.fn()} />);
    await user.type(screen.getByLabelText('Name of the result sample (optional)'), '  T4 \u2014 MRSA252 ');
    await user.click(screen.getByRole('button', { name: 'Run all three steps' }));
    await waitFor(() => expect(api.create).toHaveBeenLastCalledWith(1, 'T4 \u2014 MRSA252'));
  });
  it('lets the server name the result sample when the name is left empty', async () => {
    const user = userEvent.setup();
    api.run.mockResolvedValue({ ...empty, status: 'running', stage: 'statistics' });
    api.get.mockResolvedValue({ ...empty, status: 'running', stage: 'statistics' });
    render(<WorkflowPanel sampleId={1} onResult={vi.fn()} />);
    await user.click(screen.getByRole('button', { name: 'Run all three steps' }));
    await waitFor(() => expect(api.create).toHaveBeenLastCalledWith(1, undefined));
  });
  it('collapses the empty step forms of a result sample and lets the user open them', async () => {
    const user = userEvent.setup();
    const { container } = render(<WorkflowPanel sampleId={5} onResult={vi.fn()} collapsedByDefault />);
    const details = container.querySelector('details') as HTMLDetailsElement;
    expect(details.open).toBe(false);
    expect(screen.getByRole('heading', { name: 'Analysis steps' })).toBeInTheDocument();
    await user.click(screen.getByRole('heading', { name: 'Analysis steps' }));
    expect(details.open).toBe(true);
  });
  it('names the steps a new analysis when the sample already has results', async () => {
    const user = userEvent.setup();
    const { container } = render(<WorkflowPanel sampleId={5} onResult={vi.fn()} collapsedByDefault hasResults />);
    expect((container.querySelector('details') as HTMLDetailsElement).open).toBe(false);
    await user.click(screen.getByRole('heading', { name: 'Run a new analysis of this file' }));
    expect(screen.getByText(/This sample already has results/)).toBeInTheDocument();
    expect(screen.queryByText('Not yet calculated in this workflow.')).not.toBeInTheDocument();
    expect(screen.getByText(/Not run in this new analysis/)).toBeInTheDocument();
  });
  it('keeps the steps open for a source sample', () => {
    const { container } = render(<WorkflowPanel sampleId={5} onResult={vi.fn()} />);
    expect((container.querySelector('details') as HTMLDetailsElement).open).toBe(true);
  });
  it('does not display a previous sample workflow after changing samples', async () => {
    sessionStorage.setItem('nanopore-workflow-1', 'wf1');
    api.get.mockResolvedValue(withStats);
    const { rerender } = render(<WorkflowPanel key={1} sampleId={1} onResult={vi.fn()} />);
    expect(await screen.findByText(/4 sequences/)).toBeInTheDocument();
    rerender(<WorkflowPanel key={2} sampleId={2} onResult={vi.fn()} />);
    expect(screen.queryByText(/4 sequences/)).not.toBeInTheDocument();
    expect(screen.getByRole('button', { name: 'Run assembly step' })).toBeDisabled();
  });
  it('blocks an unavailable automatically recommended assembler', async () => {
    sessionStorage.setItem('nanopore-workflow-1', 'wf1');
    api.get.mockResolvedValue(withStats);
    api.preview.mockResolvedValue({ ...autoFlyePreviewFixture, selected_tool_available: false });
    const user = userEvent.setup();
    render(<WorkflowPanel sampleId={1} onResult={vi.fn()} />);
    await screen.findByText(/4 sequences/);
    await user.selectOptions(screen.getByLabelText('Assembly method for step 2'), 'auto');
    await user.selectOptions(screen.getByLabelText('Sample type for automatic selection'), 'single_isolate');
    await user.type(screen.getByLabelText('Expected genome size for step 2 (Mb)'), '5');
    expect(await screen.findByText(/recommended assembler is not available/)).toBeInTheDocument();
    expect(screen.getByRole('button', { name: 'Run assembly step' })).toBeDisabled();
  });
  it('does not preview a completed assembly when returning to a workflow and allows a new run', async () => {
    sessionStorage.setItem('nanopore-workflow-1', 'wf1');
    api.get.mockResolvedValue(withAssembly);
    api.run.mockResolvedValue({ ...empty, status: 'running', stage: 'statistics' });
    const user = userEvent.setup();
    render(<WorkflowPanel sampleId={1} onResult={vi.fn()} />);
    expect(await screen.findByText('Assembly decision and outcome')).toBeInTheDocument();
    await user.selectOptions(screen.getByLabelText('Assembly method for step 2'), 'auto');
    await user.selectOptions(screen.getByLabelText('Sample type for automatic selection'), 'mixed_or_unknown');
    await new Promise((resolve) => setTimeout(resolve, 500));
    expect(api.preview).not.toHaveBeenCalled();
    expect(screen.queryByText('Could not preview the recommendation')).not.toBeInTheDocument();
    expect(screen.getByRole('button', { name: 'Run all three steps' })).toBeEnabled();
    await user.click(screen.getByRole('button', { name: 'Run all three steps' }));
    await waitFor(() => expect(api.run).toHaveBeenCalledWith('wf1', expect.objectContaining({ assembler: 'auto', sample_composition: 'mixed_or_unknown' })));
  });
  it('does not claim zero hits or show a combined report for an unsearched database', async () => {
    sessionStorage.setItem('nanopore-workflow-1', 'wf1');
    api.get.mockResolvedValue({ ...withAssembly, alignment: { result_sample_id: 23,
      searched: 'input sequences', virulence_hits: 2, amr_hits: null, report_path: null,
      notice: 'CARD was not searched.' } });
    render(<WorkflowPanel sampleId={1} onResult={vi.fn()} />);
    expect(await screen.findByText(/CARD hits: Not searched/)).toBeInTheDocument();
    expect(screen.getByText('CARD was not searched.')).toBeInTheDocument();
    expect(screen.queryByRole('button', { name: 'Open result sample' })).not.toBeInTheDocument();
    expect(screen.queryByRole('button', { name: 'Save report' })).not.toBeInTheDocument();
  });
});

describe('WorkflowPanel assembly settings', () => {
  beforeEach(() => { sessionStorage.clear(); vi.clearAllMocks(); api.create.mockResolvedValue(empty); api.get.mockResolvedValue(empty); });
  it('sends the default Flye settings with a manual Flye run', async () => {
    const user = userEvent.setup();
    api.run.mockResolvedValue({ ...empty, status: 'running', stage: 'statistics' });
    api.get.mockResolvedValue({ ...empty, status: 'running', stage: 'statistics' });
    render(<WorkflowPanel sampleId={1} onResult={vi.fn()} />);
    await user.selectOptions(screen.getByLabelText('Assembly method for step 2'), 'flye');
    await user.selectOptions(screen.getByLabelText('Read type'), 'nano-hq');
    await user.click(screen.getByRole('button', { name: 'Run all three steps' }));
    await waitFor(() => expect(api.run).toHaveBeenCalledWith('wf1', expect.objectContaining({
      assembler: 'flye', min_read_length: 1000,
      flye: { read_type: 'nano-hq', mode: 'metagenome', min_overlap: 1000, iterations: 1 },
    })));
  });
  it('shows the extra read statistics', async () => {
    const stats = { ...withStats.statistics, median_length: 1500, min_length: 300, max_length: 9000,
      expected_error_rate: null, length_breakdown: [{ min_length: 1000, reads: 3, bases: 7000 }] };
    api.get.mockResolvedValue({ ...withStats, statistics: stats });
    sessionStorage.setItem('nanopore-workflow-1', 'wf1');
    render(<WorkflowPanel sampleId={1} onResult={vi.fn()} />);
    expect(await screen.findByText(/Median length 1,500 bp/)).toBeInTheDocument();
    expect(screen.getByText(/FASTA input carries no quality scores/)).toBeInTheDocument();
    expect(screen.getByText('3 (75.0%)')).toBeInTheDocument();
  });
});
