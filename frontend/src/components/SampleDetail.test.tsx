import { beforeEach, describe, expect, it, vi } from 'vitest';
import { render, screen, waitFor, within } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { SampleDetail } from './SampleDetail';
import {
  autoFlyePreviewFixture,
  classificationFixture,
  mixedPreviewFixture,
  jobFixture,
  sampleDetailFixture,
  maximumScoreClassificationFixture,
} from '../test/fixtures';

/**
 * The scientific property under test: the composite score is a plain additive sum on a
 * scale of 0 to 100. The weights add up to exactly 100, so nothing is capped, and the detail
 * view must present the score as a plain value (no lower-bound or capped wording) and must
 * surface the caveats the classifier attaches. Bands: Critical >= 42, High >= 30, Medium >= 15.
 *
 * Recharts reports zero width in jsdom, so chart geometry is not observable. These
 * assertions target the score text, the risk badge and the caveat list.
 */

const mockGetSample = vi.fn();
const mockGetClassification = vi.fn();
const mockGetHits = vi.fn();
const mockStartAnalysis = vi.fn();
const mockGetJob = vi.fn();
const mockGetAssemblyDecision = vi.fn();

vi.mock('../api/client', () => ({
  getSample: (id: number, signal?: AbortSignal) => mockGetSample(id, signal),
  getClassification: (id: number, signal?: AbortSignal) => mockGetClassification(id, signal),
  getHits: (id: number, type: string, signal?: AbortSignal) => mockGetHits(id, type, signal),
  startAnalysis: (...args: unknown[]) => mockStartAnalysis(...args),
  getJob: (...args: unknown[]) => mockGetJob(...args),
  getAssemblyDecision: (...args: unknown[]) => mockGetAssemblyDecision(...args),
  reportUrl: (id: number) => `/api/samples/${id}/report`,
  reportPageUrl: (id: number, page: string) => `/api/samples/${id}/report?format=html&page=${page}`,
  fetchReportFile: vi.fn(),
}));

describe('SampleDetail', () => {
  beforeEach(() => {
    mockGetSample.mockReset();
    mockGetClassification.mockReset();
    mockGetHits.mockReset();
    mockStartAnalysis.mockReset();
    mockGetJob.mockReset();
    mockGetAssemblyDecision.mockReset();
    mockGetSample.mockResolvedValue(sampleDetailFixture);
    mockGetHits.mockResolvedValue({ items: [], total: 0, limit: 50, offset: 0 });
    mockGetClassification.mockResolvedValue(classificationFixture);
    mockStartAnalysis.mockResolvedValue({ job_id: jobFixture.job_id, sample_id: 1, status: 'queued' });
    mockGetJob.mockResolvedValue(jobFixture);
  });

  it('shows a full-width progress bar while the sample loads (W2)', async () => {
    let finish: (value: unknown) => void = () => {};
    mockGetSample.mockImplementation(() => new Promise((resolve) => { finish = resolve; }));
    render(<SampleDetail sampleId={1} onAnalysisComplete={vi.fn()} />);
    const bar = screen.getByText('Loading sample…').closest('.loading');
    expect(bar).toHaveClass('loading--prominent');
    expect(screen.queryByText(/Not analysed/i)).not.toBeInTheDocument();
    finish(sampleDetailFixture);
    expect(await screen.findByRole('heading', { name: sampleDetailFixture.sample_name })).toBeInTheDocument();
    await waitFor(() => expect(screen.queryByText('Loading sample…')).not.toBeInTheDocument());
  });

  it('labels the file block "File details" and explains it (W3)', async () => {
    const user = userEvent.setup();
    render(<SampleDetail sampleId={1} onAnalysisComplete={vi.fn()} />);
    await user.click(await screen.findByText('File details'));
    expect(screen.getByText(/Where the input file is stored/)).toBeInTheDocument();
    expect(screen.getByText('File path')).toBeInTheDocument();
  });

  it('does not classify an uploaded sample before it has been analysed', async () => {
    mockGetSample.mockResolvedValue({ ...sampleDetailFixture, total_reads: 0, total_bases: 0, risk_level: null });
    render(<SampleDetail sampleId={1} onAnalysisComplete={vi.fn()} />);
    expect(await screen.findAllByText('Not calculated')).toHaveLength(5);
    expect(mockGetClassification).not.toHaveBeenCalled();
    expect(screen.queryByText(/Composite score: low \(/)).not.toBeInTheDocument();
  });

  it('shows an unsearched database explicitly and withholds combined classification for a partial result', async () => {
    mockGetSample.mockResolvedValue({ ...sampleDetailFixture,
      hit_counts: { virulence: 2, amr: null }, risk_level: null,
      provenance: { staged_workflow: { status: 'complete', run_virulence: true, run_amr: false,
        searched: 'input sequences', source_sample_id: 3 } } });
    render(<SampleDetail sampleId={1} onAnalysisComplete={vi.fn()} />);
    expect(await screen.findByText('Not searched')).toBeInTheDocument();
    expect(screen.getByText(/combined classification and report are unavailable/)).toBeInTheDocument();
    expect(screen.queryByRole('button', { name: 'Save report' })).not.toBeInTheDocument();
    expect(mockGetClassification).not.toHaveBeenCalled();
  });

  it('shows why a failed analysis has no results and never fetches a score or hits', async () => {
    mockGetSample.mockResolvedValue({ ...sampleDetailFixture,
      hit_counts: { virulence: null, amr: null }, risk_level: null,
      provenance: { failure: { stage: 'assembly', tool: 'Unicycler',
        message: 'miniasm built no assembly from the filtered reads.', source: 'Kaggle run, 31 Oct 2026' } } });
    render(<SampleDetail sampleId={1} onAnalysisComplete={vi.fn()} />);
    expect(await screen.findByText('Analysis failed at the assembly step (Unicycler)')).toBeInTheDocument();
    expect(screen.getByText('miniasm built no assembly from the filtered reads.')).toBeInTheDocument();
    expect(screen.getAllByText('Not analysed').length).toBeGreaterThan(0);
    expect(screen.queryByRole('link', { name: 'Previously saved report' })).not.toBeInTheDocument();
    expect(mockGetClassification).not.toHaveBeenCalled();
    expect(mockGetHits).not.toHaveBeenCalled();
  });

  it('shows durable workflow inputs and effective thresholds in provenance', async () => {
    mockGetSample.mockResolvedValue({ ...sampleDetailFixture,
      provenance: { staged_workflow: { status: 'complete', run_virulence: true, run_amr: true,
        searched: 'contigs', source_sample_id: 3, assembler: 'auto', selected_assembler: 'flye',
        min_identity: null, min_coverage: 75, effective_min_identity: 70, effective_min_coverage: 75 } } });
    const user = userEvent.setup();
    render(<SampleDetail sampleId={1} onAnalysisComplete={vi.fn()} />);
    await user.click(await screen.findByText('File details'));
    expect(screen.getByText('#3')).toBeInTheDocument();
    expect(screen.getByText('flye')).toBeInTheDocument();
    expect(screen.getByText('70% (default at run time)')).toBeInTheDocument();
    expect(screen.getByText('75%')).toBeInTheDocument();
    expect(screen.getByText('VFDB searched')).toBeInTheDocument();
    expect(screen.getByText('CARD searched')).toBeInTheDocument();
  });

  describe('automatic assembly selection', () => {
    async function chooseAuto(user: ReturnType<typeof userEvent.setup>): Promise<void> {
      render(<SampleDetail sampleId={1} onAnalysisComplete={vi.fn()} />);
      await user.selectOptions(screen.getByRole('combobox', { name: 'Assembly' }), 'auto');
    }

    it('requires a declared sample type before it previews or runs', async () => {
      const user = userEvent.setup();
      await chooseAuto(user);
      expect(screen.getByRole('button', { name: 'Analyse' })).toBeDisabled();
      expect(screen.getByText('Choose the sample type for automatic selection.')).toBeInTheDocument();
      expect(mockGetAssemblyDecision).not.toHaveBeenCalled();
    });

    it.each([
      ['', 'Enter the expected genome size of the isolate in Mb to estimate coverage.'],
      ['0.05', 'Genome size must be between 0.1 and 20 Mb for a single microbial isolate.'],
      ['25', 'Genome size must be between 0.1 and 20 Mb for a single microbial isolate.'],
    ])('blocks a single isolate with genome size %j', async (size, message) => {
      const user = userEvent.setup();
      await chooseAuto(user);
      await user.selectOptions(screen.getByRole('combobox', { name: 'Sample type' }), 'single_isolate');
      if (size !== '') {
        await user.type(screen.getByRole('spinbutton', { name: 'Expected genome size (Mb)' }), size);
      }
      expect(screen.getByText(message)).toBeInTheDocument();
      expect(screen.getByRole('button', { name: 'Analyse' })).toBeDisabled();
      expect(mockGetAssemblyDecision).not.toHaveBeenCalled();
    });

    it('previews the decision with its provisional basis, then sends the same inputs', async () => {
      mockGetAssemblyDecision.mockResolvedValue(autoFlyePreviewFixture);
      const user = userEvent.setup();
      await chooseAuto(user);
      await user.selectOptions(screen.getByRole('combobox', { name: 'Sample type' }), 'single_isolate');
      await user.type(screen.getByRole('spinbutton', { name: 'Expected genome size (Mb)' }), '5');

      const view = await screen.findByTestId('assembly-decision', {}, { timeout: 2000 });
      expect(mockGetAssemblyDecision).toHaveBeenLastCalledWith(1, 'single_isolate', 5_000_000, expect.anything());
      expect(within(view).getByText('Flye (isolate mode, --genome-size 5.0m)')).toBeInTheDocument();
      expect(within(view).getByText('Automatic, provisional rule')).toBeInTheDocument();
      expect(within(view).getByText(/estimate; depends on the genome size/)).toBeInTheDocument();
      expect(within(view).getByText(/Not validated on other species/)).toBeInTheDocument();
      expect(within(view).getByText(/not clinically validated/)).toBeInTheDocument();

      const analyse = screen.getByRole('button', { name: 'Analyse' });
      expect(analyse).toBeEnabled();
      await user.click(analyse);
      await waitFor(() => {
        expect(mockStartAnalysis).toHaveBeenCalledWith(1, {
          tool: 'blastn',
          assembler: 'auto',
          min_identity: 70,
          min_coverage: 60,
          run_virulence: true,
          run_amr: true,
          sample_composition: 'single_isolate',
          genome_size_bp: 5_000_000,
        });
      });
    });

    it('explains the mixed or unknown behaviour and sends no genome size', async () => {
      mockGetAssemblyDecision.mockResolvedValue(mixedPreviewFixture);
      const user = userEvent.setup();
      await chooseAuto(user);
      await user.selectOptions(screen.getByRole('combobox', { name: 'Sample type' }), 'mixed_or_unknown');
      expect(screen.queryByRole('spinbutton', { name: 'Expected genome size (Mb)' })).not.toBeInTheDocument();

      const view = await screen.findByTestId('assembly-decision', {}, { timeout: 2000 });
      expect(mockGetAssemblyDecision).toHaveBeenLastCalledWith(1, 'mixed_or_unknown', null, expect.anything());
      expect(within(view).getByText('No assembly (input searched directly)')).toBeInTheDocument();
      expect(within(view).getByText('Not estimable without a single genome size')).toBeInTheDocument();
      expect(within(view).getByText(/not evidence that assembly would fail or that the sample is mixed/)).toBeInTheDocument();

      await user.click(screen.getByRole('button', { name: 'Analyse' }));
      await waitFor(() => {
        expect(mockStartAnalysis).toHaveBeenCalledWith(1, {
          tool: 'blastn',
          assembler: 'auto',
          min_identity: 70,
          min_coverage: 60,
          run_virulence: true,
          run_amr: true,
          sample_composition: 'mixed_or_unknown',
        });
      });
    });

    it('blocks the run when the chosen assembler is not installed', async () => {
      mockGetAssemblyDecision.mockResolvedValue({
        ...autoFlyePreviewFixture,
        selected: 'unicycler',
        flye_mode: null,
        flye_genome_size: null,
        selected_tool_available: false,
      });
      const user = userEvent.setup();
      await chooseAuto(user);
      await user.selectOptions(screen.getByRole('combobox', { name: 'Sample type' }), 'single_isolate');
      await user.type(screen.getByRole('spinbutton', { name: 'Expected genome size (Mb)' }), '5');
      expect(await screen.findByRole('alert', {}, { timeout: 2000 })).toHaveTextContent(
        'Unicycler is not installed on the server',
      );
      expect(screen.getByRole('button', { name: 'Analyse' })).toBeDisabled();
    });

    it('blocks the run when the decision cannot be computed', async () => {
      mockGetAssemblyDecision.mockRejectedValue(new Error('server parse failed'));
      const user = userEvent.setup();
      await chooseAuto(user);
      await user.selectOptions(screen.getByRole('combobox', { name: 'Sample type' }), 'mixed_or_unknown');
      expect(
        await screen.findByText('Could not compute the automatic decision', {}, { timeout: 2000 }),
      ).toBeInTheDocument();
      expect(screen.getByRole('button', { name: 'Analyse' })).toBeDisabled();
      expect(mockStartAnalysis).not.toHaveBeenCalled();
    });

    it('shows the job decision and hides the assembly stage when auto chose none', async () => {
      mockGetAssemblyDecision.mockResolvedValue(mixedPreviewFixture);
      mockGetJob.mockResolvedValue({ ...jobFixture, assembly: mixedPreviewFixture });
      const user = userEvent.setup();
      await chooseAuto(user);
      await user.selectOptions(screen.getByRole('combobox', { name: 'Sample type' }), 'mixed_or_unknown');
      await screen.findByTestId('assembly-decision', {}, { timeout: 2000 });
      await user.click(screen.getByRole('button', { name: 'Analyse' }));
      const progress = await screen.findByTestId('job-progress');
      expect(within(within(progress).getByRole('list')).queryByText('Assembly')).not.toBeInTheDocument();
      expect(within(progress).getByTestId('assembly-decision')).toHaveTextContent('No assembly');
    });

    it('shows the decision recorded for the last completed analysis', async () => {
      mockGetSample.mockResolvedValue({
        ...sampleDetailFixture,
        assembly_decision: {
          ...autoFlyePreviewFixture,
          outcome: {
            status: 'flye_success',
            searched: 'contigs',
            contigs: 3,
            n50: 1_200_000,
            total_bases: 5_100_000,
            error: null,
          },
        },
      });
      render(<SampleDetail sampleId={1} onAnalysisComplete={vi.fn()} />);
      expect(
        await screen.findByText(/Last recorded assembly decision \(may predate the latest attempt\): flye \(automatic, provisional\)/),
      ).toBeInTheDocument();
      expect(screen.getByText(/contigs \(3 contigs, N50/)).toBeInTheDocument();
    });
  });

  describe('alignment defaults', () => {
    it('defaults the minimum identity to 70 %, the value used in the thesis (BLAST_MIN_IDENTITY)', async () => {
      render(<SampleDetail sampleId={1} onAnalysisComplete={vi.fn()} />);
      await screen.findByRole('button', { name: 'Analyse' });
      expect(screen.getByRole('spinbutton', { name: 'Min identity %', hidden: true })).toHaveValue(70);
    });
  });

  describe('assembly selection', () => {
    it.each(['none', 'flye', 'unicycler'])('sends the selected %s assembly choice', async (assembler) => {
      const user = userEvent.setup();
      render(<SampleDetail sampleId={1} onAnalysisComplete={vi.fn()} />);
      const selector = screen.getByRole('combobox', { name: 'Assembly' });
      expect(selector).toHaveValue('none');
      if (assembler !== 'none') {
        await user.selectOptions(selector, assembler);
      }
      await user.click(screen.getByRole('button', { name: 'Analyse' }));
      await waitFor(() => {
        expect(mockStartAnalysis).toHaveBeenCalledWith(1, {
          tool: 'blastn',
          assembler,
          min_identity: 70,
          min_coverage: 60,
          run_virulence: true,
          run_amr: true,
        });
      });
      const progress = await screen.findByTestId('job-progress');
      const stages = within(progress).getByRole('list');
      if (assembler === 'none') {
        expect(within(stages).queryByText('Assembly')).not.toBeInTheDocument();
      } else {
        expect(within(stages).getByText('Assembly')).toBeInTheDocument();
      }
      expect(within(stages).getByText('Alignment - CARD (resistance)')).toHaveClass('job__stage--active');
    });

    it('keeps the submitted configuration fixed while the assembly job is running', async () => {
      mockGetJob.mockResolvedValue({ ...jobFixture, stage: 'assembly' });
      const user = userEvent.setup();
      render(<SampleDetail sampleId={1} onAnalysisComplete={vi.fn()} />);
      const selector = screen.getByRole('combobox', { name: 'Assembly' });
      await user.selectOptions(selector, 'flye');
      await user.click(screen.getByRole('button', { name: 'Analyse' }));
      await screen.findByTestId('job-progress');
      expect(selector).toHaveValue('flye');
      expect(selector).toBeDisabled();
      expect(screen.getByRole('combobox', { name: 'Aligner' })).toBeDisabled();
      expect(screen.getByRole('spinbutton', { name: 'Min identity %' })).toBeDisabled();
      expect(screen.getByRole('spinbutton', { name: 'Min coverage %' })).toBeDisabled();
      expect(screen.getByRole('checkbox', { name: 'VFDB virulence' })).toBeDisabled();
      expect(screen.getByRole('checkbox', { name: 'CARD resistance' })).toBeDisabled();
      expect(screen.getByRole('button', { name: 'Running…' })).toBeDisabled();
      expect(screen.getByRole('progressbar')).toHaveAttribute('aria-valuetext', '60% — Assembly');
    });

    it('prevents configuration changes and duplicate submission before the API accepts the job', async () => {
      mockStartAnalysis.mockReturnValue(new Promise(() => {}));
      const user = userEvent.setup();
      render(<SampleDetail sampleId={1} onAnalysisComplete={vi.fn()} />);
      await user.selectOptions(screen.getByRole('combobox', { name: 'Assembly' }), 'unicycler');
      await user.click(screen.getByRole('button', { name: 'Analyse' }));
      expect(screen.getByRole('combobox', { name: 'Assembly' })).toBeDisabled();
      expect(screen.getByRole('combobox', { name: 'Aligner' })).toBeDisabled();
      expect(screen.getByRole('button', { name: 'Running…' })).toBeDisabled();
      expect(mockStartAnalysis).toHaveBeenCalledTimes(1);
      expect(mockGetJob).not.toHaveBeenCalled();
    });
  });

  describe('the composite score', () => {
    it('presents the score as a plain whole number out of 100', async () => {
      mockGetClassification.mockResolvedValue(classificationFixture);
      render(<SampleDetail sampleId={1} onAnalysisComplete={vi.fn()} />);
      const score = await screen.findByText(/\/ 100/);
      expect(score.textContent).toContain('Composite score: high');
      expect(score.textContent).toContain('37 / 100');
      expect(score.textContent).not.toMatch(/capped|lower bound|saturat|\u2265/i);
    });

    it('presents the maximum score of 100 as a plain value, not as a capped one', async () => {
      mockGetClassification.mockResolvedValue(maximumScoreClassificationFixture);
      render(<SampleDetail sampleId={1} onAnalysisComplete={vi.fn()} />);
      const score = await screen.findByText(/\/ 100/);
      expect(score.textContent).toContain('Composite score: critical');
      expect(score.textContent).toContain('100 / 100');
      expect(score.textContent).not.toMatch(/capped|lower bound|saturat/i);
      expect(document.querySelector('[data-saturated]')).toBeNull();
    });

    it('renders every caveat the classifier attached', async () => {
      mockGetClassification.mockResolvedValue(classificationFixture);
      render(<SampleDetail sampleId={1} onAnalysisComplete={vi.fn()} />);
      await waitFor(() => {
        expect(mockGetClassification).toHaveBeenCalled();
      });
      for (const caveat of classificationFixture.caveats) {
        expect(await screen.findByText(caveat)).toBeTruthy();
      }
    });
  });
});
