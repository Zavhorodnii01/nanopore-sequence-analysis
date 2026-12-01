import { beforeEach, describe, expect, it, vi } from 'vitest';
import { render, screen, waitFor, within } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { SampleDetail } from './SampleDetail';
import {
  classificationFixture,
  jobFixture,
  sampleDetailFixture,
  saturatedClassificationFixture,
} from '../test/fixtures';

/**
 * The scientific property under test: the composite score is an additive sum capped at
 * [0, 100], but the attainable sum is 165. Any sample detecting the high-weight
 * virulence categories therefore reaches the ceiling, and two saturated samples with
 * different underlying sums both report 100 (F34). Presenting that ceiling as a plain
 * measurement would assert an equality the model does not support, so the detail view
 * must mark a saturated score as a lower bound and must surface the caveats the
 * classifier attaches.
 *
 * Recharts reports zero width in jsdom, so chart geometry is not observable. These
 * assertions target the score text, the risk badge and the caveat list — the disclosure
 * is visible in all three.
 */

const mockGetSample = vi.fn();
const mockGetClassification = vi.fn();
const mockGetHits = vi.fn();
const mockStartAnalysis = vi.fn();
const mockGetJob = vi.fn();

vi.mock('../api/client', () => ({
  getSample: (id: number, signal?: AbortSignal) => mockGetSample(id, signal),
  getClassification: (id: number, signal?: AbortSignal) => mockGetClassification(id, signal),
  getHits: (id: number, type: string, signal?: AbortSignal) => mockGetHits(id, type, signal),
  startAnalysis: (...args: unknown[]) => mockStartAnalysis(...args),
  getJob: (...args: unknown[]) => mockGetJob(...args),
  reportUrl: (id: number) => `/api/samples/${id}/report`,
}));

describe('SampleDetail', () => {
  beforeEach(() => {
    mockGetSample.mockReset();
    mockGetClassification.mockReset();
    mockGetHits.mockReset();
    mockStartAnalysis.mockReset();
    mockGetJob.mockReset();
    mockGetSample.mockResolvedValue(sampleDetailFixture);
    mockGetHits.mockResolvedValue({ items: [], total: 0, limit: 50, offset: 0 });
    mockGetClassification.mockResolvedValue(classificationFixture);
    mockStartAnalysis.mockResolvedValue({ job_id: jobFixture.job_id, sample_id: 1, status: 'queued' });
    mockGetJob.mockResolvedValue(jobFixture);
  });

  describe('alignment defaults', () => {
    it('defaults the minimum identity to 70 %, the value used in the thesis (BLAST_MIN_IDENTITY)', () => {
      render(<SampleDetail sampleId={1} onAnalysisComplete={vi.fn()} />);
      expect(screen.getByRole('spinbutton', { name: 'Min identity %' })).toHaveValue(70);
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

  describe('when the risk score is NOT saturated', () => {
    beforeEach(() => {
      mockGetClassification.mockResolvedValue(classificationFixture);
    });

    it('presents the score as a plain measurement with no lower-bound marker', async () => {
      render(<SampleDetail sampleId={1} onAnalysisComplete={vi.fn()} />);
      const score = await screen.findByText(/\/ 100/);
      expect(score.textContent).not.toContain('\u2265');
      expect(score.textContent).not.toMatch(/saturat/i);
    });
  });

  describe('when the risk score IS saturated', () => {
    beforeEach(() => {
      mockGetClassification.mockResolvedValue(saturatedClassificationFixture);
    });

    it('marks the score as a lower bound rather than a measurement', async () => {
      render(<SampleDetail sampleId={1} onAnalysisComplete={vi.fn()} />);
      await screen.findByText(/lower bound/i);
      const score = document.querySelector('.risk-summary__title') as HTMLElement;
      expect(score.textContent).not.toContain('\u2265');
      expect(score.textContent).toContain('Composite score: critical');
      expect(score.textContent).toMatch(/100 \/ 100, capped/);
      expect(score.textContent).toMatch(/lower bound/i);
    });

    it('renders every caveat the classifier attached', async () => {
      render(<SampleDetail sampleId={1} onAnalysisComplete={vi.fn()} />);
      await waitFor(() => {
        expect(mockGetClassification).toHaveBeenCalled();
      });
      for (const caveat of saturatedClassificationFixture.caveats) {
        expect(await screen.findByText(caveat)).toBeTruthy();
      }
    });

    it('states the unclamped sum so two saturated samples are distinguishable', async () => {
      render(<SampleDetail sampleId={1} onAnalysisComplete={vi.fn()} />);
      await waitFor(() => {
        expect(mockGetClassification).toHaveBeenCalled();
      });
      const unclamped = String(saturatedClassificationFixture.risk_score_unclamped);
      const body = document.body.textContent ?? '';
      expect(body).toContain(unclamped.split('.')[0] as string);
    });

    it('passes the saturation flag to the risk badge', async () => {
      render(<SampleDetail sampleId={1} onAnalysisComplete={vi.fn()} />);
      await waitFor(() => {
        expect(mockGetClassification).toHaveBeenCalled();
      });
      const badge = document.querySelector('[data-saturated="true"]');
      expect(badge).not.toBeNull();
    });
  });
});
