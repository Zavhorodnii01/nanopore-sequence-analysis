import { beforeEach, describe, expect, it, vi } from 'vitest';
import { render, screen, waitFor } from '@testing-library/react';
import { ComparePanel } from './ComparePanel';
import { compareAssemblyFixture, compareFixture } from '../test/fixtures';

/**
 * The scientific property under test: `/api/compare` returns reads/kb/Gb, which is only a
 * depth measurement for read-level input. For an assembled sample it is a function of
 * reference gene length (F25), so a fold change between an assembly and a set of reads
 * is not a quantitative result. The backend reports this as `abundance_comparable`; these
 * tests assert the panel actually acts on it rather than plotting the numbers anyway.
 *
 * Recharts' ResponsiveContainer reports zero width in jsdom, so bar geometry is not
 * observable. Assertions target the axis label, caption, headers and cell text — the
 * choice of measure is the property that matters, and it is visible in all four.
 */

const mockCompareSamples = vi.fn();

vi.mock('../api/client', () => ({
  compareSamples: (ids: readonly number[], signal?: AbortSignal) =>
    mockCompareSamples(ids, signal),
}));

describe('ComparePanel', () => {
  beforeEach(() => {
    mockCompareSamples.mockReset();
  });

  describe('when both samples are read-level (abundance comparable)', () => {
    beforeEach(() => {
      mockCompareSamples.mockResolvedValue(compareFixture);
    });

    it('plots abundance and states its units', async () => {
      const { container } = render(<ComparePanel sampleIds={[1, 2]} onClear={vi.fn()} />);
      await waitFor(() => expect(mockCompareSamples).toHaveBeenCalled());
      await waitFor(() =>
        expect(container.textContent ?? '').toMatch(/reads per kilobase of reference/i),
      );
      expect(container.textContent ?? '').toMatch(/Abundance \(reads per kb per Gb\)/i);
    });

    it('shows the fold-change panel', async () => {
      render(<ComparePanel sampleIds={[1, 2]} onClear={vi.fn()} />);
      expect(await screen.findByText(/log2 fold change/i)).toBeInTheDocument();
    });

    it('reports fold change in the table', async () => {
      const { container } = render(<ComparePanel sampleIds={[1, 2]} onClear={vi.fn()} />);
      await waitFor(() => expect(container.textContent ?? '').toMatch(/log2 FC/));
      expect(container.textContent ?? '').toMatch(/5\.08/);
    });

    it('labels the fold change as first / second, matching the backend', async () => {
      // The fixture's 5.08 is log2(4331.6 / 128.4): first sample over second. The UI
      // once labelled it the other way round, inverting every direction it showed.
      const { container } = render(<ComparePanel sampleIds={[1, 2]} onClear={vi.fn()} />);
      await waitFor(() => expect(container.textContent ?? '').toMatch(/log2 FC/));
      const text = container.textContent ?? '';
      expect(text).toContain('log2(mrsa_nanopore_sra / metagenomic_nanopore_sra)');
      expect(text).toMatch(/positive value means higher in mrsa_nanopore_sra/);
      expect(text).toContain('higher in mrsa_nanopore_sra');
      expect(text).not.toContain('log2(metagenomic_nanopore_sra / mrsa_nanopore_sra)');
    });
  });

  describe('when one sample is assembled (abundance not comparable)', () => {
    beforeEach(() => {
      mockCompareSamples.mockResolvedValue(compareAssemblyFixture);
    });

    it('withholds the fold-change chart entirely', async () => {
      // The backend still returns log2_fold_change values; the panel must not plot them,
      // because a fold change against an assembly is not a measurement.
      const { container } = render(<ComparePanel sampleIds={[3, 2]} onClear={vi.fn()} />);
      await waitFor(() => expect(mockCompareSamples).toHaveBeenCalled());
      await waitFor(() =>
        expect(container.textContent ?? '').toMatch(/fold-change panel is withheld/i),
      );
      expect(screen.queryByText(/log2 fold change/i)).not.toBeInTheDocument();
    });

    it('does not print the fold-change numbers anywhere', async () => {
      const { container } = render(<ComparePanel sampleIds={[3, 2]} onClear={vi.fn()} />);
      await waitFor(() =>
        expect(container.textContent ?? '').toMatch(/fold-change panel is withheld/i),
      );
      const text = container.textContent ?? '';
      expect(text).not.toMatch(/17\.8/);
      expect(text).not.toMatch(/14\.5/);
    });

    it("surfaces the backend's own caveat text rather than a generic message", async () => {
      render(<ComparePanel sampleIds={[3, 2]} onClear={vi.fn()} />);
      expect(
        await screen.findByText(/assembled input, so abundance is not a depth measurement/i),
      ).toBeInTheDocument();
    });

    it('plots gene counts instead, and says so on the axis', async () => {
      const { container } = render(<ComparePanel sampleIds={[3, 2]} onClear={vi.fn()} />);
      await waitFor(() =>
        expect(container.textContent ?? '').toMatch(/Distinct genes detected/i),
      );
      expect(container.textContent ?? '').not.toMatch(/Abundance \(reads per kb per Gb\)/i);
    });

    it('replaces the fold-change column with detection presence', async () => {
      const { container } = render(<ComparePanel sampleIds={[3, 2]} onClear={vi.fn()} />);
      await waitFor(() => expect(container.textContent ?? '').toMatch(/Detected in/));
      expect(container.textContent ?? '').not.toMatch(/log2 FC/);
    });

    it('shows gene counts, not abundance values, in the table', async () => {
      const { container } = render(<ComparePanel sampleIds={[3, 2]} onClear={vi.fn()} />);
      await waitFor(() => expect(container.textContent ?? '').toMatch(/Detected in/));

      // Assert on the row's own cells: concatenated document text cannot distinguish
      // the count 31 from any other digits on the page.
      const row = screen.getByRole('rowheader', { name: 'Adherence' }).closest('tr');
      expect(row).not.toBeNull();
      const cells = Array.from(row?.querySelectorAll('td') ?? []).map((c) => c.textContent);
      expect(cells).toEqual(['31', '9', 'both']);
      expect(container.textContent ?? '').not.toMatch(/29,000,000|29000000|1\.4e/i);
    });

    it('marks the caveat as a note for assistive technology', async () => {
      render(<ComparePanel sampleIds={[3, 2]} onClear={vi.fn()} />);
      const note = await screen.findByRole('note');
      expect(note.textContent ?? '').toMatch(/not a depth measurement/i);
    });
  });

  describe('when three samples are compared (W5)', () => {
    const three = {
      samples: [
        { id: 1, name: 'mrsa_nanopore_sra', input_kind: 'reads' },
        { id: 2, name: 'metagenomic_nanopore_sra', input_kind: 'reads' },
        { id: 3, name: 'mrsa_reference_assembly', input_kind: 'assembly' },
      ],
      categories: [
        { category: 'Adherence', values: [10, 0, 99], gene_counts: [4, 0, 7],
          detected_in: [true, false, true], log2_fold_change: null, present_in: 'some' },
      ],
      abundance_comparable: false,
      caveat: 'At least one sample is not read-level input, so these values are not a quantitative comparison.',
    };

    it('requests all three ids and shows one column per sample', async () => {
      mockCompareSamples.mockResolvedValue(three);
      render(<ComparePanel sampleIds={[1, 2, 3]} onClear={vi.fn()} />);
      await waitFor(() => expect(mockCompareSamples).toHaveBeenCalledWith([1, 2, 3], expect.anything()));
      const row = (await screen.findByRole('rowheader', { name: 'Adherence' })).closest('tr');
      const cells = Array.from(row?.querySelectorAll('td') ?? []).map((c) => c.textContent);
      expect(cells).toEqual(['4', '0', '7', '2 of 3']);
      expect(screen.getAllByRole('columnheader').map((c) => c.textContent)).toEqual([
        'Category', 'mrsa_nanopore_sra', 'metagenomic_nanopore_sra', 'mrsa_reference_assembly', 'Detected in',
      ]);
    });

    it('names the assembled sample in a short caption and shows no fold change (W8)', async () => {
      mockCompareSamples.mockResolvedValue(three);
      render(<ComparePanel sampleIds={[1, 2, 3]} onClear={vi.fn()} />);
      expect(await screen.findByText(
        'Gene counts per category. Abundance is not compared because mrsa_reference_assembly is assembled sequence, not reads.',
      )).toBeInTheDocument();
      expect(screen.queryByText(/log2 fold change/i)).not.toBeInTheDocument();
    });

    it('asks for at least two samples when fewer are selected', () => {
      render(<ComparePanel sampleIds={[1]} onClear={vi.fn()} />);
      expect(screen.getByText('Select 2 to 6 samples to compare.')).toBeInTheDocument();
      expect(mockCompareSamples).not.toHaveBeenCalled();
    });
  });

  describe('degradation when the backend omits the field', () => {
    it('assumes NOT comparable when abundance_comparable is absent', async () => {
      // An older backend must degrade to the cautious presentation: presenting an
      // unverified comparison as quantitative is the failure that matters here.
      const legacy: Record<string, unknown> = { ...compareAssemblyFixture };
      delete legacy.abundance_comparable;
      delete legacy.caveat;
      mockCompareSamples.mockResolvedValue(legacy);
      const { container } = render(<ComparePanel sampleIds={[3, 2]} onClear={vi.fn()} />);
      await waitFor(() => expect(mockCompareSamples).toHaveBeenCalled());
      await waitFor(() =>
        expect(container.textContent ?? '').toMatch(/Distinct genes detected/i),
      );
      expect(screen.queryByText(/log2 fold change/i)).not.toBeInTheDocument();
    });
  });
});
