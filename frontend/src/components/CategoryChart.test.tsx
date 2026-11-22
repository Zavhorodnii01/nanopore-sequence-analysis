import { describe, expect, it } from 'vitest';
import { render, screen } from '@testing-library/react';
import { CategoryChart } from './CategoryChart';
import { classificationFixture } from '../test/fixtures';

/**
 * Recharts renders into an SVG sized by a ResponsiveContainer, which reports zero
 * width in jsdom. These tests therefore assert on the axis label and the empty state
 * (both plain DOM text) rather than on bar geometry, which is not observable here.
 * Bar values are covered indirectly: the axis label states which measure is plotted,
 * and that choice is the property under test.
 */
describe('CategoryChart', () => {
  it('labels the axis as reads per kb per Gb for read-level input', () => {
    const { container } = render(
      <CategoryChart categories={classificationFixture.categories} abundanceInterpretable />,
    );
    const text = container.textContent ?? '';
    expect(text).toMatch(/reads per kb of gene per Gb sequenced/i);
    expect(text).not.toMatch(/tpm/i);
  });

  it('plots gene counts, not abundance, when the input is assembled', () => {
    // Showing reads/kb/Gb for an assembly would present a gene-length artefact as a
    // measurement, so the chart must switch measure rather than just add a footnote.
    const { container } = render(
      <CategoryChart
        categories={classificationFixture.categories}
        abundanceInterpretable={false}
      />,
    );
    const text = container.textContent ?? '';
    expect(text).toMatch(/distinct genes detected/i);
    expect(text).not.toMatch(/reads per kb/i);
  });

  it('renders an explicit empty state rather than an empty axis', () => {
    render(<CategoryChart categories={[]} />);
    expect(screen.getByText(/No functional categories to plot/i)).toBeInTheDocument();
  });
});
