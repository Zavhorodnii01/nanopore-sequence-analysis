import { render, screen } from '@testing-library/react';
import { describe, expect, it } from 'vitest';
import { ReportPageLinks } from './ReportPageLinks';

describe('ReportPageLinks', () => {
  it('opens each of the four pages in a new tab', () => {
    render(<ReportPageLinks sampleId={7} categoryCount={3} virulenceHits={2} amrHits={1} />);
    const links = screen.getAllByRole('link');
    expect(links.map((link) => link.getAttribute('href'))).toEqual([
      '/api/samples/7/report?format=html&page=risk_dashboard',
      '/api/samples/7/report?format=html&page=profile',
      '/api/samples/7/report?format=html&page=vf_alignment_quality',
      '/api/samples/7/report?format=html&page=amr_alignment_quality',
    ]);
    links.forEach((link) => { expect(link).toHaveAttribute('target', '_blank'); });
  });

  it('does not offer a page that has nothing to draw', () => {
    render(<ReportPageLinks sampleId={7} categoryCount={1} virulenceHits={0} amrHits={1} />);
    expect(screen.queryByRole('link', { name: 'Virulence alignment quality' })).not.toBeInTheDocument();
    expect(screen.getByRole('link', { name: 'Resistance alignment quality' })).toBeInTheDocument();
  });
});
