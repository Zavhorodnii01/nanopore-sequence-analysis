import type { ReactElement } from 'react';
import { reportPageUrl } from '../api/client';
import type { ReportPage } from '../types/api';

interface ReportPageLinksProps {
  readonly sampleId: number;
  readonly categoryCount: number;
  readonly virulenceHits: number;
  readonly amrHits: number;
}

/**
 * Links to the pipeline's interactive report pages, each in a new tab. A page with
 * nothing to draw (no category, no retained alignment) is not offered.
 */
export function ReportPageLinks({ sampleId, categoryCount, virulenceHits, amrHits }: ReportPageLinksProps): ReactElement {
  const pages: { page: ReportPage; label: string; available: boolean }[] = [
    { page: 'risk_dashboard', label: 'Composite score', available: true },
    { page: 'profile', label: 'Gene categories', available: categoryCount > 0 },
    { page: 'vf_alignment_quality', label: 'Virulence alignment quality', available: virulenceHits > 0 },
    { page: 'amr_alignment_quality', label: 'Resistance alignment quality', available: amrHits > 0 },
  ];
  return (
    <nav className="report-pages" aria-label="Interactive reports">
      <span className="report-pages__label">Interactive reports</span>
      {pages.filter(({ available }) => available).map(({ page, label }) => (
        <a key={page} className="btn btn--small" href={reportPageUrl(sampleId, page)} target="_blank" rel="noreferrer">
          {label}
        </a>
      ))}
    </nav>
  );
}
