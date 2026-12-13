import { render, screen } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { SaveReportButton } from './SaveReportButton';

const mockSaveReport = vi.fn();

vi.mock('../api/client', () => ({
  saveReport: (id: number) => mockSaveReport(id),
  reportUrl: (id: number) => `/api/samples/${String(id)}/report?format=html`,
}));

describe('SaveReportButton', () => {
  const tab = { document: { title: '', body: { textContent: '' } }, location: { href: '' }, close: vi.fn() };

  beforeEach(() => {
    mockSaveReport.mockReset();
    tab.location.href = '';
    tab.close.mockReset();
    vi.spyOn(window, 'open').mockReturnValue(tab as unknown as Window);
  });
  afterEach(() => { vi.restoreAllMocks(); });

  it('saves the report, then opens the saved file in the tab opened on click', async () => {
    mockSaveReport.mockResolvedValue({ sample_id: 7, saved_at: '2026-12-13T14:05:09', url: '/api/samples/7/report?format=html' });
    render(<SaveReportButton sampleId={7} />);
    await userEvent.click(screen.getByRole('button', { name: 'Save report' }));
    expect(mockSaveReport).toHaveBeenCalledWith(7);
    expect(tab.location.href).toBe('/api/samples/7/report?format=html');
    expect(await screen.findByRole('link', { name: 'Saved 14:05 · open' })).toHaveAttribute('href', '/api/samples/7/report?format=html');
  });

  it('closes the blank tab and shows the error when saving fails', async () => {
    mockSaveReport.mockRejectedValue(new Error('No completed analysis is available for this sample.'));
    render(<SaveReportButton sampleId={7} />);
    await userEvent.click(screen.getByRole('button', { name: 'Save report' }));
    expect(tab.close).toHaveBeenCalled();
    expect(await screen.findByRole('alert')).toBeInTheDocument();
    expect(screen.queryByRole('link')).not.toBeInTheDocument();
  });
});
