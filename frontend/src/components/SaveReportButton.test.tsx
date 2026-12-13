import { render, screen } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { SaveReportButton } from './SaveReportButton';

const mockFetchReportFile = vi.fn();

vi.mock('../api/client', () => ({
  fetchReportFile: (id: number) => mockFetchReportFile(id),
}));

describe('SaveReportButton', () => {
  const tab = { document: { title: '', body: { textContent: '' } }, location: { href: '' }, close: vi.fn() };
  let clicked: { href: string; download: string }[];

  beforeEach(() => {
    mockFetchReportFile.mockReset();
    tab.location.href = '';
    tab.close.mockReset();
    clicked = [];
    vi.spyOn(window, 'open').mockReturnValue(tab as unknown as Window);
    URL.createObjectURL = vi.fn(() => 'blob:report-1');
    URL.revokeObjectURL = vi.fn();
    vi.spyOn(HTMLAnchorElement.prototype, 'click').mockImplementation(function (this: HTMLAnchorElement) {
      clicked.push({ href: this.href, download: this.download });
    });
  });
  afterEach(() => { vi.restoreAllMocks(); });

  it('downloads the report to this computer and opens the same file', async () => {
    mockFetchReportFile.mockResolvedValue({ blob: new Blob(['<html></html>'], { type: 'text/html' }), filename: 'T1_report_2026-12-13_1421.html' });
    render(<SaveReportButton sampleId={7} />);
    await userEvent.click(screen.getByRole('button', { name: 'Save report' }));

    expect(mockFetchReportFile).toHaveBeenCalledWith(7);
    expect(clicked).toEqual([{ href: 'blob:report-1', download: 'T1_report_2026-12-13_1421.html' }]);
    expect(tab.location.href).toBe('blob:report-1');
    expect(await screen.findByText('T1_report_2026-12-13_1421.html')).toBeInTheDocument();
    expect(screen.getByRole('link', { name: 'open' })).toHaveAttribute('href', 'blob:report-1');
  });

  it('closes the blank tab, saves nothing and shows the error when the report fails', async () => {
    mockFetchReportFile.mockRejectedValue(new Error('No completed analysis is available for this sample.'));
    render(<SaveReportButton sampleId={7} />);
    await userEvent.click(screen.getByRole('button', { name: 'Save report' }));

    expect(tab.close).toHaveBeenCalled();
    expect(clicked).toEqual([]);
    expect(await screen.findByRole('alert')).toBeInTheDocument();
  });
});
