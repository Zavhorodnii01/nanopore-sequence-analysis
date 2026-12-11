import { describe, expect, it, vi } from 'vitest';
import { render, screen, within } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { SampleOverview } from './SampleOverview';
import { sampleFixture } from '../test/fixtures';
import type { Sample } from '../types/api';

/** W1 (supervisor, 10 Dec): a landing page that lists the samples instead of an empty
 *  "No sample selected" panel. */

const samples: Sample[] = [
  { ...sampleFixture, id: 1, sample_name: 'older_reads', created_at: '2026-12-05T09:00:00Z', origin: 'upload', organism: null },
  { ...sampleFixture, id: 2, sample_name: 'archive_mrsa', created_at: '2026-12-08T10:00:00Z', origin: 'archive', organism: 'Staphylococcus aureus' },
  { ...sampleFixture, id: 3, sample_name: 'analysis_result', created_at: '2026-12-08T15:00:00Z', origin: 'workflow', organism: null, total_reads: 0, risk_level: null },
];

function renderOverview(overrides: Partial<Parameters<typeof SampleOverview>[0]> = {}) {
  const props = { samples, loading: false, error: null, onSelect: vi.fn(), onUpload: vi.fn(), onReload: vi.fn(), ...overrides };
  render(<SampleOverview {...props} />);
  return props;
}

describe('SampleOverview', () => {
  it('explains what to do and lists every sample with its annotation', () => {
    renderOverview();
    expect(screen.getByRole('heading', { name: 'Your samples' })).toBeInTheDocument();
    expect(screen.getByText(/Open a sample to see its virulence and antibiotic-resistance profile/)).toBeInTheDocument();
    expect(screen.getByText('Staphylococcus aureus')).toBeInTheDocument();
    expect(screen.getByText(/Public archive/)).toBeInTheDocument();
    expect(screen.getByText(/Analysis result/)).toBeInTheDocument();
    expect(screen.getAllByText('Not analysed').length).toBeGreaterThan(0);
  });

  it('groups samples by registration day, newest first', () => {
    renderOverview();
    const days = screen.getAllByRole('heading', { level: 3 }).map((h) => h.textContent);
    expect(days).toEqual(['08 Dec 2026', '05 Dec 2026']);
    const newestTable = screen.getAllByRole('table')[0];
    const names = within(newestTable as HTMLElement).getAllByRole('rowheader').map((c) => c.textContent);
    expect(names).toEqual(['analysis_result', 'archive_mrsa']);
  });

  it('can sort oldest first or by name', async () => {
    const user = userEvent.setup();
    renderOverview();
    await user.selectOptions(screen.getByLabelText('Sort samples'), 'oldest');
    expect(screen.getAllByRole('heading', { level: 3 }).map((h) => h.textContent)).toEqual(['05 Dec 2026', '08 Dec 2026']);
    await user.selectOptions(screen.getByLabelText('Sort samples'), 'name');
    expect(screen.queryAllByRole('heading', { level: 3 })).toHaveLength(0);
    expect(screen.getAllByRole('rowheader').map((c) => c.textContent)).toEqual(['analysis_result', 'archive_mrsa', 'older_reads']);
  });

  it('opens a sample when its name is clicked', async () => {
    const user = userEvent.setup();
    const props = renderOverview();
    await user.click(screen.getByRole('button', { name: 'archive_mrsa' }));
    expect(props.onSelect).toHaveBeenCalledWith(2);
  });

  it('points to upload when there are no samples', async () => {
    const user = userEvent.setup();
    const props = renderOverview({ samples: [] });
    expect(screen.getByText('There are no samples yet.')).toBeInTheDocument();
    await user.click(screen.getByRole('button', { name: 'Upload a file' }));
    expect(props.onUpload).toHaveBeenCalled();
  });

  it('shows a progress bar while the list loads', () => {
    renderOverview({ samples: [], loading: true });
    expect(screen.getByRole('status')).toHaveTextContent('Loading samples…');
  });
});
