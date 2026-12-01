import { describe, expect, it, vi } from 'vitest';
import { render, screen, waitFor } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { EnaImportPanel } from './EnaImportPanel';
import { jsonResponse } from '../test/fixtures';

describe('ENA import', () => {
  it('previews the public run before starting a download and opens a completed sample', async () => {
    const mock = vi.fn<typeof fetch>()
      .mockResolvedValueOnce(jsonResponse({ accession: 'DRR198813', metadata: { scientific_name: 'E. coli', instrument_platform: 'OXFORD_NANOPORE' }, file_name: 'reads.fastq.gz', file_bytes: 1024, problems: [], existing_samples: [], importable: true, fits_on_disk: true, within_limit: true }))
      .mockResolvedValueOnce(jsonResponse({ import_id: 'job', accession: 'DRR198813', status: 'succeeded', bytes_done: 1024, bytes_total: 1024, error: null, sample_id: 7 }));
    vi.stubGlobal('fetch', mock);
    const onImported = vi.fn();
    const user = userEvent.setup();
    render(<EnaImportPanel onImported={onImported} />);
    await user.type(screen.getByLabelText('ENA run accession or link'), 'DRR198813');
    await user.click(screen.getByRole('button', { name: 'Check run' }));
    expect(await screen.findByText(/E. coli/)).toBeInTheDocument();
    expect(mock).toHaveBeenCalledTimes(1);
    await user.click(screen.getByRole('button', { name: 'Download and register' }));
    await waitFor(() => expect(onImported).toHaveBeenCalledWith(7));
    expect(mock.mock.calls[1]?.[0]).toBe('/api/ena/imports');
  });
});
