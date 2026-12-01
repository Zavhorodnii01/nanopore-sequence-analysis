import { describe, expect, it, vi } from 'vitest';
import { fireEvent, render, screen, waitFor } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import type * as ClientModule from '../api/client';
import { UploadPanel } from './UploadPanel';
import { jsonResponse, sampleDetailFixture } from '../test/fixtures';

vi.mock('../api/client', async (importOriginal) => {
  const actual = await importOriginal<typeof ClientModule>();
  return { ...actual, getStorageInfo: async () => ({ max_upload_bytes: 64 * 1024 ** 3 }) };
});

function makeFile(name: string, contents = '>read1\nACGT\n'): File {
  return new File([contents], name, { type: 'text/plain' });
}

/**
 * `userEvent.upload` honours the input's `accept` attribute and silently drops a
 * non-matching file, so the component's own guard would never run. Disabling that
 * filter is what exercises the guard - and it matches reality, because `accept`
 * does not apply to files dropped onto the drop zone.
 */
function unfilteredUser(): ReturnType<typeof userEvent.setup> {
  return userEvent.setup({ applyAccept: false });
}

/**
 * Drops a file on the drop zone - the path where the browser applies no `accept`
 * filter at all. `DataTransfer.files` is a FileList, so the stub must expose
 * `item()` and `length`, not just array indices.
 */
function dropFile(file: File): void {
  const zone = screen.getByText(/Drop a sequence file/).closest('.dropzone');
  if (zone === null) {
    throw new Error('drop zone not found');
  }
  const fileList = {
    0: file,
    length: 1,
    item: (index: number): File | null => (index === 0 ? file : null),
  };
  fireEvent.drop(zone, { dataTransfer: { files: fileList, items: [], types: ['Files'] } });
}

describe('UploadPanel', () => {
  it('rejects a file with an unsupported extension without calling the API', async () => {
    const fetchMock = vi.fn<typeof fetch>();
    vi.stubGlobal('fetch', fetchMock);
    const onUploaded = vi.fn();
    const user = unfilteredUser();

    render(<UploadPanel onUploaded={onUploaded} />);
    await user.upload(screen.getByLabelText(/Drop a sequence file/), makeFile('reads.txt'));

    const alert = await screen.findByRole('alert');
    expect(alert).toHaveTextContent('Upload failed');
    expect(alert).toHaveTextContent('"reads.txt" is not an accepted sequence file.');
    expect(fetchMock).not.toHaveBeenCalled();
    expect(onUploaded).not.toHaveBeenCalled();
  });

  it('also rejects a bare .gz that is not a sequence file', async () => {
    const fetchMock = vi.fn<typeof fetch>();
    vi.stubGlobal('fetch', fetchMock);
    const user = unfilteredUser();

    render(<UploadPanel onUploaded={vi.fn()} />);
    await user.upload(screen.getByLabelText(/Drop a sequence file/), makeFile('archive.zip.gz'));

    expect(await screen.findByRole('alert')).toHaveTextContent('is not an accepted sequence file');
    expect(fetchMock).not.toHaveBeenCalled();
  });

  it('rejects a bad extension dropped on the drop zone, where accept does not apply', async () => {
    const fetchMock = vi.fn<typeof fetch>();
    vi.stubGlobal('fetch', fetchMock);

    render(<UploadPanel onUploaded={vi.fn()} />);
    dropFile(makeFile('alignment.bam'));

    const alert = await screen.findByRole('alert');
    expect(alert).toHaveTextContent('"alignment.bam" is not an accepted sequence file.');
    expect(alert).toHaveTextContent('.fasta, .fa, .fna, .fastq, .fq');
    expect(fetchMock).not.toHaveBeenCalled();
  });

  it('accepts a gzipped FASTQ and reports the format the server detected', async () => {
    const fetchMock = vi
      .fn<typeof fetch>()
      .mockResolvedValue(jsonResponse(sampleDetailFixture, 201));
    vi.stubGlobal('fetch', fetchMock);
    const onUploaded = vi.fn();
    const user = userEvent.setup();

    render(<UploadPanel onUploaded={onUploaded} />);
    await user.upload(screen.getByLabelText(/Drop a sequence file/), makeFile('sample.fastq.gz'));

    await waitFor(() => {
      expect(onUploaded).toHaveBeenCalledWith(sampleDetailFixture);
    });
    const [url, init] = fetchMock.mock.calls[0] ?? [];
    expect(url).toBe('/api/samples/upload');
    expect(init?.method).toBe('POST');
    expect(init?.body).toBeInstanceOf(FormData);
    expect(screen.getByRole('status')).toHaveTextContent('detected format FASTQ');
  });

  it('shows the server message when the API rejects the content as unsupported', async () => {
    vi.stubGlobal(
      'fetch',
      vi
        .fn<typeof fetch>()
        .mockResolvedValue(jsonResponse({ detail: 'Content is neither FASTA nor FASTQ' }, 415)),
    );
    const user = userEvent.setup();

    render(<UploadPanel onUploaded={vi.fn()} />);
    await user.upload(screen.getByLabelText(/Drop a sequence file/), makeFile('sample.fa'));

    const alert = await screen.findByRole('alert');
    expect(alert).toHaveTextContent('Unsupported file format (415)');
    expect(alert).toHaveTextContent('Content is neither FASTA nor FASTQ');
  });

  it('reports an unreachable backend instead of failing silently', async () => {
    vi.stubGlobal(
      'fetch',
      vi.fn<typeof fetch>().mockRejectedValue(new TypeError('Failed to fetch')),
    );
    const user = userEvent.setup();

    render(<UploadPanel onUploaded={vi.fn()} />);
    await user.upload(screen.getByLabelText(/Drop a sequence file/), makeFile('sample.fastq'));

    expect(await screen.findByRole('alert')).toHaveTextContent('Cannot reach the API');
  });
});
