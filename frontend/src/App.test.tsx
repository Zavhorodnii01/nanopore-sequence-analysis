import { expect, it, vi } from 'vitest';
import { render, screen } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { App } from './App';
import { classificationFixture, jsonResponse, sampleDetailFixture } from './test/fixtures';

it('opens a separate upload page and keeps it visible when the sidebar is hidden', async () => {
  vi.stubGlobal('fetch', vi.fn<typeof fetch>().mockImplementation(async (url) => {
    const path = String(url);
    if (path.endsWith('/samples')) return jsonResponse([]);
    if (path.endsWith('/storage')) return jsonResponse({ max_upload_bytes: 64 * 1024 ** 3 });
    return jsonResponse({ version: '1', tools: {}, reference_databases: {}, database: 'connected', status: 'ok' });
  }));
  const user = userEvent.setup();
  render(<App />);
  expect(screen.queryByRole('heading', { name: 'Upload sample' })).not.toBeInTheDocument();
  await user.click(screen.getByRole('button', { name: '+ Upload sample' }));
  expect(screen.getByRole('heading', { name: 'Upload sample' })).toBeInTheDocument();
  expect(screen.getByRole('heading', { name: 'Import public ENA reads' })).toBeInTheDocument();
  await user.click(screen.getByRole('button', { name: 'Hide samples' }));
  expect(screen.queryByRole('complementary', { name: 'Samples sidebar' })).not.toBeInTheDocument();
  expect(screen.getByRole('heading', { name: 'Upload sample' })).toBeInTheDocument();
  await user.click(screen.getByRole('button', { name: 'Show samples' }));
  expect(screen.getByRole('complementary', { name: 'Samples sidebar' })).toBeInTheDocument();
});

it('opens a selected sample from the sidebar and hides the upload page', async () => {
  sessionStorage.clear();
  vi.stubGlobal('fetch', vi.fn<typeof fetch>().mockImplementation(async (url) => {
    const path = String(url);
    if (path.endsWith('/samples')) return jsonResponse([sampleDetailFixture]);
    if (path.endsWith('/storage')) return jsonResponse({ max_upload_bytes: 64 * 1024 ** 3 });
    if (path.endsWith('/classification')) return jsonResponse(classificationFixture);
    if (path.includes('/hits?')) return jsonResponse({ items: [], total: 0, limit: 50, offset: 0 });
    if (path.endsWith(`/samples/${sampleDetailFixture.id}`)) return jsonResponse(sampleDetailFixture);
    return jsonResponse({ version: '1', tools: {}, reference_databases: {}, database: 'connected', status: 'ok' });
  }));
  const user = userEvent.setup();
  render(<App />);
  await user.click(screen.getByRole('button', { name: '+ Upload sample' }));
  expect(screen.getByRole('heading', { name: 'Upload sample' })).toBeInTheDocument();
  const sample = await screen.findByRole('button', { name: new RegExp(sampleDetailFixture.sample_name) });
  await user.click(sample);
  expect(await screen.findByRole('heading', { name: sampleDetailFixture.sample_name })).toBeInTheDocument();
  expect(screen.queryByRole('heading', { name: 'Upload sample' })).not.toBeInTheDocument();
  expect(await screen.findByText('Run a new analysis of this file')).toBeInTheDocument();
});

function stubThreeSamples(compareCalls: string[]): void {
  const samples = [1, 2, 3].map((id) => ({ ...sampleDetailFixture, id, sample_name: `sample_${String(id)}` }));
  vi.stubGlobal('fetch', vi.fn<typeof fetch>().mockImplementation(async (url) => {
    const path = String(url);
    if (path.endsWith('/samples')) return jsonResponse(samples);
    if (path.includes('/compare?')) {
      compareCalls.push(path);
      return jsonResponse({ samples: samples.map((s) => ({ id: s.id, name: s.sample_name, input_kind: 'reads' })),
        categories: [{ category: 'Adherence', values: [1, 2, 3], gene_counts: [1, 2, 0],
          detected_in: [true, true, false], log2_fold_change: null, present_in: 'some' }],
        abundance_comparable: true });
    }
    return jsonResponse({ version: '1', tools: {}, reference_databases: {}, database: 'connected', status: 'ok' });
  }));
}

it('W1/W6: starts on the sample overview, not an empty panel, with the thesis footer', async () => {
  stubThreeSamples([]);
  render(<App />);
  expect(screen.getByRole('heading', { name: 'Your samples' })).toBeInTheDocument();
  expect(screen.queryByText(/No sample selected/)).not.toBeInTheDocument();
  expect(await screen.findByRole('button', { name: 'sample_2' })).toBeInTheDocument();
  expect(screen.getByRole('contentinfo')).toHaveTextContent(
    "Nazarii Zavhorodnii · Master's thesis, Wrocław University of Science and Technology, 2026 · Supervisor: Anna Górska",
  );
});

it('W4/W5: tick boxes appear only in compare mode, and three samples can be compared', async () => {
  const compareCalls: string[] = [];
  stubThreeSamples(compareCalls);
  const user = userEvent.setup();
  render(<App />);
  await screen.findByRole('button', { name: 'sample_2' });
  expect(screen.queryAllByRole('checkbox')).toHaveLength(0);

  await user.click(screen.getByRole('button', { name: 'Compare samples' }));
  for (const name of ['sample_1', 'sample_2', 'sample_3']) {
    await user.click(screen.getByRole('checkbox', { name: `Include ${name} in the comparison` }));
  }
  expect(await screen.findByText('2 of 3')).toBeInTheDocument();
  expect(compareCalls.at(-1)).toContain(`sample_ids=${encodeURIComponent('1,2,3')}`);

  await user.click(screen.getByRole('button', { name: 'Done comparing' }));
  expect(screen.queryAllByRole('checkbox')).toHaveLength(0);
});
