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
  expect(screen.getByText('Analysis steps')).toBeInTheDocument();
});
