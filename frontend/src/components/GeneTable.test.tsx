import { describe, expect, it } from 'vitest';
import { render, screen, within } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { GeneTable } from './GeneTable';
import { amrGeneFixture, virulenceGeneFixture } from '../test/fixtures';
import type { GeneCall } from '../types/api';

const genes: readonly GeneCall[] = [virulenceGeneFixture, amrGeneFixture];

function bodyRowNames(): string[] {
  const table = screen.getByTestId('gene-table');
  const rows = within(table).getAllByRole('row').slice(1);
  return rows.map((row) => within(row).getAllByRole('rowheader')[0]?.textContent ?? '');
}

describe('GeneTable', () => {
  it('renders one row per gene with identity, gene coverage and abundance', () => {
    render(<GeneTable genes={genes} />);
    const table = screen.getByTestId('gene-table');
    expect(within(table).getAllByRole('row')).toHaveLength(genes.length + 1);
    expect(within(table).getByText('plc1')).toBeInTheDocument();
    expect(within(table).getByText('TEM-116')).toBeInTheDocument();
    expect(within(table).getByText('96.4%')).toBeInTheDocument();
    expect(within(table).getByText('91.2%')).toBeInTheDocument();
    expect(within(table).getByText('2,140.7')).toBeInTheDocument();
  });

  it('labels abundance as reads per kb per Gb and never as TPM', () => {
    const { container } = render(<GeneTable genes={genes} />);
    expect(screen.getByText('Reads/kb/Gb')).toBeInTheDocument();
    expect(container.textContent ?? '').not.toMatch(/tpm/i);
  });

  it('surfaces the ARO accession for AMR genes only', () => {
    render(<GeneTable genes={genes} />);
    expect(screen.getByRole('button', { name: 'ARO:3000979' })).toBeInTheDocument();
    expect(screen.getByText('VFDB virulence factor')).toBeInTheDocument();
  });

  it('sorts descending by abundance on first render', () => {
    render(<GeneTable genes={genes} />);
    expect(bodyRowNames().map((name) => name.slice(0, 4))).toEqual(['TEM-', 'plc1']);
  });

  it('reverses the order when the active sort column is clicked again', async () => {
    const user = userEvent.setup();
    render(<GeneTable genes={genes} />);
    await user.click(screen.getByRole('button', { name: /Reads\/kb\/Gb/ }));
    expect(bodyRowNames().map((name) => name.slice(0, 4))).toEqual(['plc1', 'TEM-']);
  });

  it('sorts alphabetically when a text column is chosen and reports it via aria-sort', async () => {
    const user = userEvent.setup();
    render(<GeneTable genes={genes} />);
    await user.click(screen.getByRole('button', { name: /^Gene\s*,\s*activate to sort$/ }));
    expect(bodyRowNames().map((name) => name.slice(0, 4))).toEqual(['plc1', 'TEM-']);
    const header = screen.getByRole('columnheader', { name: /^Gene\s*,\s*sorted ascending$/ });
    expect(header).toHaveAttribute('aria-sort', 'ascending');
  });

  it('renders an explicit empty state rather than a bare table', () => {
    render(<GeneTable genes={[]} />);
    expect(screen.getByText('No genes reported for this selection.')).toBeInTheDocument();
    expect(screen.queryByTestId('gene-table')).not.toBeInTheDocument();
  });
});

describe('GeneTable with assembled input', () => {
  // An assembly aligns once per reference gene regardless of that gene's copy number,
  // so reads/kb/Gb reflects gene length rather than abundance. The columns must be
  // absent, not merely footnoted: a number on screen will be read as a measurement.
  it('hides the abundance and read-count columns', () => {
    render(<GeneTable genes={genes} abundanceInterpretable={false} />);
    expect(screen.queryByText('Reads/kb/Gb')).not.toBeInTheDocument();
    expect(screen.queryByText('Reads')).not.toBeInTheDocument();
    expect(screen.queryByText('2,140.7')).not.toBeInTheDocument();
  });

  it('still reports identity and gene coverage, which are valid for an assembly', () => {
    render(<GeneTable genes={genes} abundanceInterpretable={false} />);
    const table = screen.getByTestId('gene-table');
    expect(within(table).getByText('96.4%')).toBeInTheDocument();
    expect(within(table).getByText('91.2%')).toBeInTheDocument();
    expect(within(table).getAllByRole('row')).toHaveLength(genes.length + 1);
  });

  it('sorts by identity instead of an unreachable hidden column', () => {
    render(<GeneTable genes={genes} abundanceInterpretable={false} />);
    // TEM-116 at 99.8% identity outranks plc1 at 96.4%. The row header carries the
    // gene id alongside the name, so match on prefix rather than equality.
    const names = bodyRowNames();
    expect(names[0]).toMatch(/^TEM-116/);
    expect(names[1]).toMatch(/^plc1/);
  });
});
