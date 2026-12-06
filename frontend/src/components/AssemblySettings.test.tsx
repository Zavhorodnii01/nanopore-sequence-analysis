import { describe, expect, it, vi } from 'vitest';
import { render, screen } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { useState } from 'react';
import type { ReactElement } from 'react';
import { AssemblySettings } from './AssemblySettings';
import { DEFAULT_ASSEMBLY_SETTINGS, assemblySettingsBody, genomeSizeError } from '../utils/assemblySettings';
import type { AssemblySettingsValue } from '../utils/assemblySettings';

const breakdown = [
  { min_length: 500, reads: 3000, bases: 4_000_000 },
  { min_length: 1000, reads: 1725, bases: 3_000_000 },
  { min_length: 2000, reads: 900, bases: 2_000_000 },
  { min_length: 5000, reads: 100, bases: 600_000 },
];

function Harness({ assembler, errorRate = null }: { readonly assembler: 'flye' | 'unicycler'; readonly errorRate?: number | null }): ReactElement {
  const [value, setValue] = useState<AssemblySettingsValue>(DEFAULT_ASSEMBLY_SETTINGS);
  return <AssemblySettings assembler={assembler} value={value} onChange={setValue} disabled={false}
    breakdown={breakdown} totalReads={5000} totalBases={4_000_000} expectedErrorRate={errorRate} />;
}

describe('assemblySettingsBody', () => {
  it('sends the evaluated configuration when nothing is changed', () => {
    expect(assemblySettingsBody('flye', DEFAULT_ASSEMBLY_SETTINGS)).toEqual({
      min_read_length: 1000,
      flye: { read_type: 'nano-raw', mode: 'metagenome', min_overlap: 1000, iterations: 1 },
    });
    expect(assemblySettingsBody('unicycler', DEFAULT_ASSEMBLY_SETTINGS)).toEqual({ min_read_length: 1000 });
  });
  it('sends no settings for no assembly or the automatic rule', () => {
    expect(assemblySettingsBody('none', DEFAULT_ASSEMBLY_SETTINGS)).toEqual({});
    expect(assemblySettingsBody('auto', DEFAULT_ASSEMBLY_SETTINGS)).toEqual({});
  });
  it('maps the automatic overlap to null and the genome size to base pairs', () => {
    const body = assemblySettingsBody('flye', { ...DEFAULT_ASSEMBLY_SETTINGS, minOverlap: 'auto', genomeMb: '2.9', mode: 'isolate' });
    expect(body.flye).toEqual({ read_type: 'nano-raw', mode: 'isolate', genome_size_bp: 2_900_000, min_overlap: null, iterations: 1 });
  });
  it('validates the genome size but accepts an empty field', () => {
    expect(genomeSizeError('')).toBeNull();
    expect(genomeSizeError('2.9')).toBeNull();
    expect(genomeSizeError('0.05')).not.toBeNull();
    expect(genomeSizeError('25')).not.toBeNull();
  });
});

describe('AssemblySettings', () => {
  it('shows how many reads the chosen filter keeps and warns below the Flye overlap', async () => {
    const user = userEvent.setup();
    render(<Harness assembler="flye" />);
    expect(screen.getByText(/Keeps 1,725 of 5,000 reads \(34\.5%\)/)).toBeInTheDocument();
    expect(screen.queryByText(/cannot overlap other reads/)).not.toBeInTheDocument();
    await user.selectOptions(screen.getByLabelText('Minimum read length for assembly'), '500');
    expect(screen.getByText(/Keeps 3,000 of 5,000 reads \(60\.0%\)/)).toBeInTheDocument();
    expect(screen.getByText(/cannot overlap other reads in Flye/)).toBeInTheDocument();
    expect(screen.getByText('(changed from the defaults)')).toBeInTheDocument();
    await user.click(screen.getByRole('button', { name: 'Reset to defaults' }));
    expect(screen.getByLabelText('Minimum read length for assembly')).toHaveValue('1000');
  });
  it('estimates coverage from the kept bases and the genome size', async () => {
    const user = userEvent.setup();
    render(<Harness assembler="flye" />);
    expect(screen.getByText(/about 0\.6x, assuming 5 Mb/)).toBeInTheDocument();
    await user.type(screen.getByLabelText('Expected genome size (Mb, optional)'), '3');
    expect(screen.getByText(/about 1\.0x\. In the thesis evaluation/)).toBeInTheDocument();
  });
  it('states the basecaller prediction only when quality scores exist', () => {
    const { unmount } = render(<Harness assembler="flye" errorRate={0.042} />);
    expect(screen.getByText(/predicts about 4\.2% errors/)).toBeInTheDocument();
    unmount();
    render(<Harness assembler="flye" />);
    expect(screen.getByText(/unknown for FASTA input/)).toBeInTheDocument();
  });
  it('offers Unicycler only the read filter and explains why', () => {
    render(<Harness assembler="unicycler" />);
    expect(screen.queryByLabelText('Read type')).not.toBeInTheDocument();
    expect(screen.queryByLabelText('Sample type for Flye')).not.toBeInTheDocument();
    expect(screen.getByText(/has no setting for mixed samples/)).toBeInTheDocument();
  });
  it('does not call onChange while disabled controls are untouched', () => {
    const onChange = vi.fn();
    render(<AssemblySettings assembler="flye" value={DEFAULT_ASSEMBLY_SETTINGS} onChange={onChange} disabled />);
    expect(screen.getByLabelText('Read type')).toBeDisabled();
    expect(onChange).not.toHaveBeenCalled();
  });
});
