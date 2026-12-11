import { describe, expect, it, vi } from 'vitest';
import { render, screen } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { SampleList } from './SampleList';
import { sampleFixture } from '../test/fixtures';
import type { Sample } from '../types/api';

/** W4 (supervisor, 10 Dec): tick boxes only in compare mode; otherwise a click opens. */

const samples: Sample[] = Array.from({ length: 7 }, (_, index) => ({
  ...sampleFixture, id: index + 1, sample_name: `sample_${String(index + 1)}`,
}));

function renderList(compareMode: boolean, comparisonIds: number[] = []) {
  const props = {
    samples, loading: false, error: null, selectedId: null, onSelect: vi.fn(), onReload: vi.fn(),
    compareMode, comparisonIds, onToggleComparison: vi.fn(),
  };
  render(<SampleList {...props} />);
  return props;
}

describe('SampleList', () => {
  it('has no tick boxes outside compare mode, and a click opens the sample', async () => {
    const user = userEvent.setup();
    const props = renderList(false);
    expect(screen.queryAllByRole('checkbox')).toHaveLength(0);
    expect(screen.queryByText(/Compare mode/)).not.toBeInTheDocument();
    await user.click(screen.getByRole('button', { name: /sample_2/ }));
    expect(props.onSelect).toHaveBeenCalledWith(2);
    expect(props.onToggleComparison).not.toHaveBeenCalled();
  });

  it('in compare mode, clicking a row ticks it for the comparison instead of opening it', async () => {
    const user = userEvent.setup();
    const props = renderList(true, [1]);
    expect(screen.getByText(/Compare mode/)).toBeInTheDocument();
    expect(screen.getAllByRole('checkbox')).toHaveLength(7);
    expect(screen.getByRole('checkbox', { name: 'Include sample_1 in the comparison' })).toBeChecked();
    await user.click(screen.getByText('sample_3'));
    expect(props.onToggleComparison).toHaveBeenCalledWith(3);
    expect(props.onSelect).not.toHaveBeenCalled();
  });

  it('allows up to six samples and disables the rest at the limit', () => {
    renderList(true, [1, 2, 3, 4, 5, 6]);
    expect(screen.getByRole('checkbox', { name: 'Include sample_6 in the comparison' })).toBeEnabled();
    expect(screen.getByRole('checkbox', { name: 'Include sample_7 in the comparison' })).toBeDisabled();
  });
});
