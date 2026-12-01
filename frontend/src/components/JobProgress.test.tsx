import { describe, expect, it } from 'vitest';
import { render, screen, within } from '@testing-library/react';
import { JobProgress } from './JobProgress';
import { autoFlyePreviewFixture, jobFixture, mixedPreviewFixture } from '../test/fixtures';

/** The stage list must follow what the server decided, not what the form last showed. */
describe('JobProgress assembly decision', () => {
  it('lists the assembly stage when automatic selection chose an assembler', () => {
    render(<JobProgress job={{ ...jobFixture, assembly: autoFlyePreviewFixture }} assemblyEnabled={false} />);
    const progress = screen.getByTestId('job-progress');
    expect(within(within(progress).getByRole('list')).getByText('Assembly')).toBeInTheDocument();
    expect(within(progress).getByTestId('assembly-decision')).toHaveTextContent('Flye (isolate mode');
  });

  it('omits the assembly stage when automatic selection chose none', () => {
    render(<JobProgress job={{ ...jobFixture, assembly: mixedPreviewFixture }} assemblyEnabled />);
    const progress = screen.getByTestId('job-progress');
    expect(within(within(progress).getByRole('list')).queryByText('Assembly')).not.toBeInTheDocument();
  });

  it('falls back to the requested option for a server without the decision field', () => {
    render(<JobProgress job={jobFixture} assemblyEnabled />);
    expect(within(screen.getByRole('list')).getByText('Assembly')).toBeInTheDocument();
    expect(screen.queryByTestId('assembly-decision')).not.toBeInTheDocument();
  });
});
