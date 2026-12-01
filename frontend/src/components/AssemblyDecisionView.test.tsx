import { describe, expect, it } from 'vitest';
import { render, screen } from '@testing-library/react';
import { AssemblyDecisionView, MIXED_OR_UNKNOWN_EXPLANATION, NOT_CLINICAL_NOTE } from './AssemblyDecisionView';
import { autoFlyePreviewFixture, mixedPreviewFixture } from '../test/fixtures';
import type { AssemblyDecision } from '../types/api';

/**
 * The property under test: an automatic decision is never shown without its numbers, the
 * rule it applied and the statement that the cut-offs are provisional and not clinical; a
 * user's own choice is not dressed up as an automatic, threshold-backed one.
 */
const userFlye: AssemblyDecision = {
  requested: 'flye',
  selected: 'flye',
  decided_by: 'user',
  sample_composition: null,
  genome_size_bp: null,
  estimated_coverage: null,
  assembler_input_bases: null,
  min_read_length: 1000,
  reason: 'chosen by the user: Flye assembles the reads before the search',
  thresholds: null,
  provisional: false,
  threshold_basis: null,
  flye_mode: 'metagenome',
  flye_genome_size: '5m',
  outcome: null,
};

describe('AssemblyDecisionView', () => {
  it('states the rule, the estimate and its provisional, non-clinical basis', () => {
    render(<AssemblyDecisionView decision={autoFlyePreviewFixture} title="Preview" />);
    expect(screen.getByText('Automatic, provisional rule')).toBeInTheDocument();
    expect(
      screen.getByText('below 10x: no assembly; 10x to below 25x: Flye; 25x and above: Unicycler'),
    ).toBeInTheDocument();
    expect(screen.getByText(/≈ 15\.2x \(estimate; depends on the genome size\)/)).toBeInTheDocument();
    expect(screen.getByText(/in reads ≥ 1,000 bp/)).toBeInTheDocument();
    expect(screen.getByText('Single isolate (declared)')).toBeInTheDocument();
    expect(screen.getByText('Provisional thresholds')).toBeInTheDocument();
    expect(screen.getByText(NOT_CLINICAL_NOTE)).toBeInTheDocument();
    expect(screen.queryByText(MIXED_OR_UNKNOWN_EXPLANATION)).not.toBeInTheDocument();
  });

  it('explains mixed or unknown samples without claiming they are mixed', () => {
    render(<AssemblyDecisionView decision={mixedPreviewFixture} title="Preview" />);
    expect(screen.getByText('Mixed or unknown (declared)')).toBeInTheDocument();
    expect(screen.getByText('Unknown')).toBeInTheDocument();
    expect(screen.getByText(MIXED_OR_UNKNOWN_EXPLANATION)).toBeInTheDocument();
  });

  it('shows a user choice as the user’s, without thresholds', () => {
    render(<AssemblyDecisionView decision={userFlye} title="Job" />);
    expect(screen.getByText('Chosen by user')).toBeInTheDocument();
    expect(screen.getByText('Flye (metagenome mode, --genome-size 5m)')).toBeInTheDocument();
    expect(screen.queryByText('Provisional thresholds')).not.toBeInTheDocument();
    expect(screen.queryByText('Rule')).not.toBeInTheDocument();
  });

  it('reports a failed assembly outcome', () => {
    render(
      <AssemblyDecisionView
        decision={{
          ...userFlye,
          outcome: {
            status: 'flye_failed',
            searched: 'input sequences',
            contigs: null,
            n50: null,
            total_bases: null,
            error: 'no contigs',
          },
        }}
        title="Job"
      />,
    );
    expect(screen.getByText('input sequences')).toBeInTheDocument();
    expect(screen.getByText('no contigs')).toBeInTheDocument();
  });
});
