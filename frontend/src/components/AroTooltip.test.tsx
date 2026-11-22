import { beforeEach, describe, expect, it, vi } from 'vitest';
import { render, screen, waitFor } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { AroTooltip } from './AroTooltip';
import type { AroTerm } from '../types/api';

/**
 * The scientific property under test: AMR annotation in this project comes from
 * the CARD Antibiotic Resistance Ontology, resolved by accession, and NOT from
 * keyword matching on FASTA headers (docs/AUDIT_FINDINGS.md F5, F8). This
 * component is the only place a reader sees that provenance, so these tests pin
 * four things:
 *
 *   1. the ontology term replaces the values carried on the gene row once the
 *      lookup resolves — otherwise the UI would keep showing the unresolved
 *      annotation and the ontology would be decorative;
 *   2. a failed lookup says so instead of silently falling back to something
 *      that looks curated;
 *   3. the accession is always visible, so a claim can be checked against CARD;
 *   4. the panel names CARD as the source.
 *
 * The term values below are the real record for ARO:3000979 in this
 * repository's own data/card/aro.owl, not invented text.
 */

const TEM_116: AroTerm = {
  aro_accession: 'ARO:3000979',
  aro_name: 'TEM-116',
  definition: 'TEM-116 is a broad-spectrum beta-lactamase found in many species of bacteria.',
  drug_classes: ['cephalosporin', 'penam'],
  resistance_mechanism: 'antibiotic inactivation',
};

const mockGetAroTerm = vi.fn();

vi.mock('../api/client', () => ({
  getAroTerm: (accession: string, signal?: AbortSignal) =>
    mockGetAroTerm(accession, signal),
}));

describe('AroTooltip', () => {
  beforeEach(() => {
    mockGetAroTerm.mockReset();
  });

  it('shows the accession before any lookup, so the claim is checkable', () => {
    mockGetAroTerm.mockResolvedValue(TEM_116);
    render(<AroTooltip aroAccession="ARO:3000979" />);

    // Visible without hovering: the accession is the identifier a reader takes to CARD.
    expect(screen.getByRole('button', { name: 'ARO:3000979' })).toBeInTheDocument();
    // Nothing is fetched until the user asks for it.
    expect(mockGetAroTerm).not.toHaveBeenCalled();
  });

  it('resolves the ontology term and prefers it over the gene row values', async () => {
    mockGetAroTerm.mockResolvedValue(TEM_116);
    const user = userEvent.setup();
    render(
      <AroTooltip
        aroAccession="ARO:3000979"
        // Deliberately different from the ontology record: if the component
        // showed these instead, the ontology lookup would be decorative.
        drugClasses={['stale-class-from-gene-row']}
        resistanceMechanism="stale-mechanism-from-gene-row"
      />,
    );

    await user.hover(screen.getByRole('button', { name: 'ARO:3000979' }));

    await waitFor(() => {
      expect(screen.getByRole('tooltip')).toBeInTheDocument();
    });
    expect(mockGetAroTerm).toHaveBeenCalledWith('ARO:3000979', expect.anything());

    const panel = screen.getByRole('tooltip');
    // The curated name and definition are shown.
    expect(panel).toHaveTextContent('TEM-116');
    expect(panel).toHaveTextContent(/broad-spectrum beta-lactamase/);
    // Ontology values win.
    expect(panel).toHaveTextContent('cephalosporin');
    expect(panel).toHaveTextContent('penam');
    expect(panel).toHaveTextContent('antibiotic inactivation');
    // The row values are gone.
    expect(panel).not.toHaveTextContent('stale-class-from-gene-row');
    expect(panel).not.toHaveTextContent('stale-mechanism-from-gene-row');
  });

  it('names CARD as the source of the annotation', async () => {
    mockGetAroTerm.mockResolvedValue(TEM_116);
    const user = userEvent.setup();
    render(<AroTooltip aroAccession="ARO:3000979" />);

    await user.hover(screen.getByRole('button', { name: 'ARO:3000979' }));
    await waitFor(() => {
      expect(screen.getByRole('tooltip')).toHaveTextContent(
        /CARD Antibiotic Resistance Ontology/,
      );
    });
  });

  it('discloses a failed lookup rather than presenting stale values as curated', async () => {
    mockGetAroTerm.mockRejectedValue(new Error('503 Service Unavailable'));
    const user = userEvent.setup();
    render(
      <AroTooltip
        aroAccession="ARO:3000979"
        drugClasses={['cephalosporin']}
        resistanceMechanism="antibiotic inactivation"
      />,
    );

    await user.hover(screen.getByRole('button', { name: 'ARO:3000979' }));

    await waitFor(() => {
      expect(screen.getByRole('tooltip')).toHaveTextContent(/Ontology lookup failed/);
    });
    // The failure must be stated. The gene-row values may still be shown, but
    // the reader has been told the ontology was not consulted.
    expect(screen.getByRole('tooltip')).toHaveTextContent('503 Service Unavailable');
  });

  it('does not re-fetch a term it has already resolved', async () => {
    mockGetAroTerm.mockResolvedValue(TEM_116);
    const user = userEvent.setup();
    render(<AroTooltip aroAccession="ARO:3000979" />);

    const trigger = screen.getByRole('button', { name: 'ARO:3000979' });
    await user.hover(trigger);
    await waitFor(() => expect(screen.getByRole('tooltip')).toHaveTextContent('TEM-116'));
    await user.unhover(trigger);  // close
    await user.hover(trigger);    // open again

    await waitFor(() => expect(screen.getByRole('tooltip')).toBeInTheDocument());
    expect(mockGetAroTerm).toHaveBeenCalledTimes(1);
  });
});
