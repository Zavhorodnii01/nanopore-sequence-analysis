import type { ReactElement } from 'react';
import { useCallback, useEffect, useId, useRef, useState } from 'react';
import { getAroTerm } from '../api/client';
import { describeError, isAbortError } from '../api/errors';
import type { AroTerm } from '../types/api';

export interface AroTooltipProps {
  /** CARD Antibiotic Resistance Ontology accession, for example "ARO:3000979". */
  readonly aroAccession: string;
  /** Drug classes already present on the gene record, shown before the lookup resolves. */
  readonly drugClasses?: readonly string[];
  /** Resistance mechanism already present on the gene record. */
  readonly resistanceMechanism?: string | null;
}

type LookupState =
  | { readonly kind: 'idle' }
  | { readonly kind: 'loading' }
  | { readonly kind: 'loaded'; readonly term: AroTerm }
  | { readonly kind: 'error'; readonly message: string };

/**
 * Shows the ARO accession for an antimicrobial-resistance gene and, on hover or
 * focus, resolves `GET /api/reference/aro/{aro_accession}` for the curated
 * ontology term: name, definition, drug classes and resistance mechanism.
 *
 * Annotation comes from the CARD Antibiotic Resistance Ontology, not from
 * keyword matching on FASTA headers (docs/AUDIT_FINDINGS.md F5, F8).
 */
export function AroTooltip({
  aroAccession,
  drugClasses = [],
  resistanceMechanism = null,
}: AroTooltipProps): ReactElement {
  const [open, setOpen] = useState(false);
  const [state, setState] = useState<LookupState>({ kind: 'idle' });
  const panelId = useId();
  const abortRef = useRef<AbortController | null>(null);

  useEffect(() => {
    return () => {
      abortRef.current?.abort();
    };
  }, []);

  const load = useCallback(() => {
    setOpen(true);
    setState((current) => {
      if (current.kind !== 'idle') {
        return current;
      }
      const controller = new AbortController();
      abortRef.current = controller;
      getAroTerm(aroAccession, controller.signal).then(
        (term) => {
          setState({ kind: 'loaded', term });
        },
        (cause: unknown) => {
          if (isAbortError(cause)) {
            return;
          }
          setState({ kind: 'error', message: describeError(cause) });
        },
      );
      return { kind: 'loading' };
    });
  }, [aroAccession]);

  const close = useCallback(() => {
    setOpen(false);
  }, []);

  const classes = state.kind === 'loaded' ? state.term.drug_classes : drugClasses;
  const mechanism =
    state.kind === 'loaded' ? state.term.resistance_mechanism : resistanceMechanism;

  return (
    <span
      className="aro"
      onMouseEnter={load}
      onMouseLeave={close}
      onFocus={load}
      onBlur={close}
    >
      <button
        type="button"
        className="aro__trigger"
        aria-expanded={open}
        aria-describedby={open ? panelId : undefined}
        onClick={open ? close : load}
      >
        {aroAccession}
      </button>
      {open ? (
        <span className="aro__panel" id={panelId} role="tooltip">
          {state.kind === 'loading' ? <span className="muted">Loading ontology term&#8230;</span> : null}
          {state.kind === 'error' ? (
            <span>
              <span className="aro__name">{aroAccession}</span>
              <span className="aro__definition">
                Ontology lookup failed: {state.message}
              </span>
            </span>
          ) : null}
          {state.kind === 'loaded' ? (
            <span className="aro__name">
              {state.term.aro_name} <span className="muted">({state.term.aro_accession})</span>
            </span>
          ) : null}
          {state.kind === 'loaded' && state.term.definition !== '' ? (
            <span className="aro__definition">{state.term.definition}</span>
          ) : null}
          {classes.length > 0 ? (
            <span>
              <span className="aro__label">Drug classes</span>
              <br />
              {classes.map((drugClass) => (
                <span className="tag tag--card" key={drugClass}>
                  {drugClass}
                </span>
              ))}
            </span>
          ) : null}
          {mechanism !== null && mechanism !== undefined && mechanism !== '' ? (
            <span style={{ display: 'block', marginTop: 4 }}>
              <span className="aro__label">Resistance mechanism</span>
              <br />
              <span className="mono">{mechanism}</span>
            </span>
          ) : null}
          <span style={{ display: 'block', marginTop: 6 }} className="aro__label">
            CARD Antibiotic Resistance Ontology
          </span>
        </span>
      ) : null}
    </span>
  );
}
