import type { ReactElement } from 'react';
export interface LoadingBlockProps {
  /** What is being loaded, for example "classification". */
  readonly label: string;
  /** Replaces the default "Loading {label}…" text, e.g. "Calculating read statistics…". */
  readonly text?: string;
  /** A full-width bar for waits the user should not miss (a whole sample, a workflow step). */
  readonly prominent?: boolean;
}

/** Indeterminate loading state with an accessible live region. */
export function LoadingBlock({ label, text, prominent = false }: LoadingBlockProps): ReactElement {
  return (
    <div className={'loading' + (prominent ? ' loading--prominent' : '')} role="status" aria-live="polite">
      <span className="loading__bar" aria-hidden="true">
        <span />
      </span>
      <span>{text ?? `Loading ${label}…`}</span>
    </div>
  );
}
