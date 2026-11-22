import type { ReactElement } from 'react';
export interface LoadingBlockProps {
  /** What is being loaded, for example "classification". */
  readonly label: string;
}

/** Indeterminate loading state with an accessible live region. */
export function LoadingBlock({ label }: LoadingBlockProps): ReactElement {
  return (
    <div className="loading" role="status" aria-live="polite">
      <span className="loading__bar" aria-hidden="true">
        <span />
      </span>
      <span>Loading {label}…</span>
    </div>
  );
}
