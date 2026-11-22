import type { ReactElement } from 'react';
export interface EmptyStateProps {
  readonly message: string;
  readonly hint?: string;
}

/** Explicit "there is nothing here" state, distinct from loading and from error. */
export function EmptyState({ message, hint }: EmptyStateProps): ReactElement {
  return (
    <div className="empty">
      <div>{message}</div>
      {hint !== undefined ? (
        <div className="small muted" style={{ marginTop: 4 }}>
          {hint}
        </div>
      ) : null}
    </div>
  );
}
