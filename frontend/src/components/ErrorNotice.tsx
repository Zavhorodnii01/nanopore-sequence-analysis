import type {ReactNode, ReactElement} from 'react';

export interface ErrorNoticeProps {
  /** Short heading, for example "Could not load samples". */
  readonly title: string;
  /** The user-visible message. Never rendered empty. */
  readonly message: string;
  /** Optional retry handler; renders a Retry button when provided. */
  readonly onRetry?: (() => void) | undefined;
  readonly variant?: 'error' | 'warning' | 'info' | 'success';
  readonly children?: ReactNode;
}

/**
 * Visible failure state. Every failed request in this application renders one of
 * these; there is no code path that swallows an error into an empty view.
 */
export function ErrorNotice({
  title,
  message,
  onRetry,
  variant = 'error',
  children,
}: ErrorNoticeProps): ReactElement {
  return (
    <div className={`notice notice--${variant}`} role="alert">
      <p className="notice__title">{title}</p>
      <p className="notice__body">{message === '' ? 'An unexpected error occurred.' : message}</p>
      {children}
      {onRetry !== undefined ? (
        <p style={{ margin: '6px 0 0' }}>
          <button type="button" className="btn btn--small" onClick={onRetry}>
            Retry
          </button>
        </p>
      ) : null}
    </div>
  );
}
