/**
 * Error taxonomy for API access. Every failure path in `client.ts` throws one of
 * these, so components can render a specific, user-visible message instead of an
 * empty view.
 */

/** The server was reached and answered with a non-2xx status. */
export class ApiError extends Error {
  readonly status: number;
  readonly detail: string;
  readonly url: string;

  constructor(status: number, detail: string, url: string) {
    super(`HTTP ${String(status)} from ${url}: ${detail}`);
    this.name = 'ApiError';
    this.status = status;
    this.detail = detail;
    this.url = url;
  }
}

/** The server could not be reached at all (backend down, DNS, CORS, offline). */
export class NetworkError extends Error {
  readonly url: string;

  constructor(url: string, cause?: unknown) {
    super(
      `Cannot reach the API at ${url}. Check that the backend is running on ` +
        `http://localhost:8000 (uvicorn nanopore_pipeline.api.app:app --reload).`,
    );
    this.name = 'NetworkError';
    this.url = url;
    if (cause !== undefined) {
      this.cause = cause;
    }
  }
}

/** A 2xx response whose body was not the JSON the contract specifies. */
export class ParseError extends Error {
  readonly url: string;

  constructor(url: string, cause?: unknown) {
    super(`The API response from ${url} was not valid JSON.`);
    this.name = 'ParseError';
    this.url = url;
    if (cause !== undefined) {
      this.cause = cause;
    }
  }
}

/** Client-side validation failure (for example an unsupported upload extension). */
export class ValidationError extends Error {
  constructor(message: string) {
    super(message);
    this.name = 'ValidationError';
  }
}

/** True when a rejection is an abort caused by unmounting or by a superseded request. */
export function isAbortError(error: unknown): boolean {
  return error instanceof DOMException && error.name === 'AbortError';
}

/**
 * Human-readable message for any thrown value. Never returns an empty string, so
 * a caller can always render something.
 */
export function describeError(error: unknown): string {
  if (error instanceof ApiError) {
    if (error.status === 404) {
      return `Not found (404): ${error.detail}`;
    }
    if (error.status === 413) {
      return `File too large (413): ${error.detail}`;
    }
    if (error.status === 415) {
      return `Unsupported file format (415): ${error.detail}`;
    }
    if (error.status >= 500) {
      return `Server error (${String(error.status)}): ${error.detail}`;
    }
    return `${error.detail} (HTTP ${String(error.status)})`;
  }
  if (error instanceof NetworkError || error instanceof ParseError || error instanceof ValidationError) {
    return error.message;
  }
  if (error instanceof Error && error.message !== '') {
    return error.message;
  }
  return 'An unexpected error occurred.';
}
