import { useCallback, useEffect, useState } from 'react';
import { describeError, isAbortError } from '../api/errors';

export interface AsyncResource<T> {
  readonly data: T | null;
  readonly loading: boolean;
  /** User-visible message; `null` when there is no error. */
  readonly error: string | null;
  readonly reload: () => void;
}

type Loader<T> = (signal: AbortSignal) => Promise<T>;

interface InternalState<T> {
  data: T | null;
  loading: boolean;
  error: string | null;
}

/**
 * Runs an abortable loader and exposes explicit loading / error / data states.
 *
 * Pass `null` to disable (for example when no sample is selected). The loader
 * must be referentially stable - wrap it in `useCallback` in the caller - because
 * a new function identity re-runs the request.
 */
export function useAsyncResource<T>(loader: Loader<T> | null): AsyncResource<T> {
  const [state, setState] = useState<InternalState<T>>({
    data: null,
    loading: loader !== null,
    error: null,
  });
  const [reloadToken, setReloadToken] = useState(0);

  useEffect(() => {
    if (loader === null) {
      setState({ data: null, loading: false, error: null });
      return;
    }
    const controller = new AbortController();
    let cancelled = false;
    setState((previous) => ({ data: previous.data, loading: true, error: null }));

    loader(controller.signal).then(
      (data) => {
        if (!cancelled) {
          setState({ data, loading: false, error: null });
        }
      },
      (cause: unknown) => {
        if (cancelled || isAbortError(cause)) {
          return;
        }
        setState({ data: null, loading: false, error: describeError(cause) });
      },
    );

    return () => {
      cancelled = true;
      controller.abort();
    };
  }, [loader, reloadToken]);

  const reload = useCallback(() => {
    setReloadToken((token) => token + 1);
  }, []);

  return { data: state.data, loading: state.loading, error: state.error, reload };
}
