import { useEffect, useRef, useState } from 'react';
import { getJob } from '../api/client';
import { describeError, isAbortError } from '../api/errors';
import type { JobState, JobStatus } from '../types/api';

const TERMINAL_STATUSES: readonly JobStatus[] = ['succeeded', 'failed', 'cancelled'];

export function isTerminal(status: JobStatus): boolean {
  return TERMINAL_STATUSES.includes(status);
}

export interface JobPolling {
  readonly job: JobState | null;
  readonly error: string | null;
  readonly polling: boolean;
}

/**
 * Polls `GET /api/jobs/{job_id}` until the job reaches a terminal status.
 *
 * `onSettled` fires exactly once per job id, after the terminal poll, and is read
 * through a ref so that an inline arrow function in the caller does not restart
 * polling on every render.
 */
export function useJobPolling(
  jobId: string | null,
  intervalMs = 1500,
  onSettled?: (job: JobState) => void,
): JobPolling {
  const [job, setJob] = useState<JobState | null>(null);
  const [error, setError] = useState<string | null>(null);
  const [polling, setPolling] = useState(false);
  const settledCallback = useRef<((job: JobState) => void) | undefined>(onSettled);
  settledCallback.current = onSettled;

  useEffect(() => {
    if (jobId === null) {
      setJob(null);
      setError(null);
      setPolling(false);
      return;
    }

    let stopped = false;
    let timer: ReturnType<typeof setTimeout> | null = null;
    const controller = new AbortController();
    setPolling(true);
    setError(null);
    setJob(null);

    const poll = async (): Promise<void> => {
      try {
        const next = await getJob(jobId, controller.signal);
        if (stopped) {
          return;
        }
        setJob(next);
        if (isTerminal(next.status)) {
          setPolling(false);
          settledCallback.current?.(next);
          return;
        }
        timer = setTimeout(() => {
          void poll();
        }, intervalMs);
      } catch (cause: unknown) {
        if (stopped || isAbortError(cause)) {
          return;
        }
        setError(describeError(cause));
        setPolling(false);
      }
    };

    void poll();

    return () => {
      stopped = true;
      controller.abort();
      if (timer !== null) {
        clearTimeout(timer);
      }
    };
  }, [jobId, intervalMs]);

  return { job, error, polling };
}
