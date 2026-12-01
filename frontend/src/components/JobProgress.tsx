import type { ReactElement } from 'react';
import type { JobStage, JobState } from '../types/api';
import { formatStage, formatTimestamp } from '../utils/format';
import { AssemblyDecisionView } from './AssemblyDecisionView';
import { ErrorNotice } from './ErrorNotice';

export interface JobProgressProps {
  readonly job: JobState | null;
  /** Message from a failed poll request, as opposed to a failed job. */
  readonly pollError?: string | null;
  /** True while the poller is running. */
  readonly polling?: boolean;
  /** Include the optional assembly stage only when it was requested. The job's own
   *  `assembly` decision, when present, takes precedence. */
  readonly assemblyEnabled?: boolean;
  readonly onDismiss?: (() => void) | undefined;
}

const STAGES: readonly JobStage[] = [
  'read_statistics',
  'assembly',
  'alignment_virulence',
  'alignment_amr',
  'classification',
  'report',
  'done',
];

/**
 * Progress read-out for `POST /api/samples/{id}/analyse` -> `GET /api/jobs/{job_id}`.
 * Renders the determinate progress bar, the current pipeline stage and any error.
 */
export function JobProgress({
  job,
  pollError = null,
  polling = false,
  assemblyEnabled = false,
  onDismiss,
}: JobProgressProps): ReactElement | null {
  if (pollError !== null) {
    return (
      <ErrorNotice
        title="Lost contact with the analysis job"
        message={pollError}
        onRetry={onDismiss}
      />
    );
  }

  if (job === null) {
    if (!polling) {
      return null;
    }
    return (
      <div className="job" role="status" aria-live="polite">
        <div className="job__head">
          <span className="job__status job__status--queued">Submitting</span>
          <span className="muted small">Waiting for the first job status…</span>
        </div>
      </div>
    );
  }

  const percent = Math.max(0, Math.min(100, job.progress * 100));
  // The server's decision (automatic or not) says whether an assembler actually runs.
  const assemblyRuns =
    job.assembly !== undefined && job.assembly !== null
      ? job.assembly.selected !== 'none'
      : assemblyEnabled;
  const stages = STAGES.filter(
    (stage) => stage !== 'assembly' || assemblyRuns || job.stage === 'assembly',
  );
  const activeIndex = stages.indexOf(job.stage);
  const failed = job.status === 'failed' || job.status === 'cancelled';
  const succeeded = job.status === 'succeeded';

  return (
    <div className="job" data-testid="job-progress">
      <div className="job__head">
        <span className={`job__status job__status--${job.status}`}>{job.status}</span>
        <span>{formatStage(job.stage)}</span>
        <span className="job__id mono">{job.job_id}</span>
      </div>

      <div
        className="progress"
        role="progressbar"
        aria-valuemin={0}
        aria-valuemax={100}
        aria-valuenow={Math.round(percent)}
        aria-valuetext={`${String(Math.round(percent))}% — ${formatStage(job.stage)}`}
        aria-label="Analysis progress"
      >
        <div
          className={
            'progress__fill' +
            (failed ? ' progress__fill--failed' : '') +
            (succeeded ? ' progress__fill--succeeded' : '')
          }
          style={{ width: `${String(failed ? 100 : percent)}%` }}
        />
      </div>

      <ul className="job__stages">
        {stages.map((stage, index) => {
          const done = activeIndex > index || succeeded;
          const active = activeIndex === index && !succeeded;
          return (
            <li
              key={stage}
              className={
                'job__stage' + (active ? ' job__stage--active' : done ? ' job__stage--done' : '')
              }
            >
              {formatStage(stage)}
            </li>
          );
        })}
      </ul>

      <div className="row small muted" style={{ marginTop: 5 }}>
        <span>{Math.round(percent)}% complete</span>
        <span>started {formatTimestamp(job.started_at)}</span>
        {job.finished_at !== null ? <span>finished {formatTimestamp(job.finished_at)}</span> : null}
        {onDismiss !== undefined && (succeeded || failed) ? (
          <button type="button" className="btn btn--small" onClick={onDismiss}>
            Dismiss
          </button>
        ) : null}
      </div>

      {job.assembly !== undefined && job.assembly !== null ? (
        <div style={{ marginTop: 8 }}>
          <AssemblyDecisionView
            decision={job.assembly}
            title={succeeded ? 'Assembly in this run' : 'Assembly decision for this run'}
          />
        </div>
      ) : null}

      {job.error !== null ? (
        <div style={{ marginTop: 8 }}>
          <ErrorNotice title="Analysis failed" message={job.error} />
        </div>
      ) : null}
    </div>
  );
}
