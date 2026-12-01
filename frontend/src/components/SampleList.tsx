import type { ReactElement } from 'react';
import type { Sample } from '../types/api';
import { formatBases, formatInteger, formatNumber, formatTimestamp } from '../utils/format';
import { EmptyState } from './EmptyState';
import { ErrorNotice } from './ErrorNotice';
import { LoadingBlock } from './LoadingBlock';
import { RiskBadge } from './RiskBadge';

export interface SampleListProps {
  readonly samples: readonly Sample[];
  readonly loading: boolean;
  readonly error: string | null;
  readonly selectedId: number | null;
  readonly onSelect: (sampleId: number) => void;
  readonly onReload: () => void;
  /** Sample ids selected for comparison, rendered as checkboxes. */
  readonly comparisonIds: readonly number[];
  readonly onToggleComparison: (sampleId: number) => void;
}

/**
 * `GET /api/samples`. One row per sample with read statistics and risk level.
 * Loading, error and empty are three distinct visible states.
 */
export function SampleList({
  samples,
  loading,
  error,
  selectedId,
  onSelect,
  onReload,
  comparisonIds,
  onToggleComparison,
}: SampleListProps): ReactElement {
  return (
    <section className="panel" aria-labelledby="sample-list-title">
      <div className="panel__header">
        <h2 className="panel__title" id="sample-list-title">
          Samples
        </h2>
        <div className="panel__actions">
          <span className="muted small mono">{samples.length} loaded</span>
          <button type="button" className="btn btn--small" onClick={onReload} disabled={loading}>
            Refresh
          </button>
        </div>
      </div>

      <div className="panel__body panel__body--flush">
        {error !== null ? (
          <div style={{ padding: 10 }}>
            <ErrorNotice title="Could not load samples" message={error} onRetry={onReload} />
          </div>
        ) : null}

        {loading && samples.length === 0 && error === null ? (
          <div style={{ padding: 10 }}>
            <LoadingBlock label="samples" />
          </div>
        ) : null}

        {!loading && error === null && samples.length === 0 ? (
          <EmptyState
            message="No samples in the database."
            hint="Upload a FASTA or FASTQ file to get started."
          />
        ) : null}

        {samples.length > 0 ? (
          <ul className="sample-list">
            {samples.map((sample) => {
              const selected = sample.id === selectedId;
              const inComparison = comparisonIds.includes(sample.id);
              return (
                <li className="sample-list__item" key={sample.id}>
                  <div
                    className={
                      'sample-list__row' + (selected ? ' sample-list__row--selected' : '')
                    }
                  >
                    <input
                      type="checkbox"
                      checked={inComparison}
                      onChange={() => {
                        onToggleComparison(sample.id);
                      }}
                      aria-label={`Include ${sample.sample_name} in the comparison`}
                      style={{ marginTop: 3 }}
                    />
                    <button
                      type="button"
                      className="sample-list__button"
                      aria-current={selected ? 'true' : undefined}
                      onClick={() => {
                        onSelect(sample.id);
                      }}
                    >
                      <div className="row" style={{ gap: 6, justifyContent: 'space-between' }}>
                        <span className="sample-list__name">{sample.sample_name}</span>
                        <RiskBadge level={sample.risk_level} />
                      </div>
                      <div className="sample-list__meta">
                        #{sample.id} · {sample.source_format.toUpperCase()} ·{' '}
                        {sample.total_reads > 0 ? `${formatInteger(sample.total_reads)} reads · ${formatBases(sample.total_bases)}` : 'Statistics available after analysis'}
                      </div>
                      {sample.total_reads > 0 ? <div className="sample-list__meta">
                        N50 {formatInteger(sample.n50)} · mean{' '}
                        {formatNumber(sample.mean_read_length, 0)} bp · GC{' '}
                        {formatNumber(sample.mean_gc_content, 1)}%
                      </div> : null}
                      <div className="sample-list__meta muted">
                        Registered: {formatTimestamp(sample.created_at)}
                      </div>
                    </button>
                  </div>
                </li>
              );
            })}
          </ul>
        ) : null}
      </div>
    </section>
  );
}
