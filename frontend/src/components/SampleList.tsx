import type { ReactElement } from 'react';
import { MAX_COMPARE_SAMPLES } from '../types/api';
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
  /**
   * In compare mode each row is a checkbox that adds the sample to the comparison;
   * otherwise there are no checkboxes and a click opens the sample.
   */
  readonly compareMode: boolean;
  /** Sample ids selected for comparison. */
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
  compareMode,
  comparisonIds,
  onToggleComparison,
}: SampleListProps): ReactElement {
  const atLimit = comparisonIds.length >= MAX_COMPARE_SAMPLES;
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
        {compareMode ? (
          <p className="compare-mode" role="note">
            <strong>Compare mode.</strong> Tick 2 to {MAX_COMPARE_SAMPLES} samples to compare
            them. Selected: {comparisonIds.length}.
          </p>
        ) : null}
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
              const selected = !compareMode && sample.id === selectedId;
              const inComparison = comparisonIds.includes(sample.id);
              const summary = (
                <>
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
                </>
              );
              return (
                <li className="sample-list__item" key={sample.id}>
                  {compareMode ? (
                    <label
                      className={
                        'sample-list__row' + (inComparison ? ' sample-list__row--selected' : '')
                      }
                    >
                      <input
                        type="checkbox"
                        checked={inComparison}
                        disabled={!inComparison && atLimit}
                        onChange={() => {
                          onToggleComparison(sample.id);
                        }}
                        aria-label={`Include ${sample.sample_name} in the comparison`}
                        style={{ marginTop: 3 }}
                      />
                      <div className="sample-list__button">{summary}</div>
                    </label>
                  ) : (
                    <div
                      className={
                        'sample-list__row' + (selected ? ' sample-list__row--selected' : '')
                      }
                    >
                      <button
                        type="button"
                        className="sample-list__button"
                        aria-current={selected ? 'true' : undefined}
                        onClick={() => {
                          onSelect(sample.id);
                        }}
                      >
                        {summary}
                      </button>
                    </div>
                  )}
                </li>
              );
            })}
          </ul>
        ) : null}
      </div>
    </section>
  );
}
