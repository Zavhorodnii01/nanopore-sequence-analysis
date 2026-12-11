import { useMemo, useState } from 'react';
import type { ReactElement } from 'react';
import type { Sample, SampleOrigin } from '../types/api';
import { formatBases, formatInteger } from '../utils/format';
import { groupSamples, registrationDay, registrationTime } from '../utils/sampleGroups';
import type { OverviewSort } from '../utils/sampleGroups';
import { EmptyState } from './EmptyState';
import { ErrorNotice } from './ErrorNotice';
import { LoadingBlock } from './LoadingBlock';
import { RiskBadge } from './RiskBadge';

export interface SampleOverviewProps {
  readonly samples: readonly Sample[];
  readonly loading: boolean;
  readonly error: string | null;
  readonly onSelect: (sampleId: number) => void;
  readonly onUpload: () => void;
  readonly onReload: () => void;
}

const ORIGIN_LABEL: Record<SampleOrigin, string> = {
  upload: 'Uploaded file',
  archive: 'Public archive',
  workflow: 'Analysis result',
};

/**
 * Landing screen shown while no sample is open: a short guide and every sample,
 * grouped by the day it was registered, so the user can pick one here.
 */
export function SampleOverview({
  samples,
  loading,
  error,
  onSelect,
  onUpload,
  onReload,
}: SampleOverviewProps): ReactElement {
  const [sort, setSort] = useState<OverviewSort>('newest');
  const groups = useMemo(() => groupSamples(samples, sort), [samples, sort]);

  return (
    <section className="panel" aria-labelledby="overview-title">
      <div className="panel__header">
        <h2 className="panel__title" id="overview-title">
          Your samples
        </h2>
        <div className="panel__actions">
          <button type="button" className="btn btn--small" onClick={onUpload}>
            Upload a file
          </button>
        </div>
      </div>
      <div className="panel__body stack">
        <p className="landing__intro">
          Open a sample to see its virulence and antibiotic-resistance profile. Each sample is
          one sequencing file; analysed samples show a risk level.
        </p>
        <p className="muted small" style={{ margin: 0 }}>
          To add a new file, use Upload sample. To put samples side by side, use Compare samples
          in the left menu.
        </p>

        {error !== null ? (
          <ErrorNotice title="Could not load samples" message={error} onRetry={onReload} />
        ) : null}
        {loading && samples.length === 0 && error === null ? (
          <LoadingBlock label="samples" prominent />
        ) : null}
        {!loading && error === null && samples.length === 0 ? (
          <EmptyState
            message="There are no samples yet."
            hint="Upload a FASTA or FASTQ file to start."
          />
        ) : null}

        {samples.length > 0 ? (
          <>
            <div className="landing__controls">
              <label className="field">
                <span>Sort samples</span>
                <select
                  value={sort}
                  onChange={(event) => {
                    setSort(event.target.value as OverviewSort);
                  }}
                >
                  <option value="newest">Newest first, by date</option>
                  <option value="oldest">Oldest first, by date</option>
                  <option value="name">By name</option>
                </select>
              </label>
            </div>
            {groups.map((group) => (
              <div key={group.title ?? 'all'}>
                {group.title !== null ? (
                  <h3 className="landing__group-title">{group.title}</h3>
                ) : null}
                <div className="table-scroll">
                  <table className="data landing__table">
                    <thead>
                      <tr>
                        <th scope="col">Sample</th>
                        <th scope="col">Source</th>
                        <th scope="col">Organism</th>
                        <th scope="col" className="num">
                          Reads
                        </th>
                        <th scope="col">Risk</th>
                        <th scope="col">Registered</th>
                      </tr>
                    </thead>
                    <tbody>
                      {group.samples.map((sample) => (
                        <tr key={sample.id}>
                          <th scope="row">
                            <button
                              type="button"
                              className="landing__open"
                              onClick={() => {
                                onSelect(sample.id);
                              }}
                            >
                              {sample.sample_name}
                            </button>
                          </th>
                          <td>
                            {sample.origin !== undefined ? ORIGIN_LABEL[sample.origin] : '—'} ·{' '}
                            {sample.source_format.toUpperCase()}
                          </td>
                          <td>{sample.organism ?? <span className="muted">Not recorded</span>}</td>
                          <td className="num">
                            {sample.total_reads > 0 ? (
                              <>
                                {formatInteger(sample.total_reads)}
                                <div className="muted small">{formatBases(sample.total_bases)}</div>
                              </>
                            ) : (
                              <span className="muted">Not analysed</span>
                            )}
                          </td>
                          <td>
                            <RiskBadge level={sample.risk_level} />
                          </td>
                          <td>
                            {sort === 'name'
                              ? `${registrationDay(sample.created_at).label} ${registrationTime(sample.created_at)}`
                              : registrationTime(sample.created_at)}
                          </td>
                        </tr>
                      ))}
                    </tbody>
                  </table>
                </div>
              </div>
            ))}
          </>
        ) : null}
      </div>
    </section>
  );
}
