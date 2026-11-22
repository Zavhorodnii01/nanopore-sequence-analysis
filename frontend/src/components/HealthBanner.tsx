import type { ReactElement } from 'react';
import type { AsyncResource } from '../hooks/useAsyncResource';
import type { HealthResponse } from '../types/api';
import { formatInteger } from '../utils/format';
import { ErrorNotice } from './ErrorNotice';

export interface HealthBannerProps {
  readonly health: AsyncResource<HealthResponse>;
}

/**
 * `GET /api/health`. When the backend is unreachable this is the component that
 * says so explicitly, with the command needed to start it, rather than leaving
 * the application looking merely empty.
 */
export function HealthBanner({ health }: HealthBannerProps): ReactElement {
  if (health.error !== null) {
    return (
      <ErrorNotice
        title="Backend unavailable"
        message={health.error}
        onRetry={health.reload}
        variant="error"
      >
        <p className="notice__body small mono" style={{ marginTop: 4 }}>
          uvicorn nanopore_pipeline.api.app:app --reload --port 8000
        </p>
      </ErrorNotice>
    );
  }

  if (health.data === null) {
    return (
      <div className="notice notice--info" role="status">
        <p className="notice__body">Contacting the API&#8230;</p>
      </div>
    );
  }

  const { data } = health;
  const tools = Object.entries(data.tools);
  const databases = Object.entries(data.reference_databases);

  return (
    <section className="panel" aria-labelledby="health-title">
      <div className="panel__header">
        <h2 className="panel__title" id="health-title">
          System status
        </h2>
      </div>
      <div className="panel__body">
        <div className="health">
          <span>
            <span className="health__dot health__dot--ok" />
            API {data.status} <span className="health__value">v{data.version}</span>
          </span>
          <span>
            <span
              className={
                'health__dot ' +
                (data.database === 'connected' ? 'health__dot--ok' : 'health__dot--down')
              }
            />
            database {data.database}
          </span>
          {databases.map(([name, status]) => (
            <span key={name}>
              <span
                className={
                  'health__dot ' + (status.loaded ? 'health__dot--ok' : 'health__dot--down')
                }
              />
              {name.toUpperCase()}{' '}
              <span className="health__value">{formatInteger(status.records)}</span> records
            </span>
          ))}
          {tools.map(([name, version]) => (
            <span key={name}>
              <span
                className={
                  'health__dot ' + (version === null ? 'health__dot--absent' : 'health__dot--ok')
                }
              />
              {name}{' '}
              <span className="health__value">
                {version === null ? 'not installed' : toolVersion(name, version)}
              </span>
            </span>
          ))}
        </div>
      </div>
    </section>
  );
}

/** Tools report their version with their own name in front ("diamond version 2.1.24");
 *  drop that prefix so each chip reads "diamond 2.1.24". */
function toolVersion(name: string, version: string): string {
  const lower = version.toLowerCase();
  let rest = lower.startsWith(name.toLowerCase()) ? version.slice(name.length) : version;
  rest = rest.replace(/^[\s:]*(version\s*)?/i, '');
  return rest === '' ? version : rest;
}
