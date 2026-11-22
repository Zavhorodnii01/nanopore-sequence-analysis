import { useCallback, useState } from 'react';
import type { ReactElement } from 'react';
import { getHealth, listSamples } from './api/client';
import { ComparePanel } from './components/ComparePanel';
import { HealthBanner } from './components/HealthBanner';
import { SampleDetail } from './components/SampleDetail';
import { SampleList } from './components/SampleList';
import { UploadPanel } from './components/UploadPanel';
import { useAsyncResource } from './hooks/useAsyncResource';
import type { HealthResponse, Sample, SampleDetailResponse } from './types/api';

const loadHealth = (signal: AbortSignal): Promise<HealthResponse> => getHealth(signal);
const loadSamples = (signal: AbortSignal): Promise<Sample[]> => listSamples(signal);

/** Application shell: composes the panels and owns cross-panel selection state. */
export function App(): ReactElement {
  const health = useAsyncResource<HealthResponse>(loadHealth);
  const samples = useAsyncResource<Sample[]>(loadSamples);
  const [selectedId, setSelectedId] = useState<number | null>(null);
  const [comparisonIds, setComparisonIds] = useState<readonly number[]>([]);

  const handleUploaded = useCallback(
    (sample: SampleDetailResponse) => {
      setSelectedId(sample.id);
      samples.reload();
    },
    [samples],
  );

  // A settled job may have changed the sample's risk level, so refresh the list.
  const handleAnalysisComplete = useCallback(() => {
    samples.reload();
  }, [samples]);

  const toggleComparison = useCallback((sampleId: number) => {
    setComparisonIds((current) => {
      if (current.includes(sampleId)) {
        return current.filter((id) => id !== sampleId);
      }
      // Keep at most two; the compare endpoint takes a pair.
      return [...current, sampleId].slice(-2);
    });
  }, []);

  const clearComparison = useCallback(() => {
    setComparisonIds([]);
  }, []);

  return (
    <div className="app">
      <a className="skip-link" href="#main">
        Skip to main content
      </a>
      <header className="app__header">
        <span className="brand__mark" aria-hidden="true">
          <svg width="20" height="20" viewBox="0 0 24 24" fill="none" stroke="currentColor" strokeWidth="2" strokeLinecap="round">
            <path d="M7 3c0 6 10 6 10 12s-10 3-10 6M17 3c0 6-10 6-10 12s10 3 10 6" />
            <path d="M8.5 6.5h7M8.5 17.5h7" />
          </svg>
        </span>
        <div className="brand__text">
          <h1 className="app__title">Nanopore Pathogenicity Pipeline</h1>
          <span className="app__subtitle">
            Virulence (VFDB) and antimicrobial resistance (CARD / ARO) readout
          </span>
        </div>
        <span className="app__version">
          {health.data !== null ? `api v${health.data.version}` : 'api unknown'}
        </span>
      </header>

      <div className="app__body" id="main">
        <div className="column">
          {/* Pinned to the top only when the backend is down; otherwise it is reference
              information and sits below the panels that are used. */}
          {health.error !== null ? <HealthBanner health={health} /> : null}
          <SampleList
            samples={samples.data ?? []}
            loading={samples.loading}
            error={samples.error}
            selectedId={selectedId}
            onSelect={setSelectedId}
            onReload={samples.reload}
            comparisonIds={comparisonIds}
            onToggleComparison={toggleComparison}
          />
          <UploadPanel onUploaded={handleUploaded} />
          {health.error === null ? <HealthBanner health={health} /> : null}
        </div>

        <div className="column">
          <SampleDetail sampleId={selectedId} onAnalysisComplete={handleAnalysisComplete} />
          <ComparePanel sampleIds={comparisonIds} onClear={clearComparison} />
        </div>
      </div>
    </div>
  );
}
