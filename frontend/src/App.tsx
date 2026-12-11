import { useCallback, useState } from 'react';
import type { ReactElement } from 'react';
import { getHealth, listSamples } from './api/client';
import { ComparePanel } from './components/ComparePanel';
import { HealthBanner } from './components/HealthBanner';
import { SampleDetail } from './components/SampleDetail';
import { SampleList } from './components/SampleList';
import { SampleOverview } from './components/SampleOverview';
import { UploadPanel } from './components/UploadPanel';
import { EnaImportPanel } from './components/EnaImportPanel';
import { useAsyncResource } from './hooks/useAsyncResource';
import { MAX_COMPARE_SAMPLES } from './types/api';
import type { HealthResponse, Sample, SampleDetailResponse } from './types/api';

const loadHealth = (signal: AbortSignal): Promise<HealthResponse> => getHealth(signal);
const loadSamples = (signal: AbortSignal): Promise<Sample[]> => listSamples(signal);

/** Application shell: composes the panels and owns cross-panel selection state. */
export function App(): ReactElement {
  const health = useAsyncResource<HealthResponse>(loadHealth);
  const samples = useAsyncResource<Sample[]>(loadSamples);
  const [selectedId, setSelectedId] = useState<number | null>(null);
  const [comparisonIds, setComparisonIds] = useState<readonly number[]>([]);
  const [sidebarOpen, setSidebarOpen] = useState(true);
  const [page, setPage] = useState<'sample' | 'upload' | 'compare'>('sample');

  const handleUploaded = useCallback(
    (sample: SampleDetailResponse) => {
      setSelectedId(sample.id);
      setPage('sample');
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
      // The compare endpoint takes 2 to MAX_COMPARE_SAMPLES ids; the list disables
      // further checkboxes at the limit, so this guard only covers a stale click.
      return current.length >= MAX_COMPARE_SAMPLES ? current : [...current, sampleId];
    });
  }, []);

  const clearComparison = useCallback(() => {
    setComparisonIds([]);
  }, []);

  const selectSample = useCallback((id: number) => {
    setSelectedId(id);
    setPage('sample');
    samples.reload();
  }, [samples]);

  const showOverview = useCallback(() => {
    setSelectedId(null);
    setPage('sample');
  }, []);

  const compareMode = page === 'compare';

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

      <div className={'app__body' + (sidebarOpen ? '' : ' app__body--sidebar-closed')} id="main">
        {sidebarOpen ? <aside className="column" id="samples-sidebar" aria-label="Samples sidebar">
          <nav className="sidebar-nav" aria-label="Main navigation">
            <button type="button" className={'btn' + (page === 'sample' && selectedId === null ? ' sidebar-nav__active' : '')} aria-current={page === 'sample' && selectedId === null ? 'page' : undefined} onClick={showOverview}>All samples</button>
            <button type="button" className={'btn' + (page === 'upload' ? ' sidebar-nav__active' : '')} aria-current={page === 'upload' ? 'page' : undefined} onClick={() => setPage('upload')}>+ Upload sample</button>
            {compareMode ? (
              <button type="button" className="btn sidebar-nav__active" aria-current="page" onClick={() => setPage('sample')}>Done comparing</button>
            ) : (
              <button type="button" className="btn" onClick={() => setPage('compare')}>Compare samples</button>
            )}
          </nav>
          <SampleList
            samples={samples.data ?? []}
            loading={samples.loading}
            error={samples.error}
            selectedId={selectedId}
            onSelect={selectSample}
            onReload={samples.reload}
            compareMode={compareMode}
            comparisonIds={comparisonIds}
            onToggleComparison={toggleComparison}
          />
          <button type="button" className="btn" aria-controls="samples-sidebar" aria-expanded="true" onClick={() => setSidebarOpen(false)}>Hide samples</button>
        </aside> : null}

        <div className="column">
          {!sidebarOpen ? <button type="button" className="btn" aria-controls="samples-sidebar" aria-expanded="false" onClick={() => setSidebarOpen(true)}>Show samples</button> : null}
          {health.error !== null ? <HealthBanner health={health} /> : null}
          {health.error === null ? <HealthBanner health={health} /> : null}
          {page === 'upload' ? <><UploadPanel onUploaded={handleUploaded} /><EnaImportPanel onImported={selectSample} /></> : null}
          {page === 'sample' && selectedId === null ? (
            <SampleOverview
              samples={samples.data ?? []}
              loading={samples.loading}
              error={samples.error}
              onSelect={selectSample}
              onUpload={() => setPage('upload')}
              onReload={samples.reload}
            />
          ) : null}
          {page === 'sample' && selectedId !== null ? <SampleDetail sampleId={selectedId} onAnalysisComplete={handleAnalysisComplete} onSelectResult={selectSample} /> : null}
          {page === 'compare' ? <ComparePanel sampleIds={comparisonIds} onClear={clearComparison} /> : null}
        </div>
      </div>
      <footer className="app__footer">
        Nazarii Zavhorodnii · Master&apos;s thesis, Wrocław University of Science and Technology,
        2026 · Supervisor: Anna Górska
      </footer>
    </div>
  );
}
