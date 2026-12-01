import { useEffect, useRef, useState } from 'react';
import type { ReactElement } from 'react';
import { cancelEnaImport, getEnaImport, previewEna, startEna } from '../api/client';
import type { EnaImport, EnaPreview } from '../api/client';
import { describeError } from '../api/errors';
import { ErrorNotice } from './ErrorNotice';

/** Preview an ENA run before the server downloads it to its own disk. */
export function EnaImportPanel({ onImported }: { readonly onImported: (id: number) => void }): ReactElement {
  const [source, setSource] = useState('');
  const [preview, setPreview] = useState<EnaPreview | null>(null);
  const [job, setJob] = useState<EnaImport | null>(null);
  const [busy, setBusy] = useState(false);
  const [duplicate, setDuplicate] = useState(false);
  const [error, setError] = useState<string | null>(null);
  const delivered = useRef<string | null>(null);
  const callback = useRef(onImported);
  callback.current = onImported;
  const active = job?.status === 'queued' || job?.status === 'running';
  const jobId = job?.import_id;

  useEffect(() => {
    if (!jobId || !active) return;
    const timer = window.setInterval(() => {
      void getEnaImport(jobId).then((updated) => {
        setJob(updated);
        if (updated.status === 'succeeded' && updated.sample_id !== null && delivered.current !== updated.import_id) {
          delivered.current = updated.import_id;
          callback.current(updated.sample_id);
        }
      }).catch((cause: unknown) => { setError(describeError(cause)); });
    }, 2000);
    return () => window.clearInterval(timer);
  }, [jobId, active]);

  async function lookup(): Promise<void> {
    setBusy(true); setError(null); setPreview(null); setDuplicate(false);
    try { setPreview(await previewEna(source)); } catch (cause: unknown) { setError(describeError(cause)); }
    finally { setBusy(false); }
  }
  async function download(): Promise<void> {
    setBusy(true); setError(null);
    try {
      const started = await startEna(source, duplicate);
      setJob(started);
      if (started.status === 'succeeded' && started.sample_id !== null && delivered.current !== started.import_id) {
        delivered.current = started.import_id;
        callback.current(started.sample_id);
      }
    } catch (cause: unknown) { setError(describeError(cause)); }
    finally { setBusy(false); }
  }

  return <section className="panel" aria-labelledby="ena-title">
    <div className="panel__header"><h2 className="panel__title" id="ena-title">Import public ENA reads</h2></div>
    <div className="panel__body stack">
      <p className="section-note">Enter an ENA run accession or ENA run-page link. The server downloads the FASTQ to its disk; large runs need time and free space. Other links are not supported. Restarting the server interrupts an import.</p>
      <label className="field"><span>ENA run accession or link</span><input value={source} disabled={busy || Boolean(active)} onChange={(event) => { setSource(event.target.value); setPreview(null); }} placeholder="e.g. DRR198813" /></label>
      <button type="button" className="btn" disabled={busy || Boolean(active) || !source.trim()} onClick={() => void lookup()}>Check run</button>
      {preview ? <div>
        <p><strong>{preview.accession}</strong> · {preview.metadata.scientific_name ?? 'Organism not stated'} · {preview.metadata.instrument_platform ?? 'Platform not stated'}</p>
        <p>{preview.file_name ?? 'No compatible FASTQ'} · {preview.file_bytes === null ? 'size unavailable' : `${(preview.file_bytes / 1024 ** 3).toFixed(2)} GiB download`}</p>
        {preview.problems.map((problem) => <p key={problem}>{problem}</p>)}
        {preview.fits_on_disk === false ? <p>Not enough available disk space.</p> : null}
        {preview.within_limit === false ? <p>The file exceeds the server's configured import limit.</p> : null}
        {preview.existing_samples.length > 0 ? <label><input type="checkbox" checked={duplicate} onChange={(event) => setDuplicate(event.target.checked)} /> An existing sample has this accession. Download the full run again.</label> : null}
        <p><button type="button" className="btn btn--primary" disabled={busy || Boolean(active) || !preview.importable || (preview.existing_samples.length > 0 && !duplicate)} onClick={() => void download()}>Download and register</button></p>
      </div> : null}
      {job ? <div role="status" aria-live="polite"><p>Import {job.accession}: {job.status} ({(job.bytes_done / 1024 ** 3).toFixed(2)} / {(job.bytes_total / 1024 ** 3).toFixed(2)} GiB){job.error ? ` — ${job.error}` : ''}</p>{active ? <button type="button" className="btn" onClick={() => { void cancelEnaImport(job.import_id).then(setJob).catch((cause: unknown) => setError(describeError(cause))); }}>Cancel import</button> : null}</div> : null}
      {error ? <ErrorNotice title="ENA import" message={error} /> : null}
    </div>
  </section>;
}
