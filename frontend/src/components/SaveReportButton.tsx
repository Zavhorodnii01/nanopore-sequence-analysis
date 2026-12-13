import { useEffect, useRef, useState } from 'react';
import type { ReactElement } from 'react';
import { fetchReportFile } from '../api/client';
import { describeError } from '../api/errors';

interface SaveReportButtonProps {
  readonly sampleId: number;
  readonly className?: string;
}

interface Saved {
  readonly filename: string;
  readonly url: string;
}

/**
 * Builds the report from the current results, saves it on this computer (the
 * browser's download folder) and opens that same file in a new tab.
 *
 * The tab is opened on the click itself, before the report arrives, so that the
 * browser does not block it as an unrequested pop-up.
 */
export function SaveReportButton({ sampleId, className = 'btn btn--small' }: SaveReportButtonProps): ReactElement {
  const [saving, setSaving] = useState(false);
  const [saved, setSaved] = useState<Saved | null>(null);
  const [error, setError] = useState<string | null>(null);
  const urlRef = useRef<string | null>(null);

  // Release the in-memory copy when the button goes away; the downloaded file stays.
  useEffect(() => () => {
    if (urlRef.current !== null) URL.revokeObjectURL(urlRef.current);
  }, []);

  const save = async (): Promise<void> => {
    const tab = window.open('', '_blank');
    if (tab !== null) {
      tab.document.title = 'Saving report…';
      tab.document.body.textContent = 'Saving the report…';
    }
    setSaving(true);
    setError(null);
    try {
      const report = await fetchReportFile(sampleId);
      if (urlRef.current !== null) URL.revokeObjectURL(urlRef.current);
      const url = URL.createObjectURL(report.blob);
      urlRef.current = url;

      const link = document.createElement('a');
      link.href = url;
      link.download = report.filename;
      document.body.appendChild(link);
      link.click();
      link.remove();

      if (tab !== null) tab.location.href = url;
      setSaved({ filename: report.filename, url });
    } catch (cause) {
      tab?.close();
      setError(describeError(cause));
    } finally {
      setSaving(false);
    }
  };

  return (
    <span className="save-report">
      <button type="button" className={className} disabled={saving} onClick={() => { void save(); }}>
        {saving ? 'Saving…' : 'Save report'}
      </button>
      {saved !== null && !saving ? (
        <span className="small muted">
          Saved to this computer as <span className="mono">{saved.filename}</span> ·{' '}
          <a href={saved.url} target="_blank" rel="noreferrer">open</a>
        </span>
      ) : null}
      {error !== null ? <span role="alert" className="small save-report__error">{error}</span> : null}
    </span>
  );
}
