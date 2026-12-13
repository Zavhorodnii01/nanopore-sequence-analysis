import { useState } from 'react';
import type { ReactElement } from 'react';
import { reportUrl, saveReport } from '../api/client';
import { describeError } from '../api/errors';

interface SaveReportButtonProps {
  readonly sampleId: number;
  readonly className?: string;
}

/**
 * Saves the sample report from the current results, then opens the saved file in a
 * new tab. The tab is opened on the click itself (before the request finishes) so that
 * the browser does not treat it as an unrequested pop-up.
 */
export function SaveReportButton({ sampleId, className = 'btn btn--small' }: SaveReportButtonProps): ReactElement {
  const [saving, setSaving] = useState(false);
  const [savedAt, setSavedAt] = useState<string | null>(null);
  const [error, setError] = useState<string | null>(null);

  const save = async (): Promise<void> => {
    const tab = window.open('', '_blank');
    if (tab !== null) {
      tab.document.title = 'Saving report…';
      tab.document.body.textContent = 'Saving the report…';
    }
    setSaving(true);
    setError(null);
    try {
      const saved = await saveReport(sampleId);
      setSavedAt(saved.saved_at);
      if (tab !== null) {
        tab.location.href = saved.url;
      } else {
        window.open(saved.url, '_blank', 'noopener');
      }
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
      {savedAt !== null && !saving ? (
        <a className="small" href={reportUrl(sampleId, 'html')} target="_blank" rel="noreferrer">
          Saved {savedAt.slice(11, 16)} · open
        </a>
      ) : null}
      {error !== null ? <span role="alert" className="small save-report__error">{error}</span> : null}
    </span>
  );
}
