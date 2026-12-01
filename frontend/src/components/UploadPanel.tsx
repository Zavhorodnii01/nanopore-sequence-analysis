import type { ReactElement } from 'react';
import { useCallback, useEffect, useRef, useState } from 'react';
import { ACCEPTED_UPLOAD_EXTENSIONS, getStorageInfo, uploadSample, validateUploadFile } from '../api/client';
import { describeError } from '../api/errors';
import type { SampleDetailResponse } from '../types/api';
import { ErrorNotice } from './ErrorNotice';

export interface UploadPanelProps {
  /** Called with the `201` body of `POST /api/samples/upload`. */
  readonly onUploaded: (sample: SampleDetailResponse) => void;
}

/**
 * `POST /api/samples/upload` (multipart/form-data, field `file`).
 *
 * The extension check here is a client-side pre-flight only; the backend detects
 * the format from file *content*, which is why a FASTQ file mislabelled `.fasta`
 * is still parsed correctly (docs/AUDIT_FINDINGS.md F1).
 */
export function UploadPanel({ onUploaded }: UploadPanelProps): ReactElement {
  const [busy, setBusy] = useState(false);
  const [error, setError] = useState<string | null>(null);
  const [success, setSuccess] = useState<string | null>(null);
  const [dragging, setDragging] = useState(false);
  const [maxBytes, setMaxBytes] = useState<number | null>(null);
  const inputRef = useRef<HTMLInputElement | null>(null);

  useEffect(() => { void getStorageInfo().then((info) => setMaxBytes(info.max_upload_bytes)).catch(() => setMaxBytes(null)); }, []);

  const submit = useCallback(
    async (file: File): Promise<void> => {
      setError(null);
      setSuccess(null);

      const invalid = validateUploadFile(file);
      if (invalid !== null) {
        setError(invalid.message);
        return;
      }
      if (maxBytes !== null && file.size > maxBytes) {
        setError(`This file exceeds the server limit of ${(maxBytes / 1024 ** 3).toFixed(1)} GiB.`);
        return;
      }

      setBusy(true);
      try {
        const sample = await uploadSample(file);
        setSuccess(
          `Uploaded ${sample.sample_name} (id ${String(sample.id)}), detected format ` +
            `${sample.source_format.toUpperCase()}.`,
        );
        onUploaded(sample);
      } catch (cause: unknown) {
        setError(describeError(cause));
      } finally {
        setBusy(false);
        if (inputRef.current !== null) {
          inputRef.current.value = '';
        }
      }
    },
    [onUploaded, maxBytes],
  );

  const accept = [
    ...ACCEPTED_UPLOAD_EXTENSIONS,
    ...ACCEPTED_UPLOAD_EXTENSIONS.map((extension) => `${extension}.gz`),
  ].join(',');

  return (
    <section className="panel" aria-labelledby="upload-title">
      <div className="panel__header">
        <h2 className="panel__title" id="upload-title">
          Upload sample
        </h2>
      </div>
      <div className="panel__body stack">
        <div
          className={'dropzone' + (dragging ? ' dropzone--active' : '')}
          onDragOver={(event) => {
            event.preventDefault();
            setDragging(true);
          }}
          onDragLeave={() => {
            setDragging(false);
          }}
          onDrop={(event) => {
            event.preventDefault();
            setDragging(false);
            const file = event.dataTransfer.files.item(0);
            if (file !== null) {
              void submit(file);
            }
          }}
        >
          <svg
            className="dropzone__icon"
            width="26"
            height="26"
            viewBox="0 0 24 24"
            fill="none"
            stroke="currentColor"
            strokeWidth="1.8"
            strokeLinecap="round"
            strokeLinejoin="round"
            aria-hidden="true"
          >
            <path d="M12 16V4M7 9l5-5 5 5" />
            <path d="M4 16v3a1 1 0 0 0 1 1h14a1 1 0 0 0 1-1v-3" />
          </svg>
          <label htmlFor="upload-input">
            Drop a sequence file here, or choose one:
          </label>
          <div style={{ marginTop: 10 }}>
            <input
              id="upload-input"
              ref={inputRef}
              type="file"
              accept={accept}
              disabled={busy}
              onChange={(event) => {
                const file = event.target.files?.item(0) ?? null;
                if (file !== null) {
                  void submit(file);
                }
              }}
            />
          </div>
          <div className="dropzone__hint">
            {ACCEPTED_UPLOAD_EXTENSIONS.join('  ')} (optionally .gz). {maxBytes === null ? 'The server checks its configured size and disk limits.' : `Server limit: ${(maxBytes / 1024 ** 3).toFixed(1)} GiB.`}
          </div>
        </div>

        <p className="section-note">
          The server detects FASTA or FASTQ from the file contents, not from the extension,
          so a mislabelled file is still read correctly.
        </p>

        {busy ? (
          <div className="loading" role="status" aria-live="polite">
            <span className="loading__bar" aria-hidden="true">
              <span />
            </span>
            <span>Uploading sample…</span>
          </div>
        ) : null}

        {error !== null ? <ErrorNotice title="Upload failed" message={error} /> : null}

        {success !== null ? (
          <div className="notice notice--success" role="status">
            <p className="notice__body">{success}</p>
          </div>
        ) : null}
      </div>
    </section>
  );
}
