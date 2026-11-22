/**
 * The only module in the application that talks to the network.
 * Every function corresponds one-to-one with an endpoint in docs/API_CONTRACT.md.
 * Components import from here; they never call `fetch` themselves.
 */
import { ApiError, NetworkError, ParseError, ValidationError } from './errors';
import type {
  AnalyseAccepted,
  AnalyseRequest,
  AroTerm,
  ClassificationResponse,
  CompareResponse,
  HealthResponse,
  HitPage,
  HitType,
  JobState,
  ReportFormat,
  ReportJson,
  Sample,
  SampleDetailResponse,
} from '../types/api';

/** Same-origin prefix; the Vite dev server proxies it to http://localhost:8000. */
export const API_BASE = '/api';

/** `POST /api/samples/upload` accepts these, optionally with a trailing `.gz`. */
export const ACCEPTED_UPLOAD_EXTENSIONS = ['.fasta', '.fa', '.fna', '.fastq', '.fq'] as const;

/** Contract limit for `POST /api/samples/upload`: 500 MB. */
export const MAX_UPLOAD_BYTES = 500 * 1024 * 1024;

interface RequestOptions {
  readonly signal?: AbortSignal;
  readonly method?: 'GET' | 'POST';
  readonly jsonBody?: unknown;
  readonly formBody?: FormData;
}

function extractDetail(body: unknown, fallback: string): string {
  if (typeof body === 'object' && body !== null && 'detail' in body) {
    const detail: unknown = (body as { detail: unknown }).detail;
    if (typeof detail === 'string' && detail.length > 0) {
      return detail;
    }
    if (Array.isArray(detail)) {
      // FastAPI 422 validation errors arrive as a list of objects.
      const parts = detail.map((entry: unknown) => {
        if (typeof entry === 'object' && entry !== null && 'msg' in entry) {
          const msg: unknown = (entry as { msg: unknown }).msg;
          return typeof msg === 'string' ? msg : JSON.stringify(entry);
        }
        return typeof entry === 'string' ? entry : JSON.stringify(entry);
      });
      if (parts.length > 0) {
        return parts.join('; ');
      }
    }
  }
  return fallback;
}

async function readErrorDetail(response: Response, fallback: string): Promise<string> {
  try {
    const text = await response.text();
    if (text.trim() === '') {
      return fallback;
    }
    try {
      return extractDetail(JSON.parse(text) as unknown, text.slice(0, 300));
    } catch {
      return text.slice(0, 300);
    }
  } catch {
    return fallback;
  }
}

/**
 * Performs one HTTP request and returns the decoded JSON body.
 * Throws {@link NetworkError} when the server cannot be reached, {@link ApiError}
 * for non-2xx responses and {@link ParseError} for undecodable success bodies.
 */
async function request<T>(path: string, options: RequestOptions = {}): Promise<T> {
  const url = `${API_BASE}${path}`;
  const method = options.method ?? 'GET';

  const init: RequestInit = { method, headers: { Accept: 'application/json' } };
  if (options.signal !== undefined) {
    init.signal = options.signal;
  }
  if (options.formBody !== undefined) {
    // Content-Type (with the multipart boundary) is set by the browser.
    init.body = options.formBody;
  } else if (options.jsonBody !== undefined) {
    init.headers = { Accept: 'application/json', 'Content-Type': 'application/json' };
    init.body = JSON.stringify(options.jsonBody);
  }

  let response: Response;
  try {
    response = await fetch(url, init);
  } catch (cause) {
    if (cause instanceof DOMException && cause.name === 'AbortError') {
      throw cause;
    }
    throw new NetworkError(url, cause);
  }

  if (!response.ok) {
    const detail = await readErrorDetail(response, response.statusText || 'Request failed');
    throw new ApiError(response.status, detail, url);
  }

  if (response.status === 204) {
    return undefined as T;
  }

  try {
    return (await response.json()) as T;
  } catch (cause) {
    throw new ParseError(url, cause);
  }
}

/** `GET /api/health` */
export function getHealth(signal?: AbortSignal): Promise<HealthResponse> {
  return request<HealthResponse>('/health', { signal });
}

/** `GET /api/samples` */
export function listSamples(signal?: AbortSignal): Promise<Sample[]> {
  return request<Sample[]>('/samples', { signal });
}

/** `GET /api/samples/{sample_id}` */
export function getSample(sampleId: number, signal?: AbortSignal): Promise<SampleDetailResponse> {
  return request<SampleDetailResponse>(`/samples/${String(sampleId)}`, { signal });
}

/**
 * Client-side pre-flight for {@link uploadSample}. The backend detects the format
 * from file content, but rejecting an obviously wrong file here saves a 500 MB
 * upload that can only end in a 415.
 */
export function validateUploadFile(file: File): ValidationError | null {
  const name = file.name.toLowerCase();
  const withoutGz = name.endsWith('.gz') ? name.slice(0, -'.gz'.length) : name;
  const accepted = ACCEPTED_UPLOAD_EXTENSIONS.some((extension) => withoutGz.endsWith(extension));
  if (!accepted) {
    return new ValidationError(
      `"${file.name}" is not an accepted sequence file. Accepted extensions: ` +
        `${ACCEPTED_UPLOAD_EXTENSIONS.join(', ')}, optionally gzipped (.gz).`,
    );
  }
  if (file.size > MAX_UPLOAD_BYTES) {
    return new ValidationError(
      `"${file.name}" is ${(file.size / (1024 * 1024)).toFixed(1)} MB; the API limit is 500 MB.`,
    );
  }
  return null;
}

/** `POST /api/samples/upload` (multipart/form-data, field `file`) */
export function uploadSample(file: File, signal?: AbortSignal): Promise<SampleDetailResponse> {
  const invalid = validateUploadFile(file);
  if (invalid !== null) {
    return Promise.reject(invalid);
  }
  const form = new FormData();
  form.append('file', file);
  return request<SampleDetailResponse>('/samples/upload', {
    method: 'POST',
    formBody: form,
    signal,
  });
}

/** `POST /api/samples/{sample_id}/analyse` */
export function startAnalysis(
  sampleId: number,
  body: AnalyseRequest = {},
  signal?: AbortSignal,
): Promise<AnalyseAccepted> {
  return request<AnalyseAccepted>(`/samples/${String(sampleId)}/analyse`, {
    method: 'POST',
    jsonBody: body,
    signal,
  });
}

/** `GET /api/jobs/{job_id}` */
export function getJob(jobId: string, signal?: AbortSignal): Promise<JobState> {
  return request<JobState>(`/jobs/${encodeURIComponent(jobId)}`, { signal });
}

/** `GET /api/samples/{sample_id}/classification` */
export function getClassification(
  sampleId: number,
  signal?: AbortSignal,
): Promise<ClassificationResponse> {
  return request<ClassificationResponse>(`/samples/${String(sampleId)}/classification`, { signal });
}

/** `GET /api/samples/{sample_id}/hits?type=&limit=&offset=` */
export function getHits(
  sampleId: number,
  type: HitType,
  limit = 50,
  offset = 0,
  signal?: AbortSignal,
): Promise<HitPage> {
  const query = new URLSearchParams({
    type,
    limit: String(limit),
    offset: String(offset),
  });
  return request<HitPage>(`/samples/${String(sampleId)}/hits?${query.toString()}`, { signal });
}

/** `GET /api/compare?sample_ids=1,2` */
export function compareSamples(
  sampleIds: readonly number[],
  signal?: AbortSignal,
): Promise<CompareResponse> {
  const query = new URLSearchParams({ sample_ids: sampleIds.map(String).join(',') });
  return request<CompareResponse>(`/compare?${query.toString()}`, { signal });
}

/** `GET /api/reference/aro/{aro_accession}` */
export function getAroTerm(aroAccession: string, signal?: AbortSignal): Promise<AroTerm> {
  return request<AroTerm>(`/reference/aro/${encodeURIComponent(aroAccession)}`, { signal });
}

/** `GET /api/samples/{sample_id}/report?format=json` */
export function getReportJson(sampleId: number, signal?: AbortSignal): Promise<ReportJson> {
  return request<ReportJson>(`/samples/${String(sampleId)}/report?format=json`, { signal });
}

/** Absolute-ish URL for `GET /api/samples/{sample_id}/report`, for links and new tabs. */
export function reportUrl(sampleId: number, format: ReportFormat): string {
  return `${API_BASE}/samples/${String(sampleId)}/report?format=${format}`;
}
