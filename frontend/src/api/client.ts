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
  AssemblyPreview,
  AssemblyDecision,
  ClassificationResponse,
  CompareResponse,
  HealthResponse,
  HitPage,
  HitType,
  JobState,
  ReportFormat,
  ReportPage,
  ReportJson,
  Sample,
  SampleComposition,
  SampleDetailResponse,
} from '../types/api';

/** Same-origin prefix; the Vite dev server proxies it to http://localhost:8000. */
export const API_BASE = '/api';

/** `POST /api/samples/upload` accepts these, optionally with a trailing `.gz`. */
export const ACCEPTED_UPLOAD_EXTENSIONS = ['.fasta', '.fa', '.fna', '.fastq', '.fq'] as const;

export interface StorageInfo {
  readonly max_upload_bytes: number;
  readonly free_disk_bytes: number;
  readonly disk_free_reserve_bytes: number;
}

export interface EnaPreview {
  readonly accession: string;
  readonly metadata: { readonly scientific_name: string | null; readonly instrument_platform: string | null };
  readonly file_name: string | null;
  readonly file_bytes: number | null;
  readonly problems: string[];
  readonly existing_samples: { readonly id: number; readonly sample_name: string }[];
  readonly importable: boolean;
  readonly fits_on_disk: boolean | null;
  readonly within_limit: boolean | null;
}

export interface EnaImport {
  readonly import_id: string;
  readonly accession: string;
  readonly status: string;
  readonly bytes_done: number;
  readonly bytes_total: number;
  readonly error: string | null;
  readonly sample_id: number | null;
}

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
  return null;
}

export function getStorageInfo(): Promise<StorageInfo> {
  return request<StorageInfo>('/storage');
}

export function previewEna(source: string): Promise<EnaPreview> {
  return request<EnaPreview>(`/ena/preview?${new URLSearchParams({ source }).toString()}`);
}

export function startEna(source: string, allowDuplicate: boolean): Promise<EnaImport> {
  return request<EnaImport>('/ena/imports', { method: 'POST', jsonBody: { source, allow_duplicate: allowDuplicate } });
}

export function getEnaImport(id: string): Promise<EnaImport> {
  return request<EnaImport>(`/ena/imports/${encodeURIComponent(id)}`);
}

export function cancelEnaImport(id: string): Promise<EnaImport> {
  return request<EnaImport>(`/ena/imports/${encodeURIComponent(id)}/cancel`, { method: 'POST' });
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

/**
 * `GET /api/samples/{sample_id}/assembly-decision`: what `assembler: 'auto'` would choose,
 * without starting anything. `genomeSizeBp` only for a single isolate.
 */
export function getAssemblyDecision(
  sampleId: number,
  composition: SampleComposition,
  genomeSizeBp: number | null,
  signal?: AbortSignal,
): Promise<AssemblyPreview> {
  const query = new URLSearchParams({ sample_composition: composition });
  if (genomeSizeBp !== null) {
    query.set('genome_size_bp', String(genomeSizeBp));
  }
  return request<AssemblyPreview>(
    `/samples/${String(sampleId)}/assembly-decision?${query.toString()}`,
    { signal },
  );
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

/** `GET /api/compare?sample_ids=1,2,3` (2 to 6 ids) */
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

/** Address of one interactive report page, drawn by the server from the current results. */
export function reportPageUrl(sampleId: number, page: ReportPage): string {
  return `${reportUrl(sampleId, 'html')}&page=${page}`;
}

export interface ReportFile {
  /** The HTML report, rendered by the server from the current results. */
  readonly blob: Blob;
  /** File name suggested by the server, e.g. `T1_report_2026-12-13_1421.html`. */
  readonly filename: string;
}

/**
 * `GET /api/samples/{id}/report?format=html`: the report rendered from the current
 * results, returned as a file so the caller can save it on the user's computer.
 */
export async function fetchReportFile(sampleId: number): Promise<ReportFile> {
  const url = reportUrl(sampleId, 'html');
  let response: Response;
  try {
    response = await fetch(url, { headers: { Accept: 'text/html' } });
  } catch (cause) {
    throw new NetworkError(url, cause);
  }
  if (!response.ok) {
    const detail = await readErrorDetail(response, response.statusText || 'Request failed');
    throw new ApiError(response.status, detail, url);
  }
  const disposition = response.headers.get('Content-Disposition') ?? '';
  const match = /filename="([^"]+)"/.exec(disposition);
  return { blob: await response.blob(), filename: match?.[1] ?? `sample_${String(sampleId)}_report.html` };
}

export interface LengthBreakdownRow {
  readonly min_length: number;
  readonly reads: number;
  readonly bases: number;
}

/** An independent, ordered analysis workflow. State exists until the server restarts. */
export interface WorkflowState {
  readonly workflow_id: string;
  readonly sample_id: number;
  readonly status: 'idle' | 'running' | 'failed';
  readonly stage: 'statistics' | 'assembly' | 'alignment' | null;
  readonly error: string | null;
  readonly statistics: {
    readonly total_records: number;
    readonly total_bases: number;
    readonly mean_length: number;
    readonly n50: number;
    readonly mean_gc_content: number;
    readonly detected_format: string;
    readonly mean_quality: number | null;
    readonly median_length?: number;
    readonly min_length?: number;
    readonly max_length?: number;
    /** The basecaller's predicted error rate (fraction) from FASTQ quality scores; `null` for FASTA. */
    readonly expected_error_rate?: number | null;
    /** Reads and bases at or above each offered minimum read length. */
    readonly length_breakdown?: readonly LengthBreakdownRow[];
  } | null;
  readonly assembly: AssemblyDecision | null;
  readonly alignment: {
    readonly result_sample_id: number;
    readonly searched: string;
    readonly virulence_hits: number | null;
    readonly amr_hits: number | null;
    readonly report_path: string | null;
    readonly notice?: string | null;
  } | null;
}

/** `resultName` is the optional display name of the result sample; without it the server names it. */
export function createWorkflow(sampleId: number, resultName?: string, signal?: AbortSignal): Promise<WorkflowState> {
  return request(`/samples/${String(sampleId)}/workflows`, {
    method: 'POST', jsonBody: resultName === undefined ? {} : { result_name: resultName }, signal });
}

export function getWorkflow(id: string, signal?: AbortSignal): Promise<WorkflowState> {
  return request(`/workflows/${encodeURIComponent(id)}`, { signal });
}

export function startWorkflowStage(id: string, stage: 'statistics' | 'assembly' | 'alignment',
                                   body: object, signal?: AbortSignal): Promise<WorkflowState> {
  return request(`/workflows/${encodeURIComponent(id)}/${stage}`, { method: 'POST', jsonBody: body, signal });
}

export function runWorkflow(id: string, body: object, signal?: AbortSignal): Promise<WorkflowState> {
  return request(`/workflows/${encodeURIComponent(id)}/run`, { method: 'POST', jsonBody: body, signal });
}

export function getWorkflowAssemblyDecision(id: string, composition: SampleComposition,
                                            genomeSizeBp: number | null,
                                            signal?: AbortSignal): Promise<AssemblyPreview> {
  const query = new URLSearchParams({ sample_composition: composition });
  if (genomeSizeBp !== null) query.set('genome_size_bp', String(genomeSizeBp));
  return request(`/workflows/${encodeURIComponent(id)}/assembly-decision?${query.toString()}`, { signal });
}
