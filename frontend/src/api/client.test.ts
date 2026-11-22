import { describe, expect, it, vi } from 'vitest';
import {
  compareSamples,
  getAroTerm,
  getClassification,
  getHits,
  getJob,
  getSample,
  listSamples,
  reportUrl,
  startAnalysis,
  uploadSample,
  validateUploadFile,
} from './client';
import { ApiError, NetworkError, ParseError, ValidationError, describeError } from './errors';
import {
  amrGeneFixture,
  classificationFixture,
  compareFixture,
  jobFixture,
  jsonResponse,
  sampleFixture,
} from '../test/fixtures';

/**
 * Stubs `fetch`. A `Response` resolves; anything else rejects.
 * `DOMException` is not a subclass of `Error` in jsdom, so the discriminator has
 * to be "is it a Response", not "is it an Error".
 */
function stubFetch(response: Response | Error | DOMException): ReturnType<typeof vi.fn<typeof fetch>> {
  const mock =
    response instanceof Response
      ? vi.fn<typeof fetch>().mockResolvedValue(response)
      : vi.fn<typeof fetch>().mockRejectedValue(response);
  vi.stubGlobal('fetch', mock);
  return mock;
}

describe('client - request construction', () => {
  it('builds the samples URL under the /api proxy prefix', async () => {
    const fetchMock = stubFetch(jsonResponse([sampleFixture]));
    await expect(listSamples()).resolves.toEqual([sampleFixture]);
    expect(fetchMock.mock.calls[0]?.[0]).toBe('/api/samples');
  });

  it('builds the per-sample classification URL', async () => {
    const fetchMock = stubFetch(jsonResponse(classificationFixture));
    const result = await getClassification(7);
    expect(fetchMock.mock.calls[0]?.[0]).toBe('/api/samples/7/classification');
    expect(result.risk_level).toBe('High');
    expect(result.genes[1]?.aro_accession).toBe(amrGeneFixture.aro_accession);
  });

  it('passes type, limit and offset to the hits endpoint', async () => {
    const fetchMock = stubFetch(jsonResponse({ total: 0, limit: 25, offset: 50, items: [] }));
    await getHits(3, 'amr', 25, 50);
    expect(fetchMock.mock.calls[0]?.[0]).toBe('/api/samples/3/hits?type=amr&limit=25&offset=50');
  });

  it('joins sample ids with a comma for the compare endpoint', async () => {
    const fetchMock = stubFetch(jsonResponse(compareFixture));
    const result = await compareSamples([1, 2]);
    expect(fetchMock.mock.calls[0]?.[0]).toBe('/api/compare?sample_ids=1%2C2');
    expect(result.categories[1]?.log2_fold_change).toBeNull();
  });

  it('URL-encodes the ARO accession, whose colon is not path-safe', async () => {
    const fetchMock = stubFetch(
      jsonResponse({
        aro_accession: 'ARO:3000979',
        aro_name: 'TEM-116',
        definition: 'A class A beta-lactamase.',
        drug_classes: ['penicillin beta-lactam'],
        resistance_mechanism: 'antibiotic inactivation',
      }),
    );
    const term = await getAroTerm('ARO:3000979');
    expect(fetchMock.mock.calls[0]?.[0]).toBe('/api/reference/aro/ARO%3A3000979');
    expect(term.aro_name).toBe('TEM-116');
  });

  it('sends the analysis parameters as a JSON body', async () => {
    const fetchMock = stubFetch(
      jsonResponse({ job_id: jobFixture.job_id, sample_id: 1, status: 'queued' }, 202),
    );
    const accepted = await startAnalysis(1, { tool: 'blastn', min_identity: 90 });
    const init = fetchMock.mock.calls[0]?.[1];
    expect(init?.method).toBe('POST');
    expect(init?.body).toBe('{"tool":"blastn","min_identity":90}');
    expect(accepted.status).toBe('queued');
  });

  it('reads the job state used by the progress poller', async () => {
    stubFetch(jsonResponse(jobFixture));
    const job = await getJob(jobFixture.job_id);
    expect(job.stage).toBe('alignment_amr');
    expect(job.progress).toBeCloseTo(0.6);
  });

  it('builds a report URL for both formats', () => {
    expect(reportUrl(4, 'html')).toBe('/api/samples/4/report?format=html');
    expect(reportUrl(4, 'json')).toBe('/api/samples/4/report?format=json');
  });
});

describe('client - error paths', () => {
  it('throws ApiError carrying the status and the detail message on 404', async () => {
    stubFetch(jsonResponse({ detail: 'Sample 99 not found' }, 404));
    const error = await getSample(99).catch((cause: unknown) => cause);
    expect(error).toBeInstanceOf(ApiError);
    expect((error as ApiError).status).toBe(404);
    expect((error as ApiError).detail).toBe('Sample 99 not found');
    expect(describeError(error)).toBe('Not found (404): Sample 99 not found');
  });

  it('flattens a FastAPI 422 validation body into one message', async () => {
    stubFetch(
      jsonResponse(
        { detail: [{ loc: ['body', 'min_identity'], msg: 'value is not a valid float' }] },
        422,
      ),
    );
    const error = await startAnalysis(1).catch((cause: unknown) => cause);
    expect(error).toBeInstanceOf(ApiError);
    expect((error as ApiError).detail).toBe('value is not a valid float');
  });

  it('falls back to the raw body when an error response is not JSON', async () => {
    vi.stubGlobal(
      'fetch',
      vi.fn<typeof fetch>().mockResolvedValue(new Response('upstream timeout', { status: 500 })),
    );
    const error = await listSamples().catch((cause: unknown) => cause);
    expect(error).toBeInstanceOf(ApiError);
    expect(describeError(error)).toBe('Server error (500): upstream timeout');
  });

  it('throws NetworkError with a recovery hint when the backend is not running', async () => {
    stubFetch(new TypeError('Failed to fetch'));
    const error = await listSamples().catch((cause: unknown) => cause);
    expect(error).toBeInstanceOf(NetworkError);
    expect(describeError(error)).toContain('Cannot reach the API at /api/samples');
    expect(describeError(error)).toContain('http://localhost:8000');
  });

  it('throws ParseError when a 200 response is not decodable JSON', async () => {
    vi.stubGlobal(
      'fetch',
      vi
        .fn<typeof fetch>()
        .mockResolvedValue(
          new Response('<html>proxy error</html>', {
            status: 200,
            headers: { 'Content-Type': 'application/json' },
          }),
        ),
    );
    const error = await listSamples().catch((cause: unknown) => cause);
    expect(error).toBeInstanceOf(ParseError);
    expect(describeError(error)).toContain('not valid JSON');
  });

  it('propagates an AbortError untouched so callers can ignore cancellations', async () => {
    stubFetch(new DOMException('The operation was aborted.', 'AbortError'));
    const error = await listSamples().catch((cause: unknown) => cause);
    expect(error).toBeInstanceOf(DOMException);
    expect((error as DOMException).name).toBe('AbortError');
  });

  it('rejects an unsupported upload before issuing a request', async () => {
    const fetchMock = stubFetch(jsonResponse({}, 201));
    const file = new File(['x'], 'notes.docx');
    const error = await uploadSample(file).catch((cause: unknown) => cause);
    expect(error).toBeInstanceOf(ValidationError);
    expect(fetchMock).not.toHaveBeenCalled();
  });

  it('accepts every extension in the contract, gzipped or not', () => {
    for (const name of [
      'a.fasta',
      'b.fa',
      'c.fna',
      'd.fastq',
      'e.fq',
      'f.FASTQ',
      'g.fastq.gz',
      'h.fa.gz',
    ]) {
      expect(validateUploadFile(new File(['x'], name))).toBeNull();
    }
    expect(validateUploadFile(new File(['x'], 'i.bam'))).toBeInstanceOf(ValidationError);
  });

  it('describes an unknown thrown value rather than returning an empty string', () => {
    expect(describeError(undefined)).toBe('An unexpected error occurred.');
    expect(describeError('boom')).toBe('An unexpected error occurred.');
  });
});
