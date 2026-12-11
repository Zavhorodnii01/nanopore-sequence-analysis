# Frontend — Nanopore Pathogenicity Pipeline

React 18 + TypeScript (strict) + Vite client for the FastAPI backend described in
[`docs/API_CONTRACT.md`](../docs/API_CONTRACT.md) (contract version `1.0`).

The contract is authoritative. Every interface in `src/types/api.ts` and every
request in `src/api/client.ts` mirrors it; no endpoint or field is invented here.

## Install, run, build, test

Requires Node 20 or newer (developed against Node 25.9.0, npm 11.12.1).

```bash
cd frontend
npm install          # install dependencies

npm run dev          # dev server on http://localhost:5173, proxying /api -> :8000
npm run build        # type-check (tsc --noEmit) then production build into dist/
npm run typecheck    # tsc --noEmit only
npm run lint         # ESLint (flat config, typescript-eslint)
npm test             # Vitest + @testing-library/react, run once
npm run test:watch   # Vitest in watch mode
npm run preview      # serve the production build locally
```

`npm test` mocks `fetch` and never contacts a server, so the suite runs with the
backend stopped.

### Running against a local API server

Start the backend on port 8000 in one terminal:

```bash
uvicorn nanopore_pipeline.api.app:app --reload --port 8000
```

and `npm run dev` in another. `vite.config.ts` proxies `/api` to
`http://localhost:8000`, so the browser makes same-origin requests and there is no
CORS configuration to maintain. All application code uses the relative prefix
`/api` (`API_BASE` in `src/api/client.ts`).

If the backend is not running, the application does not fail silently: the health
banner renders a "Backend unavailable" message together with the uvicorn command
needed to start it, and every panel shows its own error with a Retry button.

To serve the built assets from the FastAPI process instead, run `npm run build`
and mount `frontend/dist` as a static directory.

## Contract mapping

| Endpoint (docs/API_CONTRACT.md) | Client function (`src/api/client.ts`) | Response type (`src/types/api.ts`) | Rendered by |
| --- | --- | --- | --- |
| `GET /api/health` | `getHealth` | `HealthResponse` | `HealthBanner` |
| `GET /api/samples` | `listSamples` | `Sample[]` | `SampleList` |
| `GET /api/samples/{id}` | `getSample` | `SampleDetailResponse` | `SampleDetail` |
| `POST /api/samples/upload` | `uploadSample` | `SampleDetailResponse` (201) | `UploadPanel` |
| `POST /api/samples/{id}/analyse` | `startAnalysis` | `AnalyseAccepted` (202) | `SampleDetail` |
| `GET /api/jobs/{job_id}` | `getJob` | `JobState` | `JobProgress` via `useJobPolling` |
| `GET /api/samples/{id}/classification` | `getClassification` | `ClassificationResponse` | `CategoryChart`, `GeneTable` |
| `GET /api/samples/{id}/hits` | `getHits` | `HitPage` | `SampleDetail` (Alignment hits tab) |
| `GET /api/compare?sample_ids=` | `compareSamples` | `CompareResponse` | `ComparePanel` |
| `GET /api/reference/aro/{accession}` | `getAroTerm` | `AroTerm` | `AroTooltip` |
| `GET /api/samples/{id}/report` | `getReportJson`, `reportUrl` | `ReportJson` (unspecified schema) | `SampleDetail` header link |

`ReportJson` is typed `unknown` rather than guessed: the contract states that
`format=json` returns the data the HTML report is built from but does not specify
its schema. Narrow it here once the contract does.

## Layout

```
frontend/
  index.html
  vite.config.ts            # dev proxy /api -> http://localhost:8000, chunking, vitest config
  tsconfig.json             # strict, noUncheckedIndexedAccess, noUnusedLocals/Parameters
  eslint.config.js          # typescript-eslint; @typescript-eslint/no-explicit-any = error
  vitest.setup.ts           # jest-dom matchers, DOM cleanup between tests
  src/
    main.tsx                # React root
    App.tsx                 # shell; owns selection and comparison state only
    styles.css              # single stylesheet, CSS custom properties
    api/
      client.ts             # the only module that calls fetch
      errors.ts             # ApiError / NetworkError / ParseError / ValidationError
      client.test.ts
    types/api.ts            # one interface per response body in the contract
    hooks/
      useAsyncResource.ts   # abortable loader -> { data, loading, error, reload }
      useJobPolling.ts      # polls GET /api/jobs/{id} until terminal
    components/
      SampleList.tsx  SampleDetail.tsx  UploadPanel.tsx  JobProgress.tsx
      RiskBadge.tsx   CategoryChart.tsx GeneTable.tsx    ComparePanel.tsx
      AroTooltip.tsx  HealthBanner.tsx  ErrorNotice.tsx  LoadingBlock.tsx
      EmptyState.tsx
      RiskBadge.test.tsx  GeneTable.test.tsx  UploadPanel.test.tsx
    test/fixtures.ts        # fixtures shaped exactly like the contract's bodies
    utils/format.ts         # number, base-count, percent, timestamp formatting
```

Every component takes a typed props interface and lives in its own file. Only
`src/api/client.ts` calls `fetch`; components receive data through props or the
two hooks above.

## Type safety

`tsconfig.json` sets `"strict": true`, `noUncheckedIndexedAccess`,
`noImplicitOverride`, `noUnusedLocals`, `noUnusedParameters`,
`noFallthroughCasesInSwitch` and `verbatimModuleSyntax`. There are zero uses of
`any` in application code, enforced by `@typescript-eslint/no-explicit-any` at
error level. Untyped inbound values (an error body of unknown shape, a recharts
tooltip payload) are typed `unknown` and narrowed explicitly.

`noUncheckedIndexedAccess` makes every index access yield `T | undefined`, which
is why array reads such as `entry.values[0] ?? 0` in `ComparePanel` carry an
explicit fallback rather than an assertion.

## Loading, empty and error states

These are three distinct visible states, never conflated:

- **Loading** — `LoadingBlock`, an indeterminate bar inside `role="status"`.
- **Empty** — `EmptyState`, which says what is absent and what to do next.
- **Error** — `ErrorNotice`, `role="alert"`, with the server's `detail` message
  and a Retry button where retrying makes sense.

`describeError` in `src/api/errors.ts` maps every failure to a specific message:
404, 413 (file too large), 415 (unsupported format), 5xx, an undecodable body,
and an unreachable backend, which produces the uvicorn command as a hint.
Aborted requests (unmount, superseded fetch) are recognised and discarded rather
than shown as failures.

## Job polling

`SampleDetail` posts to `/api/samples/{id}/analyse` and puts the returned
`job_id` into `useJobPolling`, which polls `GET /api/jobs/{job_id}` every 1.5 s
until the status is `succeeded`, `failed` or `cancelled`. `JobProgress` renders a
determinate `role="progressbar"` driven by `progress`, the six contract stages
(`read_statistics` → `alignment_virulence` → `alignment_amr` → `classification` →
`report` → `done`) with the current one highlighted, and the job's `error` field
when it is set. When the job succeeds, the classification and sample metadata are
refetched. The poller aborts its in-flight request on unmount.

## Scientific conventions in the interface

The interface follows the corrections recorded in
[`docs/AUDIT_FINDINGS.md`](../docs/AUDIT_FINDINGS.md):

- **Abundance is `reads_per_kb_per_gb`** — reads per kilobase of reference gene
  per gigabase sequenced. Every axis, column and tooltip is labelled that way.
  The string "TPM" appears nowhere in the interface, and a test asserts its
  absence from `GeneTable` (finding F9: TPM is an RNA-seq transcript measure and
  was misapplied to DNA reads).
- **AMR annotation comes from the CARD Antibiotic Resistance Ontology.** Every
  resistance gene surfaces its ARO accession as an `AroTooltip` trigger; hovering
  or focusing it resolves `GET /api/reference/aro/{accession}` for the term name,
  definition, drug classes and resistance mechanism. This replaces the substring
  matching on FASTA headers that finding F5 measured as close to random, on
  gene names that finding F6 found were unparsed whole reference headers.
- **Virulence categories are VFDB's own 14 curated VFC categories.** The VFC id
  accompanies each category in the `CategoryChart` tooltip (finding F7).
- **`gene_coverage` is the detection-relevant coverage** and is the column shown
  in `GeneTable`. `query_coverage` appears only in the raw alignment-hits table,
  in muted type, under a caption stating that it is near zero by design for
  genome-scale queries and is not a quality defect.
- **Format is detected from file content, not from the extension.** `UploadPanel`
  says so, and reports the format the server actually detected after upload — the
  condition behind finding F1, where FASTQ files carried a `.fasta` extension.
  The client-side extension check is a pre-flight that avoids a doomed 500 MB
  upload; it is not the format decision.

## Comparison view

`ComparePanel` consumes `GET /api/compare?sample_ids=a,b[,c...]` (2 to 6 samples,
ticked in the sample list while in compare mode; outside compare mode the list has no
tick boxes and a click opens the sample). It draws grouped horizontal bars per category,
one bar per sample, and, for exactly two comparable samples, a diverging log2
fold-change chart about a zero reference line. Categories whose `log2_fold_change` is
`null` — the contract's signal that one of the two values is zero, so the ratio is
undefined — are excluded from the fold-change chart and shown as `n/a` in the table below
it, never as 0. For more than two samples the last table column is "Detected in k of N".

## Accessibility and styling

Plain CSS in one stylesheet (`src/styles.css`) with custom properties; no UI
framework. The density and typography target a scientific instrument readout:
identifiers, accessions and numeric columns are monospace and right-aligned,
tables have sticky headers, and there are no emoji anywhere in the interface.

Colour is never the only signal — risk badges write out the level next to the
colour, and the ARO/VFDB source tags are labelled. Sortable table headers are
real buttons carrying `aria-sort`; the progress bar exposes `aria-valuenow` and
`aria-valuetext`; loading regions are `role="status"` and errors `role="alert"`;
a skip link precedes the main region; the indeterminate animation is disabled
under `prefers-reduced-motion`.

## Tests

`npm test` runs Vitest in jsdom with `fetch` mocked per test (38 tests):

- `RiskBadge.test.tsx` — all four levels (`Low`, `Medium`, `High`, `Critical`)
  render with distinct modifier classes, the `null` level renders an explicit
  "Not analysed" badge, and the score is announced through `aria-label`.
- `GeneTable.test.tsx` — rows render with identity, gene coverage and abundance;
  sorting is descending by abundance initially, reverses on a second click of the
  active column, re-sorts alphabetically on a text column and reports direction
  through `aria-sort`; ARO accessions appear for AMR genes only; the empty state
  replaces the table; "TPM" appears nowhere.
- `UploadPanel.test.tsx` — a bad extension is rejected with a visible message and
  no request is issued (through the file input and through the drop zone, where
  the browser applies no `accept` filter); a valid `.fastq.gz` posts multipart
  form data to `/api/samples/upload`; a 415 surfaces the server's detail; an
  unreachable backend surfaces the network message.
- `client.test.ts` — URL construction for every endpoint (including the
  comma-joined `sample_ids` and the URL-encoded ARO colon) and the error paths:
  404, a flattened FastAPI 422 body, a non-JSON 500, `NetworkError` when the
  backend is down, `ParseError` on an undecodable 200, `AbortError` passthrough,
  and pre-flight upload rejection.
