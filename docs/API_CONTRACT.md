# API contract — Nanopore Pathogenicity Pipeline

Version `1.0`. Base URL `http://localhost:8000`. All responses are JSON.
This document is the single source of truth shared by the FastAPI backend
(`nanopore_pipeline/api/`) and the React frontend (`frontend/`).

Interactive docs are served at `/docs` (Swagger) and `/redoc` once the server runs.

## Conventions

* Times are ISO-8601 UTC strings.
* Errors use `{"detail": "<message>"}` with a conventional HTTP status:
  `400` invalid input, `404` unknown id, `413` file too large, `415` unsupported
  format, `422` validation error (FastAPI default), `500` internal error.
* Abundance is reported as `reads_per_kb_per_gb` (reads per kilobase of reference
  gene per gigabase sequenced). `rpkm` and raw `read_count` are also returned.
  **`tpm` is not returned** — see `docs/AUDIT_FINDINGS.md` finding F9.
* Risk levels are one of `Low`, `Medium`, `High`, `Critical`.

## Endpoints

### `GET /api/health`
```json
{"status": "ok", "version": "1.0", "database": "connected",
 "tools": {"blastn": "2.16.0+", "diamond": null, "flye": "2.9.6"},
 "reference_databases": {"vfdb": {"records": 4595, "loaded": true},
                         "card": {"records": 6052, "loaded": true}}}
```
`tools` values are version strings, or `null` when the binary is absent.

### `GET /api/samples`
```json
[{"id": 1, "sample_name": "mrsa_nanopore_sra", "file_path": "data/samples/...",
  "source_format": "fastq", "total_reads": 5000, "total_bases": 5771498,
  "mean_read_length": 1154.3, "n50": 1387, "mean_gc_content": 33.1,
  "created_at": "2026-08-09T12:00:00Z", "risk_level": "High"}]
```

### `GET /api/samples/{sample_id}`
As above plus `{"hit_counts": {"virulence": 412, "amr": 37}, "provenance": {...}}`.
`provenance` carries the fields required by `docs/DATA_PROVENANCE.md`:
`database`, `accession`, `organism`, `platform`, `retrieved_on`, `citation`.

### `POST /api/samples/upload` (multipart/form-data)
Field `file`. Accepts `.fasta/.fa/.fna/.fastq/.fq`, optionally `.gz`.
The default limit is 64 GiB, configurable with `NANOPORE_MAX_UPLOAD_BYTES`.
`GET /api/storage` reports the current limit and free disk space. The server
reserves disk space (`NANOPORE_DISK_FREE_RESERVE_BYTES`, default 5 GiB).
Format is detected from **content**, not extension. The upload is streamed and
registered only after transfer, under a unique name. Read statistics are computed
during analysis.
Returns `201` with the `GET /api/samples/{id}` body.
Errors: `415` if the content is neither FASTA nor FASTQ; `413` if oversized;
`507` if insufficient disk space; `422` for incomplete multipart uploads.

### `POST /api/samples/{sample_id}/analyse`
Body: `{"tool": "blastn", "min_identity": 70.0, "min_coverage": 60.0,
        "run_virulence": true, "run_amr": true, "assembler": "none"}` (all optional).
`assembler` accepts `none` (default, search input directly), `flye`, or `unicycler`.
Choose assembly for sequencing reads; leave it off for reference genomes or already
assembled sequences. The selected tool assembles the input before reference alignment.
Unavailable assemblers return `503` before a job is created. Assembly failure fails
the job before alignment; there is no silent fallback to another assembler or raw reads.
Returns `202` with `{"job_id": "uuid", "sample_id": 1, "status": "queued"}`.

### `GET /api/jobs/{job_id}`
```json
{"job_id": "uuid", "sample_id": 1, "status": "running",
 "stage": "alignment_amr", "progress": 0.6, "started_at": "...",
 "finished_at": null, "error": null}
```
`status` ∈ `queued|running|succeeded|failed|cancelled`.
`stage` ∈ `read_statistics|assembly|alignment_virulence|alignment_amr|classification|report|done`.

### `GET /api/samples/{sample_id}/classification`
```json
{"sample_id": 1, "risk_level": "High", "risk_score": 62.5,
 "risk_score_unclamped": 62.5, "risk_score_saturated": false,
 "risk_rationale": ["Exotoxin genes detected (12)", "AMR genes detected (37)"],
 "virulence_categories": {"Exotoxin": 12, "Adherence": 8},
 "drug_classes": {"cephalosporin": 6, "carbapenem": 2},
 "last_line_drug_classes": ["carbapenem"],
 "caveats": ["Homology-based detection: presence of a gene sequence does not ..."],
 "input_kind": "reads",
 "abundance_interpretable": true,
 "categories": [
   {"category": "Exotoxin", "source": "VFDB", "vfc_id": "VFC0235",
    "gene_count": 12, "read_count": 240, "reads_per_kb_per_gb": 4331.6}],
 "genes": [
   {"gene_id": "VFG037176", "gene_name": "plc1", "product": "phospholipase C",
    "category": "Exotoxin", "organism": "Acinetobacter baumannii ACICU",
    "identity": 96.4, "gene_coverage": 91.2, "read_count": 18,
    "reads_per_kb_per_gb": 812.3, "aro_accession": null,
    "drug_classes": [], "resistance_mechanism": null}]}
```
For AMR genes `aro_accession`, `drug_classes` and `resistance_mechanism` are
populated from the Antibiotic Resistance Ontology and `vfc_id` is `null`. `source` is
`"VFDB"` or `"CARD"`.

**`caveats`** lists the stated limits of the assessment (homology-based detection,
no point mutations, and depth- or assembly-specific warnings). It is never empty.
Clients are expected to display it alongside `risk_score`; the score is not
interpretable without it.

**`virulence_categories`** and **`drug_classes`** map a detected category or drug
class to its gene count, ordered by descending count; **`last_line_drug_classes`**
names the subset of `drug_classes` the risk model treats as last-line agents. Together
with `risk_rationale` these form the score's audit trail — the contributions it was
computed from, so a reader can check the verdict rather than take it.

**`risk_score`** is capped at 100 (range 0--100). **`risk_score_unclamped`** is the
raw weighted sum before the cap at 100, and **`risk_score_saturated`** is `true` when the
two differ — that is, when the sample's category profile exceeded the top of the
scale. A saturated score is a *floor*: two saturated samples with different
unclamped sums both report 100, so saturated scores must not be compared or ranked
against one another. Clients displaying `risk_score` must indicate saturation when
the flag is set rather than presenting 100 as a measured value; the corresponding
`caveats` entry states the unclamped sum and the attainable maximum. The band
boundaries and category weights are expert-assigned and have not been calibrated
against labelled clinical outcomes (see `docs/AUDIT_FINDINGS.md` F34).

**`input_kind`** is `"reads"`, `"assembly"` or `"unknown"`, determined from read-length
statistics (`nanopore_pipeline/utils/input_kind.py`).
**`abundance_interpretable`** is `true` only for `"reads"`.

`read_count` and `reads_per_kb_per_gb` are returned regardless, because the API
reports what was computed and leaves presentation to the client. When
`abundance_interpretable` is `false` those fields **must not be shown as quantities**:
an assembly aligns once per reference gene irrespective of that gene's copy number, so
the normalised value reflects reference gene length rather than sample composition.
The reference frontend hides both columns and plots gene counts instead (F25).

The same caution applies to `/api/compare`: its `values` are `reads_per_kb_per_gb`, so
a comparison involving an assembled sample is not a quantitative comparison.

### `GET /api/samples/{sample_id}/hits?type=virulence|amr&limit=&offset=`
Paginated alignment hits:
`{"total": 412, "limit": 50, "offset": 0, "items": [{...}]}` where each item has
`query_id, reference_id, gene_name, identity, gene_coverage, query_coverage,
alignment_length, evalue, bitscore, category`.

### `GET /api/compare?sample_ids=1,2`
```json
{"samples": [{"id": 1, "name": "mrsa_f18_fixed", "input_kind": "assembly"},
             {"id": 5, "name": "test3_real_sra", "input_kind": "reads"}],
 "categories": [{"category": "Adherence",
                 "values": [1402.304, 814.3358],
                 "gene_counts": [9, 31],
                 "present_in": "both",
                 "log2_fold_change": 0.784}],
 "abundance_comparable": false,
 "caveat": "One or both samples are not read-level input, so these values are not a
            quantitative comparison: ..."}
```

| field | meaning |
|---|---|
| `values` | `reads_per_kb_per_gb` per sample, positionally matched to `samples`. |
| `gene_counts` | Distinct determinants detected per sample. Not depth-normalised, so it stays meaningful for assembled input. |
| `present_in` | `"both"`, `"a_only"` or `"b_only"`. Derived from row existence, **not** from an abundance value, so it remains correct when `values` are 0 or uninterpretable. |
| `log2_fold_change` | `log2(values[0] / values[1])`: positive means the **first** sample in `samples` is higher. `null` when either value is 0. |
| `abundance_comparable` | `true` only when **both** samples are read-level. |
| `caveat` | Present only when `abundance_comparable` is `false`. |

**Client obligation.** When `abundance_comparable` is `false`, `values` and
`log2_fold_change` must not be presented as quantitative results — a fold change between
an assembly and a set of reads compares a reference-gene-length artefact against a depth
measurement. Render `caveat`, and substitute `gene_counts` / `present_in`. A client that
does not recognise `abundance_comparable` should treat a missing field as `false` rather
than `true`, so an older client degrades to the cautious presentation. The reference
frontend withholds the fold-change chart, switches the axis to gene counts, and replaces
the fold-change column with detection presence (F28).

Note that the endpoint still returns `values` and `log2_fold_change` in this case: the API
reports what it measured and the client decides presentation. The flag is the contract, not
the omission of the fields.

### `GET /api/reference/aro/{aro_accession}`
`{"aro_accession": "ARO:3000979", "aro_name": "TEM-116", "definition": "...",
  "drug_classes": ["cephalosporin","monobactam","penicillin beta-lactam"],
  "resistance_mechanism": "antibiotic inactivation"}`

### `GET /api/samples/{sample_id}/report?format=html|json`
Returns the rendered report. `format=json` returns the same data the HTML is
built from, so the frontend can render it natively.

## The superseded unprefixed surface (deprecated)

The service also exposes an older, unprefixed route family that predates this
contract. It is **not** part of the contract and must not be used by new
clients. The routes below are marked `deprecated: true` in the OpenAPI schema,
so the flag propagates into generated clients and docs:

| Superseded route | Use instead |
| --- | --- |
| `GET /samples` | `GET /api/samples` |
| `GET /samples/{sample_name}` | `GET /api/samples/{sample_id}` |
| `POST /samples/upload` | `POST /api/samples/upload` |
| `GET /compare` | `GET /api/compare?sample_ids=` |
| `POST /classify/{sample_name}` | `GET /api/samples/{sample_id}/classification` |
| `GET /report/{sample_name}` | `GET /api/samples/{sample_id}/report` |

These are **not** field-for-field equivalents. For the same database rows the two
surfaces return different field sets — each omits fields the other supplies — so
a client cannot be pointed from one to the other without checking the fields it
reads. The unprefixed routes also address samples by *name* where the contract
addresses them by *id*.

They are retained rather than deleted because the repository holds no evidence
about external consumers; deletion is a decision for whoever knows the
deployment. `test_superseded_routes_are_marked_deprecated` pins the flags.

Routes with no `/api` equivalent — `GET /healthz`, `POST /run`, `POST /align`,
`POST /db/init`, `POST /db/load-vfdb`, `POST /db/load-card`, and
`GET /report/compare/{a}/{b}` — are operational or administrative, are
deliberately **not** deprecated, and are also outside this contract.

## Frontend requirements

* React 18 + TypeScript (strict), Vite, no `any` in application code.
* Types generated by hand into `src/types/api.ts` mirroring this document
  exactly; one interface per response body.
* Component decomposition — no monolithic component. At minimum:
  `SampleList`, `SampleDetail`, `UploadPanel`, `JobProgress`, `RiskBadge`,
  `CategoryChart`, `GeneTable`, `ComparePanel`, `AroTooltip`.
* Data fetching isolated in `src/api/client.ts`; components never call `fetch`
  directly. Errors surface as user-visible messages, never silent failures.
* Dev proxy `/api` → `http://localhost:8000` configured in `vite.config.ts`.
