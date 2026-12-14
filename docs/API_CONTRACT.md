# API contract — Nanopore Sequence Analysis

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
  "created_at": "2026-08-09T12:00:00Z", "risk_level": "High",
  "origin": "archive", "organism": "Staphylococcus aureus"}]
```
`origin` is `upload` (a file uploaded here), `archive` (a public-archive import) or
`workflow` (the result sample of an analysis workflow). `organism` comes from the archive
record, or from the source sample of a workflow result, and is `null` when not recorded.
These two fields are in the list only, for the sample overview; `GET /api/samples/{id}`
carries the full `provenance` instead.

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

### Public ENA run import

Reads of a public run can be imported by accession. Only the fixed ENA endpoints
and the allow-listed file host (`NANOPORE_ENA_ALLOWED_FILE_HOSTS`, default
`ftp.sra.ebi.ac.uk`) are contacted. A pasted ENA browser link is parsed for the
run accession and is never requested itself.

* `GET /api/ena/preview?source=DRR198813` looks up a run accession or an ENA run-page
  link and returns metadata, file name and size, MD5, `problems`, `existing_samples`,
  free disk space, and `importable`, `within_limit` and `fits_on_disk`. It does not
  download reads.
* `POST /api/ena/imports` with `{"source": "DRR198813", "allow_duplicate": false}`
  re-reads the metadata and starts a download. Returns `202` with the import
  (`import_id`, `accession`, `status`, `bytes_done`, `bytes_total`, `progress`,
  `file_name`, `source_url`, `error`, `sample_id`, `cancel_requested`, `organism`,
  `platform` and timestamps). `404` no such public run, `409` a sample with that
  accession already exists (resend with `allow_duplicate: true` to download again,
  or the import is already running), `413` larger than the limit, `422` not a run
  or not importable, `502` ENA unavailable or an unsafe answer, `507` not enough
  free disk space.
* `GET /api/ena/imports` lists the imports known to this server process, and
  `GET /api/ena/imports/{id}` returns one (`404` if unknown or forgotten).
  `POST /api/ena/imports/{id}/cancel` cancels one.

By default only runs on the `OXFORD_NANOPORE` platform
(`NANOPORE_ENA_ALLOWED_PLATFORMS`) with exactly one ENA FASTQ file whose size and MD5
ENA states are importable. The file is written under `SAMPLES_DIR/ena`, checked
against the stated size and MD5, and registered as a sample (provenance records the
accession) only after the check passes; a failed or cancelled download leaves no
sample. Downloads consume local disk. Import jobs are held in memory and a server
restart interrupts them. The default import limit is 64 GiB and can be configured
with `NANOPORE_ENA_MAX_DOWNLOAD_BYTES`; `GET /api/storage` reports it as
`ena_max_download_bytes`.

### `POST /api/samples/{sample_id}/analyse`
Body (all fields optional):
```json
{"tool": "blastn", "min_identity": 70.0, "min_coverage": 60.0,
 "run_virulence": true, "run_amr": true,
 "assembler": "none", "sample_composition": null, "genome_size_bp": null}
```
`tool` is `blastn` only. `min_identity` and `min_coverage` are percentages in
0--100; when omitted the server settings apply.

`assembler` is one of `none` (default, search the input directly), `flye`,
`unicycler` or `auto`. Choose assembly for sequencing reads; leave it off for
reference genomes or already assembled sequences. The selected tool assembles the
input before reference alignment. Assembly failure fails the job before alignment;
there is no silent fallback to another assembler or to the raw reads. A selected
assembler that is not installed returns `503` before a job is created.

`assembler: "auto"` lets the server choose from the estimated coverage of the
reads it would pass to an assembler (reads of at least
`ASSEMBLY_MIN_READ_LENGTH`, 1000 bp, divided by the genome size). It needs
`sample_composition`:

| `sample_composition` | `genome_size_bp` | Result |
|---|---|---|
| `single_isolate` | required, 100,000 to 20,000,000 | Coverage is estimated and the rule below is applied. |
| `mixed_or_unknown` | must be omitted | No assembly: the raw reads are searched, because the coverage of a single genome cannot be estimated. |

Rule for a single isolate (cut-offs in `config/settings.py`): estimated coverage
below 8x selects `none`, from 8x up to (not including) 25x selects `flye`
(isolate mode, `--genome-size` taken from `genome_size_bp`), and 25x or above
selects `unicycler`. An input that already looks assembled (few, very long
sequences) selects `none` whatever the coverage. The cut-offs are provisional:
they come from one coverage titration of one *E. coli* O157:H7 run, one run per
coverage level, and are not validated on other species, chemistries or clinical
samples. Every automatic decision carries `provisional: true` and the wording in
`threshold_basis`. `sample_composition` and `genome_size_bp` are accepted only
with `assembler: "auto"`; sending them with another value returns `422`, as do a
missing `sample_composition`, a missing or out-of-range `genome_size_bp` for a
single isolate, and a `genome_size_bp` for a mixed or unknown sample. The
decision is made when the request arrives and the pipeline recomputes it from the
parsed reads; it fails the job rather than run a different assembler.

Returns `202` with `{"job_id": "uuid", "sample_id": 1, "status": "queued",
"stage": ..., "progress": ..., "assembly": {...}}`. `assembly` is the decision
record described under [Assembly decision record](#assembly-decision-record).

### `GET /api/samples/{sample_id}/assembly-decision?sample_composition=&genome_size_bp=`
Shows what `assembler: "auto"` would choose for the sample without starting a job.
`sample_composition` (`single_isolate` or `mixed_or_unknown`) is required;
`genome_size_bp` follows the same rules as above (`422` otherwise). It uses the
same function and inputs as the analysis. The response is the decision record plus
`selected_tool_available` (`null` when no assembler is selected, otherwise whether
the tool is installed on the server), `total_bases` and `total_reads`. `404` for
an unknown sample, `400` when the sample file is not readable.

### Assembly decision record
Returned in `JobOut.assembly`, in `GET /api/samples/{id}` as `assembly_decision`
(read from the decision saved with the report, `null` before such a run), and by
the two preview routes.
```json
{"requested": "auto", "selected": "flye", "decided_by": "automatic",
 "sample_composition": "single_isolate", "genome_size_bp": 5500000,
 "estimated_coverage": 14.2, "assembler_input_bases": 78100000,
 "min_read_length": 1000,
 "reason": "estimated coverage 14.2x is between the provisional 8x and 25x cut-offs",
 "thresholds": {"min_assembly_coverage": 8.0, "unicycler_min_coverage": 25.0},
 "provisional": true, "threshold_basis": "Provisional research thresholds. ...",
 "flye_mode": "isolate", "flye_genome_size": "5.5m",
 "outcome": {"status": "...", "searched": "contigs", "contigs": 3,
             "n50": 5400000, "total_bases": 5500000, "error": null}}
```
`requested` is `none|flye|unicycler|auto` and `selected` is `none|flye|unicycler`.
`decided_by` is `automatic` or `user`. For a user choice the automatic-only fields
(`sample_composition`, `genome_size_bp`, `estimated_coverage`,
`assembler_input_bases`, `thresholds`, `threshold_basis`) are `null` and
`provisional` is `false`. `outcome` is `null` until the run has finished the
assembly step.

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
{"sample_id": 1, "risk_level": "High", "risk_score": 37.0,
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

**`risk_score`** is the plain sum of the contributions in `risk_rationale`, on a scale
of 0--100. The weights add up to exactly 100 (78 for virulence, 22 for resistance), so
the score is never capped and two samples with the same score have the same
contributions. The bands are `Critical` >= 42, `High` >= 30, `Medium` >= 15 and `Low`
below 15. They assign every combination of virulence categories and resistance terms to
the band that the earlier rule (maximum 165, capped at 100, bands 70 / 50 / 25) gave
it. The earlier `risk_score_unclamped` and `risk_score_saturated` fields were removed
together with the cap. The category weights and band boundaries are expert-assigned and
have not been calibrated against labelled clinical outcomes (see
`docs/AUDIT_FINDINGS.md` F34).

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

### `GET /api/compare?sample_ids=1,2[,3...]`
Takes 2 to 6 distinct sample ids (`400` otherwise). Per-sample arrays are positional and
parallel to `samples`, in the order the ids were given. The example shows two samples.
```json
{"samples": [{"id": 1, "name": "mrsa_f18_fixed", "input_kind": "assembly"},
             {"id": 5, "name": "test3_real_sra", "input_kind": "reads"}],
 "categories": [{"category": "Adherence",
                 "values": [1402.304, 814.3358],
                 "gene_counts": [9, 31],
                 "detected_in": [true, true],
                 "present_in": "both",
                 "log2_fold_change": 0.784}],
 "abundance_comparable": false,
 "caveat": "At least one sample is not read-level input, so these values are not a
            quantitative comparison: ..."}
```

| field | meaning |
|---|---|
| `values` | `reads_per_kb_per_gb` per sample, positionally matched to `samples`. |
| `gene_counts` | Distinct determinants detected per sample. Not depth-normalised, so it stays meaningful for assembled input. |
| `detected_in` | Whether the category was detected in each sample. Derived from row existence, **not** from an abundance value, so it remains correct when `values` are 0 or uninterpretable. |
| `present_in` | Two samples: `"both"`, `"a_only"` or `"b_only"`. More than two: `"all"` or `"some"`. Derived like `detected_in`. |
| `log2_fold_change` | Two samples only: `log2(values[0] / values[1])`: positive means the **first** sample in `samples` is higher. `null` when either value is 0, and always `null` for more than two samples (a fold change is pairwise). |
| `abundance_comparable` | `true` only when **all** samples are read-level. |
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

With `page` the response is instead one interactive report page, shown in the browser
(not a download). `page` ∈
`risk_dashboard|profile|vf_alignment_quality|amr_alignment_quality`. These are the
pages the pipeline's reporting step also writes to the results folder, but here they
are drawn at request time from the stored hits: no saved file is read or written, so
the score always equals that of `.../classification`. The alignment quality pages
state the thresholds recorded when the hits were stored
(`provenance.search_thresholds`); a threshold that was not recorded is shown as "not
supplied". `404` when there is nothing to draw, `409`/`400` as for
`.../classification`, `422` for another `page` or `format=json`.

## Staged workflow

The website runs an analysis in separate steps, so the user can look at the
statistics before choosing the assembly and the databases. The routes below belong
to `nanopore_pipeline/api/staged_workflow.py`. State is held in server memory only
and is lost on restart (the next request for a lost workflow returns `404`). Each
workflow gets its own result sample, so its alignments never replace the hits of
the source sample. Request bodies reject unknown fields (`422`).

### `POST /api/samples/{sample_id}/workflows`
Body (optional): `{"result_name": "T4 - MRSA252"}`. `result_name` is at most 100
characters, may contain letters, digits, spaces and `. , : ( ) + -` (and the
middle dot and en/em dash), and must not start with a dot. When omitted the result
sample is named `workflow_<sample id>_<workflow id>`. Returns `201` with the
workflow snapshot. `404` unknown sample, `400` unreadable input file, `409` when
a sample with that name already exists, `422` for an invalid name.

Workflow snapshot (returned by every route in this section):
```json
{"workflow_id": "uuid", "sample_id": 1, "status": "idle", "stage": null,
 "statistics": null, "assembly": null, "alignment": null, "error": null}
```
`status` is `idle`, `running` or `failed`. `stage` is `statistics`, `assembly` or
`alignment` while running and after the last step that ran. `statistics` holds the
read statistics once calculated, `assembly` the decision record (see above), and
`alignment` holds
`{"result_sample_id", "searched": "contigs|input sequences", "virulence_hits",
"amr_hits", "report_path", "notice"}` (a hit count is `null` for a database that
was not searched). `error` is set when `status` is `failed`; a failed workflow
cannot be continued, start a new one.

### `GET /api/workflows/{workflow_id}`
Returns the snapshot. `404` for an unknown workflow.

### `POST /api/workflows/{workflow_id}/statistics`
Starts the statistics step. `202` with the snapshot. `409` if the workflow is
running or failed, or the statistics were already calculated.

Besides counts, lengths (mean, median, shortest, longest), N50 and GC content, the
statistics hold:
* `mean_quality`: the arithmetic mean Phred score (FASTQ only). It overstates the
  accuracy, because Phred scores are logarithmic, and is shown for description only.
* `expected_error_rate`: the basecaller's predicted error rate, the mean of
  10^(-Q/10) over all bases (FASTQ only, otherwise `null`). It is a prediction from
  the quality scores, not a measurement against a reference genome.
* `length_breakdown`: `[{"min_length", "reads", "bases"}]` for 500, 1,000, 2,000 and
  5,000 bp, i.e. what each assembly read filter would keep.

### `GET /api/workflows/{workflow_id}/assembly-decision?sample_composition=&genome_size_bp=`
What `assembler: "auto"` would choose, using the statistics of this workflow.
Same parameters and `422` rules as the sample-level route. Returns the decision
record plus `selected_tool_available`, `total_bases` and `total_reads`. `409`
unless the statistics are calculated, the workflow is idle and the assembly step
has not run, or if the input file has changed.

### `POST /api/workflows/{workflow_id}/assembly`
Body: `{"assembler": "none", "sample_composition": null, "genome_size_bp": null}`,
with `assembler` one of `none|flye|unicycler|auto` and the same validation as
`POST /api/samples/{id}/analyse`. Starts the assembly step (for `none` it only
records the decision). The step requires success: an unavailable or failed
assembler fails the workflow. `202` with the snapshot. `409` unless the
statistics are done and no assembly was chosen yet.

Optional settings of a manual assembly. Every default is the configuration used
in the thesis evaluation, so a body without them reproduces that run:
* `min_read_length` (Flye or Unicycler): one of 500, 1000, 2000, 5000; default 1000.
  Shorter reads are left out of the assembly only.
* `flye` (Flye only): `{"read_type": "nano-raw|nano-hq|nano-corr", "mode":
  "metagenome|isolate", "genome_size_bp": 100000-20000000 or omitted (5 Mb),
  "min_overlap": 1000-10000 or null, "iterations": 0-10}`. Defaults: `nano-raw`,
  `metagenome` (`--meta`), 5 Mb, 1000, 1. An explicit `"min_overlap": null` lets
  Flye choose the overlap from the reads (never below 1,000 bp). The ranges are the
  ones Flye 2.9.5 accepts.

Unicycler's `--mode` is not offered: it changes only hybrid assembly with short
reads and has no effect on long-read-only input. The automatic rule (`auto`)
takes none of these settings, because its thresholds were set with the defaults.
`422` for settings that do not apply to the chosen assembler or are out of range.
The decision record then also holds `flye_read_type`, `flye_min_overlap`,
`flye_iterations`, the `min_read_length` actually used and `notes`, plain-language
cautions about the settings (for example a read filter below Flye's minimum
overlap, or Unicycler chosen, which has no mode for mixed samples). The same
settings are stored in the result sample's `provenance.staged_workflow.assembly_settings`.

### `POST /api/workflows/{workflow_id}/alignment`
Body: `{"run_virulence": true, "run_amr": true, "min_identity": null,
"min_coverage": null}` (`blastn` is always used). At least one database must be
selected (`422` otherwise). Searches the contigs when the assembly succeeded,
otherwise the input sequences (FASTQ and gzip input are converted to FASTA in a
temporary folder first). When both databases are searched it also classifies and
writes the report. `202` with the snapshot. `409` unless the assembly step is
done and no alignment has run.

### `POST /api/workflows/{workflow_id}/run`
Runs statistics, assembly and alignment in one request. The body is the union of
the assembly and alignment bodies. `202` with the snapshot. `409` if any step has
already run.

### Result samples
A result sample is created when the alignment step starts, with
`provenance.staged_workflow` (`workflow_id`, `source_sample_id`, `status`,
`run_virulence`, `run_amr`, `searched`, requested and effective identity and
coverage cut-offs, `assembler`, `selected_assembler`, `sample_composition`,
`genome_size_bp`, `assembly_settings`). Its `status` is `running` until the step finishes and then
`complete`. Consequences for the routes above:

* `GET /api/samples` lists a staged result sample only once it is `complete`.
* `GET /api/samples/{id}/classification` and `.../report` return `409` for a staged
  sample that did not complete, or in which only one of VFDB and CARD was searched.
* `GET /api/samples/{id}/hits?type=` returns `409` for a database that was not
  searched in that workflow, and `GET /api/samples/{id}` reports that database's
  `hit_counts` entry as `null`.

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
