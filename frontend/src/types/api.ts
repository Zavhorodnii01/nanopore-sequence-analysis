/**
 * Hand-written mirror of docs/API_CONTRACT.md (version 1.0).
 *
 * One interface per response body. Nothing here may be invented: every field
 * below appears in the contract. Fields typed as `T | null` are documented as
 * nullable by the contract, or are absent for entities that have not been
 * analysed yet (see README.md, "Contract mapping").
 *
 * Note on nomenclature (docs/AUDIT_FINDINGS.md F9): abundance is
 * `reads_per_kb_per_gb` - reads per kilobase of reference gene per gigabase
 * sequenced. TPM is an RNA-seq transcript measure and is deliberately absent
 * from the API and from this file.
 */

/** `GET /api/health` -> `status` field values seen in the contract. */
export type RiskLevel = 'Low' | 'Medium' | 'High' | 'Critical';

export type JobStatus = 'queued' | 'running' | 'succeeded' | 'failed' | 'cancelled';

export type JobStage =
  | 'read_statistics'
  | 'assembly'
  | 'alignment_virulence'
  | 'alignment_amr'
  | 'classification'
  | 'report'
  | 'done';

/** Sequence format detected from file *content* by the backend, not from the extension. */
export type SourceFormat = 'fasta' | 'fastq';

/** `type` query parameter of `GET /api/samples/{sample_id}/hits`. */
export type HitType = 'virulence' | 'amr';

/** Reference database a functional category originates from. */
export type CategorySource = 'VFDB' | 'CARD';

/** `format` query parameter of `GET /api/samples/{sample_id}/report`. */
export type ReportFormat = 'html' | 'json';

/** `page` query parameter of `GET /api/samples/{sample_id}/report`. */
export type ReportPage =
  | 'risk_dashboard'
  | 'profile'
  | 'vf_alignment_quality'
  | 'amr_alignment_quality';

/** Error envelope: `{"detail": "<message>"}`. */
export interface ApiErrorBody {
  readonly detail: string;
}

/** One entry of `reference_databases` in `GET /api/health`. */
export interface ReferenceDatabaseStatus {
  readonly records: number;
  readonly loaded: boolean;
}

/** `GET /api/health` */
export interface HealthResponse {
  readonly status: string;
  readonly version: string;
  readonly database: string;
  /** Version string per external binary, or `null` when the binary is absent. */
  readonly tools: Readonly<Record<string, string | null>>;
  readonly reference_databases: Readonly<Record<string, ReferenceDatabaseStatus>>;
}

/** One element of `GET /api/samples`. */
export interface Sample {
  readonly id: number;
  readonly sample_name: string;
  readonly file_path: string;
  readonly source_format: SourceFormat;
  readonly total_reads: number;
  readonly total_bases: number;
  readonly mean_read_length: number;
  readonly n50: number;
  readonly mean_gc_content: number;
  /** ISO-8601 UTC. */
  readonly created_at: string;
  /** `null` until the sample has been classified. */
  readonly risk_level: RiskLevel | null;
  /** `GET /api/samples` only: where the sample came from. */
  readonly origin?: SampleOrigin;
  /** `GET /api/samples` only: organism named by an archive record, when known. */
  readonly organism?: string | null;
}

/** `upload`: a file uploaded here; `archive`: imported from a public archive;
 *  `workflow`: the result sample of an analysis workflow. */
export type SampleOrigin = 'upload' | 'archive' | 'workflow';

/** `provenance` block of `GET /api/samples/{sample_id}` (see docs/DATA_PROVENANCE.md). */
export interface SampleProvenance {
  readonly database?: string;
  readonly accession?: string;
  readonly organism?: string;
  readonly platform?: string;
  /** ISO-8601 date the record was retrieved from the public archive. */
  readonly retrieved_on?: string;
  readonly citation?: string;
  readonly staged_workflow?: { readonly status: string; readonly run_virulence: boolean;
    readonly run_amr: boolean; readonly searched: string; readonly source_sample_id?: number;
    readonly assembler?: string; readonly selected_assembler?: string;
    readonly sample_composition?: string | null; readonly genome_size_bp?: number | null;
    readonly min_identity?: number | null; readonly min_coverage?: number | null;
    readonly effective_min_identity?: number | null; readonly effective_min_coverage?: number | null };
  /** Set for results loaded from a finished run (`scripts/import_archive_results.py`). */
  readonly archive_import?: { readonly run_label?: string; readonly run_date?: string };
  /** Set when the analysis stopped before the gene search: there are no results. */
  readonly failure?: { readonly stage: string; readonly tool: string; readonly message: string;
    readonly source?: string };
}

/** `hit_counts` block of `GET /api/samples/{sample_id}`. */
export interface SampleHitCounts {
  readonly virulence: number | null;
  readonly amr: number | null;
}

/** `GET /api/samples/{sample_id}` and the `201` body of `POST /api/samples/upload`. */
export interface SampleDetailResponse extends Sample {
  readonly hit_counts: SampleHitCounts;
  /** `null` for user-uploaded samples with no archive provenance. */
  readonly provenance: SampleProvenance | null;
  /**
   * Assembly decision of the last analysis that reached the report stage. `null` (or
   * absent, for older servers) when no such run is recorded.
   */
  readonly assembly_decision?: AssemblyDecision | null;
}

/**
 * Optional preprocessing before reference screening. `auto` lets the server choose from
 * estimated coverage with provisional thresholds (see `AssemblyDecision`).
 */
export type Assembler = 'none' | 'flye' | 'unicycler' | 'auto';

/** What actually runs: `auto` always resolves to one of these. */
export type SelectedAssembler = 'none' | 'flye' | 'unicycler';

/**
 * Declared by the user for `assembler: 'auto'`. Only a single isolate has one genome size,
 * so only then can coverage be estimated.
 */
export type SampleComposition = 'single_isolate' | 'mixed_or_unknown';

export interface AssemblyThresholds {
  readonly min_assembly_coverage: number;
  readonly unicycler_min_coverage: number;
}

/** What the assembly step produced; filled in after the run. */
export interface AssemblyOutcome {
  readonly status: string;
  /** `'contigs'` or `'input sequences'`. */
  readonly searched: string;
  readonly contigs: number | null;
  readonly n50: number | null;
  readonly total_bases: number | null;
  readonly error: string | null;
}

/**
 * Which assembler runs (or ran) and why. `provisional` is true for every automatic
 * decision: the cut-offs come from one strain with one run per coverage level
 * (`threshold_basis`) and are not a validation.
 */
export interface AssemblyDecision {
  readonly requested: Assembler;
  readonly selected: SelectedAssembler;
  readonly decided_by: 'automatic' | 'user';
  readonly sample_composition: SampleComposition | null;
  readonly genome_size_bp: number | null;
  /** Bases in reads >= `min_read_length` divided by the genome size; `null` if unknown. */
  readonly estimated_coverage: number | null;
  readonly assembler_input_bases: number | null;
  readonly min_read_length: number;
  readonly reason: string;
  readonly thresholds: AssemblyThresholds | null;
  readonly provisional: boolean;
  readonly threshold_basis: string | null;
  readonly flye_mode: string | null;
  readonly flye_genome_size: string | null;
  /** Absent in decisions stored before these settings could be changed. */
  readonly flye_read_type?: FlyeReadType | null;
  /** `null` with Flye selected: Flye chose the overlap itself (never below 1,000 bp). */
  readonly flye_min_overlap?: number | null;
  readonly flye_iterations?: number | null;
  /** Plain-language cautions about the chosen settings. */
  readonly notes?: readonly string[];
  readonly outcome: AssemblyOutcome | null;
}

/** Flye's Nanopore read types: how error-prone the reads are. */
export type FlyeReadType = 'nano-raw' | 'nano-hq' | 'nano-corr';
export type FlyeMode = 'metagenome' | 'isolate';

/** Manual Flye settings of the staged workflow; every field defaults to the evaluated run. */
export interface FlyeOptions {
  readonly read_type: FlyeReadType;
  readonly mode: FlyeMode;
  readonly genome_size_bp?: number;
  /** `null` lets Flye choose the minimum overlap from the reads. */
  readonly min_overlap: number | null;
  readonly iterations: number;
}

/** `GET /api/samples/{sample_id}/assembly-decision`: the automatic decision before a run. */
export interface AssemblyPreview extends AssemblyDecision {
  /** `null` when no assembler is selected. */
  readonly selected_tool_available: boolean | null;
  readonly total_bases: number;
  readonly total_reads: number;
}

/** Request body of `POST /api/samples/{sample_id}/analyse`; every field optional. */
export interface AnalyseRequest {
  readonly tool?: string;
  readonly assembler?: Assembler;
  /** Required with `assembler: 'auto'`; rejected otherwise. */
  readonly sample_composition?: SampleComposition;
  /** Required with `'single_isolate'`; rejected otherwise. */
  readonly genome_size_bp?: number;
  readonly min_identity?: number;
  readonly min_coverage?: number;
  readonly run_virulence?: boolean;
  readonly run_amr?: boolean;
}

/** `202` body of `POST /api/samples/{sample_id}/analyse`. */
export interface AnalyseAccepted {
  readonly job_id: string;
  readonly sample_id: number;
  readonly status: JobStatus;
}

/** `GET /api/jobs/{job_id}` */
export interface JobState {
  readonly job_id: string;
  readonly sample_id: number;
  readonly status: JobStatus;
  readonly stage: JobStage;
  /** 0.0 - 1.0. */
  readonly progress: number;
  readonly started_at: string | null;
  readonly finished_at: string | null;
  readonly error: string | null;
  /** Assembly decision shown from submission; replaced with the outcome when the run ends. */
  readonly assembly?: AssemblyDecision | null;
}

/**
 * One element of `categories` in `GET /api/samples/{sample_id}/classification`.
 * `vfc_id` is a VFDB curated category id (VFC0001 ... VFC0346) for virulence
 * categories and `null` for CARD/AMR categories.
 */
export interface CategoryAbundance {
  readonly category: string;
  readonly source: CategorySource;
  readonly vfc_id: string | null;
  readonly gene_count: number;
  readonly read_count: number;
  /** Reads per kilobase of reference gene per gigabase sequenced. Not TPM. */
  readonly reads_per_kb_per_gb: number;
}

/**
 * One element of `genes` in `GET /api/samples/{sample_id}/classification`.
 * For AMR genes `aro_accession`, `drug_classes` and `resistance_mechanism` come
 * from the CARD Antibiotic Resistance Ontology; for virulence genes they are
 * `null` / empty.
 */
export interface GeneCall {
  readonly gene_id: string;
  readonly gene_name: string;
  readonly product: string;
  readonly category: string;
  /** Reference database the call came from. */
  readonly source: CategorySource;
  readonly organism: string;
  /** Percent identity of the alignment. */
  readonly identity: number;
  /** Fraction (percent) of the *reference gene* covered - the detection-relevant coverage. */
  readonly gene_coverage: number;
  readonly read_count: number;
  readonly reads_per_kb_per_gb: number;
  readonly aro_accession: string | null;
  readonly drug_classes: readonly string[];
  readonly resistance_mechanism: string | null;
}

/**
 * Whether the sample is raw reads or assembled sequence. Reported by the backend
 * (`utils/input_kind.py`) because it decides whether abundance can be interpreted at
 * all: an assembly aligns once per reference gene irrespective of copy number.
 */
export type InputKind = 'reads' | 'assembly' | 'unknown';

/** `GET /api/samples/{sample_id}/classification` */
export interface ClassificationResponse {
  readonly sample_id: number;
  readonly risk_level: RiskLevel;
  /**
   * Plain sum of the contributions in `risk_rationale`, on a scale of 0-100. The weights
   * add up to exactly 100, so the score is never capped. Bands: Critical >= 42,
   * High >= 30, Medium >= 15, Low < 15.
   */
  readonly risk_score: number;
  readonly risk_rationale: readonly string[];
  /**
   * Detected virulence category -> gene count, ordered by descending count. Part of
   * the score's audit trail: these are the contributions the score is built from.
   */
  readonly virulence_categories: Readonly<Record<string, number>>;
  /** Drug class -> resistance gene count, from the Antibiotic Resistance Ontology. */
  readonly drug_classes: Readonly<Record<string, number>>;
  /**
   * Drug classes among `drug_classes` that the risk model treats as last-line
   * (carbapenem, colistin, and similar). Flagged separately because resistance here
   * carries different clinical weight from resistance to a first-line agent.
   */
  readonly last_line_drug_classes: readonly string[];
  /** Stated limits qualifying the score; always non-empty. Render them, do not hide them. */
  readonly caveats: readonly string[];
  readonly input_kind: InputKind;
  /** `false` for assemblies: abundance columns must be suppressed, not displayed. */
  readonly abundance_interpretable: boolean;
  readonly categories: readonly CategoryAbundance[];
  readonly genes: readonly GeneCall[];
}

/** One element of `items` in `GET /api/samples/{sample_id}/hits`. */
export interface AlignmentHit {
  readonly query_id: string;
  readonly reference_id: string;
  readonly gene_name: string;
  readonly identity: number;
  /** Fraction of the reference gene covered by the alignment. */
  readonly gene_coverage: number;
  /**
   * Fraction of the *query* covered. Near zero by design for genome-scale
   * queries (a 2.9 Mb contig against a 1 kb gene); it is not a quality defect.
   */
  readonly query_coverage: number;
  readonly alignment_length: number;
  readonly evalue: number;
  readonly bitscore: number;
  readonly category: string;
}

/** `GET /api/samples/{sample_id}/hits?type=&limit=&offset=` */
export interface HitPage {
  readonly total: number;
  readonly limit: number;
  readonly offset: number;
  readonly items: readonly AlignmentHit[];
}

/** One element of `samples` in `GET /api/compare`. */
export interface CompareSampleRef {
  readonly id: number;
  readonly name: string;
  /** Decided by `nanopore_pipeline/utils/input_kind.py` from read-length statistics. */
  readonly input_kind: InputKind;
}

/**
 * One element of `categories` in `GET /api/compare`. `values`, `gene_counts` and
 * `detected_in` are positional and parallel to `samples` (2 to 6 of them).
 * `log2_fold_change` is pairwise: `null` when either value is 0 or when more than two
 * samples are compared.
 */
export interface CompareCategory {
  readonly category: string;
  /** reads/kb/Gb per sample. Only quantitative when
   *  `CompareResponse.abundance_comparable` is true. */
  readonly values: readonly number[];
  /** Distinct genes detected per category per sample. Always meaningful,
   *  including for assembled input, so this is what to plot when abundance is not. */
  readonly gene_counts: readonly number[];
  /** Whether the category was detected in each sample. Derived from row presence, not
   *  abundance, so it stays correct when abundance is null or uninterpretable. */
  readonly detected_in?: readonly boolean[];
  readonly log2_fold_change: number | null;
  /** Two samples: `both`, `a_only` or `b_only`; more than two: `all` or `some`. */
  readonly present_in: 'both' | 'a_only' | 'b_only' | 'all' | 'some';
}

/** Server-side limit of `GET /api/compare` (routes.py `MAX_COMPARE_SAMPLES`). */
export const MAX_COMPARE_SAMPLES = 6;

/** `GET /api/compare?sample_ids=1,2,3` (2 to 6 ids) */
export interface CompareResponse {
  readonly samples: readonly CompareSampleRef[];
  readonly categories: readonly CompareCategory[];
  /**
   * True only when ALL samples are read-level input. `values` are reads/kb/Gb, so a
   * comparison involving an assembled sample compares a reference-gene-length artefact
   * against a depth measurement (F25). When false, do NOT present fold changes as
   * quantitative — show shared/unique gene presence instead.
   */
  readonly abundance_comparable: boolean;
  /** Present only when `abundance_comparable` is false. Render it; do not drop it. */
  readonly caveat?: string;
}

/** `GET /api/reference/aro/{aro_accession}` */
export interface AroTerm {
  readonly aro_accession: string;
  readonly aro_name: string;
  readonly definition: string;
  readonly drug_classes: readonly string[];
  readonly resistance_mechanism: string | null;
}

/**
 * `GET /api/samples/{sample_id}/report?format=json`.
 * The contract states this returns "the same data the HTML is built from" but
 * does not specify a schema, so it is typed as `unknown` rather than invented.
 */
export type ReportJson = unknown;
