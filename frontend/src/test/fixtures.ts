import type {
  AssemblyPreview,
  ClassificationResponse,
  CompareResponse,
  GeneCall,
  HealthResponse,
  JobState,
  Sample,
  SampleDetailResponse,
} from '../types/api';

/** Fixtures shaped exactly like the bodies in docs/API_CONTRACT.md. */

export const healthFixture: HealthResponse = {
  status: 'ok',
  version: '1.0',
  database: 'connected',
  tools: { blastn: '2.17.0+', diamond: null, flye: '2.9.6' },
  reference_databases: {
    vfdb: { records: 4595, loaded: true },
    card: { records: 6052, loaded: true },
  },
};

export const sampleFixture: Sample = {
  id: 1,
  sample_name: 'mrsa_nanopore_sra',
  file_path: 'data/samples/mrsa_nanopore_sra.fastq',
  source_format: 'fastq',
  total_reads: 5000,
  total_bases: 5771498,
  mean_read_length: 1154.3,
  n50: 1387,
  mean_gc_content: 33.1,
  created_at: '2026-08-09T12:00:00Z',
  risk_level: 'High',
};

export const sampleDetailFixture: SampleDetailResponse = {
  ...sampleFixture,
  hit_counts: { virulence: 412, amr: 37 },
  provenance: {
    database: 'ENA',
    accession: 'ERR16664341',
    organism: 'Staphylococcus aureus',
    platform: 'OXFORD_NANOPORE GridION',
    retrieved_on: '2026-08-09',
    citation: 'PRJEB108014',
  },
};

export const virulenceGeneFixture: GeneCall = {
  gene_id: 'VFG037176',
  gene_name: 'plc1',
  product: 'phospholipase C',
  category: 'Exotoxin',
  source: 'VFDB',
  organism: 'Acinetobacter baumannii ACICU',
  identity: 96.4,
  gene_coverage: 91.2,
  read_count: 18,
  reads_per_kb_per_gb: 812.3,
  aro_accession: null,
  drug_classes: [],
  resistance_mechanism: null,
};

export const amrGeneFixture: GeneCall = {
  gene_id: 'gb|AY047358.1|',
  gene_name: 'TEM-116',
  product: 'class A beta-lactamase',
  category: 'beta-lactam resistance',
  source: 'CARD',
  organism: 'Escherichia coli',
  identity: 99.8,
  gene_coverage: 100,
  read_count: 41,
  reads_per_kb_per_gb: 2140.7,
  aro_accession: 'ARO:3000979',
  drug_classes: ['cephalosporin', 'monobactam', 'penicillin beta-lactam'],
  resistance_mechanism: 'antibiotic inactivation',
};

export const classificationFixture: ClassificationResponse = {
  sample_id: 1,
  risk_level: 'High',
  risk_score: 62.5,
  risk_score_unclamped: 62.5,
  risk_score_saturated: false,
  risk_rationale: ['Exotoxin genes detected (12)', 'AMR genes detected (37)'],
  virulence_categories: { Exotoxin: 12, Adherence: 8 },
  drug_classes: { cephalosporin: 6, carbapenem: 2 },
  last_line_drug_classes: ['carbapenem'],
  caveats: [
    'Homology-based detection: presence of a gene sequence does not establish that it is expressed, intact, or clinically active.',
    'The CARD protein-homolog model does not include resistance-conferring point mutations, so mutational resistance is not assessed.',
  ],
  input_kind: 'reads',
  abundance_interpretable: true,
  categories: [
    {
      category: 'Exotoxin',
      source: 'VFDB',
      vfc_id: 'VFC0235',
      gene_count: 12,
      read_count: 240,
      reads_per_kb_per_gb: 4331.6,
    },
    {
      category: 'beta-lactam resistance',
      source: 'CARD',
      vfc_id: null,
      gene_count: 4,
      read_count: 61,
      reads_per_kb_per_gb: 980.2,
    },
  ],
  genes: [virulenceGeneFixture, amrGeneFixture],
};

export const jobFixture: JobState = {
  job_id: '9f3b0d4a-1f43-4a2e-9a9e-5c0a2f1d77aa',
  sample_id: 1,
  status: 'running',
  stage: 'alignment_amr',
  progress: 0.6,
  started_at: '2026-08-09T12:01:00Z',
  finished_at: null,
  error: null,
};

/** Two read-level samples, so abundance IS comparable and fold changes are shown. */
export const compareFixture: CompareResponse = {
  samples: [
    { id: 1, name: 'mrsa_nanopore_sra', input_kind: 'reads' },
    { id: 2, name: 'metagenomic_nanopore_sra', input_kind: 'reads' },
  ],
  categories: [
    {
      category: 'Exotoxin',
      values: [4331.6, 128.4],
      gene_counts: [12, 3],
      log2_fold_change: 5.08,
      present_in: 'both',
    },
    {
      category: 'Adherence',
      values: [0, 612.5],
      gene_counts: [0, 9],
      log2_fold_change: null,
      present_in: 'b_only',
    },
  ],
  abundance_comparable: true,
};

/**
 * One assembled sample, so reads/kb/Gb is a gene-length artefact rather than a depth
 * measurement (F25) and the UI must not present fold changes as quantitative.
 */
export const compareAssemblyFixture: CompareResponse = {
  samples: [
    { id: 3, name: 'mrsa_reference_assembly', input_kind: 'assembly' },
    { id: 2, name: 'metagenomic_nanopore_sra', input_kind: 'reads' },
  ],
  categories: [
    {
      category: 'Exotoxin',
      values: [29_000_000, 128.4],
      gene_counts: [12, 3],
      log2_fold_change: 17.8,
      present_in: 'both',
    },
    {
      category: 'Adherence',
      values: [14_000_000, 612.5],
      gene_counts: [31, 9],
      log2_fold_change: 14.5,
      present_in: 'both',
    },
  ],
  abundance_comparable: false,
  caveat:
    'Sample mrsa_reference_assembly is assembled input, so abundance is not a depth '
    + 'measurement; fold changes between it and read-level input are not meaningful.',
};

/** Builds a `Response`-like object good enough for the client under test. */
export function jsonResponse(body: unknown, status = 200): Response {
  return new Response(JSON.stringify(body), {
    status,
    headers: { 'Content-Type': 'application/json' },
  });
}

/**
 * Assembled input: abundance must not be presented. Mirrors what the backend returns
 * for `data/samples/mrsa_reference.fasta` (one 2.9 Mb contig), where reads/kb/Gb is a
 * function of reference gene length rather than of the sample.
 */
export const assemblyClassificationFixture: ClassificationResponse = {
  ...classificationFixture,
  input_kind: 'assembly',
  abundance_interpretable: false,
  caveats: [
    ...classificationFixture.caveats,
    'Input is assembled sequence, not reads. Detection is presence/absence only: abundance figures (rpk, rpkm, reads per kb per Gb) are not interpretable, because a contig aligns once per reference gene irrespective of that gene\'s copy number or coverage depth.',
  ],
};

/**
 * A sample whose weighted category sum exceeded the top of the scale. The API
 * caps `risk_score` at 100 and sets `risk_score_saturated`; the unclamped sum is
 * retained so clients can state that the verdict is a floor
 * (docs/AUDIT_FINDINGS.md F34). Values match sample 5 of the shipped database.
 */
export const saturatedClassificationFixture: ClassificationResponse = {
  ...classificationFixture,
  risk_level: 'Critical',
  risk_score: 100,
  risk_score_unclamped: 140,
  risk_score_saturated: true,
  caveats: [
    'This sample saturates the score scale (uncapped sum 140 of a possible 165). The banded verdict is therefore a floor, not a ranking: a more heavily armed isolate would receive the same 100.',
    ...classificationFixture.caveats,
  ],
};

/** Wording of the server's `AUTO_THRESHOLD_BASIS` (config/settings.py). */
const thresholdBasis =
  'Provisional research thresholds. Set from real-read coverage titrations of one ' +
  'E. coli O157:H7 Sakai run (DRR198813): the lower cut-off from three random seeds between ' +
  '5x and 8x, the upper cut-off placed between the tested levels 20x and 30x (one seed). ' +
  'Not validated on other species, read ' +
  'chemistries or clinical samples, and not a clinical decision.';

/** `GET .../assembly-decision` for a single isolate at ~15x: Flye in isolate mode. */
export const autoFlyePreviewFixture: AssemblyPreview = {
  requested: 'auto',
  selected: 'flye',
  decided_by: 'automatic',
  sample_composition: 'single_isolate',
  genome_size_bp: 5_000_000,
  estimated_coverage: 15.2,
  assembler_input_bases: 76_000_000,
  min_read_length: 1000,
  reason: 'estimated coverage 15.2x is between the provisional 8x and 25x cut-offs',
  thresholds: { min_assembly_coverage: 8, unicycler_min_coverage: 25 },
  provisional: true,
  threshold_basis: thresholdBasis,
  flye_mode: 'isolate',
  flye_genome_size: '5.0m',
  outcome: null,
  selected_tool_available: true,
  total_bases: 80_000_000,
  total_reads: 9000,
};

/** `GET .../assembly-decision` for a mixed or unknown sample: no assembly. */
export const mixedPreviewFixture: AssemblyPreview = {
  ...autoFlyePreviewFixture,
  selected: 'none',
  sample_composition: 'mixed_or_unknown',
  genome_size_bp: null,
  estimated_coverage: null,
  reason:
    'genome size unknown (sample declared mixed or of unknown composition), so the coverage ' +
    'of a single genome cannot be estimated and the automatic rule does not assemble; the raw ' +
    'reads are searched. This is a conservative default, not evidence that assembly would fail',
  flye_mode: null,
  flye_genome_size: null,
  selected_tool_available: null,
};
