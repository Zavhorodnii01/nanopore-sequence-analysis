import { useCallback, useMemo, useState } from 'react';
import type { ReactElement } from 'react';
import {
  getAssemblyDecision,
  getClassification,
  getHits,
  getSample,
  startAnalysis,
} from '../api/client';
import { describeError } from '../api/errors';
import { ReportPageLinks } from './ReportPageLinks';
import { SaveReportButton } from './SaveReportButton';
import { useAsyncResource } from '../hooks/useAsyncResource';
import { useDebouncedValue } from '../hooks/useDebouncedValue';
import { useJobPolling } from '../hooks/useJobPolling';
import type {
  AnalyseRequest,
  Assembler,
  HitType,
  JobState,
  SampleComposition,
} from '../types/api';
import {
  formatBases,
  formatEvalue,
  formatInteger,
  formatNumber,
  formatPercent,
  formatScore,
  formatTimestamp,
} from '../utils/format';
import { AssemblyDecisionView } from './AssemblyDecisionView';
import { CategoryChart } from './CategoryChart';
import { EmptyState } from './EmptyState';
import { ErrorNotice } from './ErrorNotice';
import { GeneTable } from './GeneTable';
import { JobProgress } from './JobProgress';
import { LoadingBlock } from './LoadingBlock';
import { LEVEL_WORDS, RiskBadge } from './RiskBadge';
import { WorkflowPanel } from './WorkflowPanel';

export interface SampleDetailProps {
  /** `null` renders a prompt to pick a sample rather than an empty panel. */
  readonly sampleId: number | null;
  /** Called after an analysis job settles so the sample list can refresh. */
  readonly onAnalysisComplete: (job: JobState) => void;
  readonly onSelectResult?: (sampleId: number) => void;
}

type Tab = 'profile' | 'genes' | 'hits';

const HIT_PAGE_SIZE = 50;

/** Accepted genome size for automatic selection, in Mb; mirrors the server's 100,000 to
 *  20,000,000 bp plausibility check (a guard against typing errors, not a biological limit). */
export const GENOME_SIZE_MIN_MB = 0.1;
export const GENOME_SIZE_MAX_MB = 20;

/** Everything in the analyse body except the fields that only automatic selection sends. */
type BaseParams = Required<Omit<AnalyseRequest, 'sample_composition' | 'genome_size_bp'>>;

interface AutoInputs {
  readonly genomeSizeBp: number | null;
  /** Why the automatic inputs cannot be used yet; `null` when they are complete. */
  readonly problem: string | null;
}

function checkAutoInputs(composition: SampleComposition | '', genomeSizeMb: string): AutoInputs {
  if (composition === '') {
    return { genomeSizeBp: null, problem: 'Choose the sample type for automatic selection.' };
  }
  if (composition === 'mixed_or_unknown') {
    return { genomeSizeBp: null, problem: null };
  }
  const mb = Number(genomeSizeMb);
  if (genomeSizeMb.trim() === '' || !Number.isFinite(mb)) {
    return {
      genomeSizeBp: null,
      problem: 'Enter the expected genome size of the isolate in Mb to estimate coverage.',
    };
  }
  if (mb < GENOME_SIZE_MIN_MB || mb > GENOME_SIZE_MAX_MB) {
    return {
      genomeSizeBp: null,
      problem: `Genome size must be between ${String(GENOME_SIZE_MIN_MB)} and ${String(
        GENOME_SIZE_MAX_MB,
      )} Mb for a single microbial isolate.`,
    };
  }
  return { genomeSizeBp: Math.round(mb * 1_000_000), problem: null };
}

/** Rationale lines end in their score contribution, e.g. "Exotoxin: 9 gene(s) detected (+25)".
 *  Split it off so the points render as a right-aligned pill; other lines pass through. */
function splitPoints(line: string): { text: string; points: string | null } {
  const match = /^(.*\S)\s+\(([+-]\d+(?:\.\d+)?)\)$/.exec(line);
  return match === null ? { text: line, points: null } : { text: match[1] ?? line, points: match[2] ?? null };
}

/**
 * Per-sample readout: `GET /api/samples/{id}`, `GET .../classification` and
 * `GET .../hits`, plus the analyse/poll cycle.
 */
export function SampleDetail({ sampleId, onAnalysisComplete, onSelectResult }: SampleDetailProps): ReactElement {
  const [tab, setTab] = useState<Tab>('profile');
  const [jobId, setJobId] = useState<string | null>(null);
  const [submitError, setSubmitError] = useState<string | null>(null);
  const [submitting, setSubmitting] = useState(false);
  const [params, setParams] = useState<BaseParams>({
    tool: 'blastn',
    assembler: 'none',
    min_identity: 70,
    min_coverage: 60,
    run_virulence: true,
    run_amr: true,
  });
  // Automatic selection inputs. No default sample type: the user must declare it.
  const [composition, setComposition] = useState<SampleComposition | ''>('');
  const [genomeSizeMb, setGenomeSizeMb] = useState('');
  const [hitType, setHitType] = useState<HitType>('virulence');
  const [hitOffset, setHitOffset] = useState(0);
  const [classificationToken, setClassificationToken] = useState(0);

  const sampleLoader = useMemo(
    () => (sampleId === null ? null : (signal: AbortSignal) => getSample(sampleId, signal)),
    [sampleId],
  );
  const sample = useAsyncResource(sampleLoader);
  const staged = sample.data?.id === sampleId ? sample.data.provenance?.staged_workflow : undefined;
  // An analysis that failed before the gene search (for example an assembler that built
  // nothing) is listed with its reason, but has no hits, profile, score or report.
  const failure = sample.data?.id === sampleId ? sample.data.provenance?.failure : undefined;
  const isPartial = failure !== undefined
    || (staged !== undefined && (!staged.run_virulence || !staged.run_amr || staged.status !== 'complete'));
  // A stored risk level means the sample was classified: its own results are on this page.
  const hasResults = sample.data?.id === sampleId && !isPartial
    && sample.data.risk_level !== null && sample.data.risk_level !== undefined;

  const classificationLoader = useMemo(() => {
    // Uploaded samples have no statistics until analysis. Classifying their empty
    // hit set would present a fabricated Low result before any search has run.
    if (sampleId === null || sample.data?.id !== sampleId || !sample.data.total_reads || isPartial) {
      return null;
    }
    // classificationToken forces a refetch after a job settles.
    void classificationToken;
    return (signal: AbortSignal) => getClassification(sampleId, signal);
  }, [sampleId, classificationToken, sample.data?.id, sample.data?.total_reads, isPartial]);
  const classification = useAsyncResource(classificationLoader);

  const hitsLoader = useMemo(() => {
    // Wait for the sample: a failed analysis has no hits to page through.
    if (sampleId === null || sample.data?.id !== sampleId || failure !== undefined) {
      return null;
    }
    return (signal: AbortSignal) =>
      getHits(sampleId, hitType, HIT_PAGE_SIZE, hitOffset, signal);
  }, [sampleId, hitType, hitOffset, failure, sample.data?.id]);
  const hits = useAsyncResource(hitsLoader);

  const handleSettled = useCallback(
    (job: JobState) => {
      onAnalysisComplete(job);
      if (job.status === 'succeeded') {
        setClassificationToken((token) => token + 1);
        sample.reload();
      }
    },
    [onAnalysisComplete, sample],
  );

  const polling = useJobPolling(jobId, 1500, handleSettled);

  const automatic = params.assembler === 'auto';
  const autoInputs = checkAutoInputs(composition, genomeSizeMb);
  // Debounced so typing a size sends one preview request; the first one parses the upload.
  // A primitive key: debouncing a fresh object would never settle.
  const previewKey = useDebouncedValue(
    automatic && autoInputs.problem === null && composition !== ''
      ? `${composition}|${autoInputs.genomeSizeBp === null ? '' : String(autoInputs.genomeSizeBp)}`
      : null,
    400,
  );
  const [keyComposition, keySize] = previewKey === null ? [null, null] : previewKey.split('|');
  const previewComposition: SampleComposition | null =
    keyComposition === 'single_isolate' || keyComposition === 'mixed_or_unknown'
      ? keyComposition
      : null;
  const previewGenomeSizeBp =
    keySize === undefined || keySize === null || keySize === '' ? null : Number(keySize);
  const previewLoader = useMemo(() => {
    if (sampleId === null || previewComposition === null) {
      return null;
    }
    return (signal: AbortSignal) =>
      getAssemblyDecision(sampleId, previewComposition, previewGenomeSizeBp, signal);
  }, [sampleId, previewComposition, previewGenomeSizeBp]);
  const preview = useAsyncResource(previewLoader);
  // The preview on screen must be for exactly the inputs that will be sent.
  const previewCurrent =
    preview.data !== null &&
    previewComposition === composition &&
    previewGenomeSizeBp === autoInputs.genomeSizeBp &&
    !preview.loading;
  const autoBlocked: string | null = !automatic
    ? null
    : autoInputs.problem ??
      (preview.error !== null
        ? 'The automatic decision could not be computed, so the analysis cannot start.'
        : !previewCurrent
          ? 'Waiting for the automatic decision for these inputs.'
          : preview.data?.selected_tool_available === false
            ? 'The automatically chosen assembler is not installed on the server.'
            : null);

  const runAnalysis = useCallback(async (): Promise<void> => {
    if (sampleId === null) {
      return;
    }
    setSubmitError(null);
    setSubmitting(true);
    try {
      // The automatic-selection fields are sent only with assembler 'auto'; the server
      // rejects them otherwise.
      let body: AnalyseRequest = params;
      if (params.assembler === 'auto' && composition !== '') {
        body =
          autoInputs.genomeSizeBp !== null
            ? { ...params, sample_composition: composition, genome_size_bp: autoInputs.genomeSizeBp }
            : { ...params, sample_composition: composition };
      }
      const accepted = await startAnalysis(sampleId, body);
      setJobId(accepted.job_id);
    } catch (cause: unknown) {
      setSubmitError(describeError(cause));
    } finally {
      setSubmitting(false);
    }
  }, [sampleId, params, composition, autoInputs.genomeSizeBp]);

  if (sampleId === null) {
    return (
      <section className="panel">
        <div className="panel__header">
          <h2 className="panel__title">Sample</h2>
        </div>
        <EmptyState
          message="No sample is open."
          hint="Open a sample from All samples or from the list on the left, or upload a new FASTA/FASTQ file."
        />
      </section>
    );
  }

  const detail = sample.data?.id === sampleId ? sample.data : null;
  const classificationData = !isPartial && detail?.total_reads && classification.data?.sample_id === sampleId ? classification.data : null;
  const virulenceGenes = (classificationData?.genes ?? []).filter(
    (gene) => gene.aro_accession === null,
  );
  const amrGenes = (classificationData?.genes ?? []).filter((gene) => gene.aro_accession !== null);

  return (
    <section className="panel" aria-labelledby="sample-detail-title">
      <div className="panel__header">
        <h2 className="panel__title panel__title--sample" id="sample-detail-title">
          {detail !== null ? detail.sample_name : `Sample ${String(sampleId)}`}
        </h2>
        <div className="panel__actions">
          {classificationData !== null ? (
            <RiskBadge
              level={classificationData.risk_level}
              score={classificationData.risk_score}
              size="md"
            />
          ) : detail !== null ? (
            // No badge until the sample has loaded: "Not analysed" would be a guess.
            <RiskBadge level={isPartial ? null : detail.risk_level} size="md" />
          ) : null}
          {!isPartial && classificationData !== null ? <SaveReportButton sampleId={sampleId} /> : null}
        </div>
      </div>

      <div className="panel__body stack">
        {sample.error !== null ? (
          <ErrorNotice title="Could not load sample" message={sample.error} onRetry={sample.reload} />
        ) : null}
        {failure !== undefined ? (
          <ErrorNotice title={`Analysis failed at the ${failure.stage} step (${failure.tool})`} message={failure.message}>
            {failure.source !== undefined ? <p className="notice__body muted small">{failure.source}</p> : null}
          </ErrorNotice>
        ) : null}
        {(sample.loading && detail === null) ||
        (classificationLoader !== null && classification.loading && classificationData === null) ? (
          <LoadingBlock
            label="sample"
            text={detail === null ? 'Loading sample…' : 'Loading virulence and resistance results…'}
            prominent
          />
        ) : null}

        {detail !== null && classificationData !== null ? (
          <ReportPageLinks
            sampleId={sampleId}
            categoryCount={classificationData.categories.length}
            virulenceHits={detail.hit_counts.virulence ?? 0}
            amrHits={detail.hit_counts.amr ?? 0}
          />
        ) : null}

        {detail !== null ? (
          <>
            <div className="stat-grid">
              <div className="stat">
                <div className="stat__label">Reads</div>
                <div className="stat__value">{detail.total_reads > 0 ? formatInteger(detail.total_reads) : 'Not calculated'}</div>
              </div>
              <div className="stat">
                <div className="stat__label">Bases</div>
                <div className="stat__value">{detail.total_reads > 0 ? formatBases(detail.total_bases) : 'Not calculated'}</div>
              </div>
              <div className="stat">
                <div className="stat__label">Mean length</div>
                <div className="stat__value">{detail.total_reads > 0 ? `${formatNumber(detail.mean_read_length, 0)} bp` : 'Not calculated'}</div>
              </div>
              <div className="stat">
                <div className="stat__label">N50</div>
                <div className="stat__value">{detail.total_reads > 0 ? formatInteger(detail.n50) : 'Not calculated'}</div>
              </div>
              <div className="stat">
                <div className="stat__label">GC content</div>
                <div className="stat__value">{detail.total_reads > 0 ? `${formatNumber(detail.mean_gc_content, 1)}%` : 'Not calculated'}</div>
              </div>
              <div className="stat">
                <div className="stat__label">Format</div>
                <div className="stat__value">{detail.source_format.toUpperCase()}</div>
              </div>
              <div className="stat">
                <div className="stat__label">VFDB hits</div>
                <div className="stat__value">{detail.hit_counts.virulence === null ? 'Not searched' : formatInteger(detail.hit_counts.virulence)}</div>
              </div>
              <div className="stat">
                <div className="stat__label">CARD hits</div>
                <div className="stat__value">{detail.hit_counts.amr === null ? 'Not searched' : formatInteger(detail.hit_counts.amr)}</div>
              </div>
            </div>

            {detail.assembly_decision !== undefined && detail.assembly_decision !== null ? (
              <details>
                <summary className="small">
                  Last recorded assembly decision (may predate the latest attempt):{' '}
                  {detail.assembly_decision.selected === 'none'
                    ? 'none'
                    : detail.assembly_decision.selected}
                  {detail.assembly_decision.decided_by === 'automatic'
                    ? ' (automatic, provisional)'
                    : ''}
                </summary>
                <AssemblyDecisionView
                  decision={detail.assembly_decision}
                  title="Assembly in the last analysis that reached the report stage"
                />
              </details>
            ) : null}

            <details>
              <summary className="small">File details</summary>
              <p className="muted small" style={{ margin: '6px 0 0' }}>
                Where the input file is stored, when it was registered, and where the sample came from.
              </p>
              <dl className="kv" style={{ marginTop: 6 }}>
                <dt>File path</dt>
                <dd>{detail.file_path}</dd>
                <dt>Registered</dt>
                <dd>{formatTimestamp(detail.created_at)}</dd>
                {detail.provenance?.database ? (
                  <>
                    <dt>Archive</dt>
                    <dd>{detail.provenance.database}</dd>
                    <dt>Accession</dt>
                    <dd>{detail.provenance.accession}</dd>
                    <dt>Organism</dt>
                    <dd>{detail.provenance.organism}</dd>
                    <dt>Platform</dt>
                    <dd>{detail.provenance.platform}</dd>
                    <dt>Retrieved</dt>
                    <dd>{detail.provenance.retrieved_on}</dd>
                    <dt>Citation</dt>
                    <dd>{detail.provenance.citation}</dd>
                  </>
                ) : detail.provenance?.staged_workflow ? (
                  <>
                    <dt>Result</dt><dd>Generated by a staged workflow; input: {detail.provenance.staged_workflow.searched}</dd>
                    <dt>Source sample</dt><dd>{detail.provenance.staged_workflow.source_sample_id !== undefined ? `#${String(detail.provenance.staged_workflow.source_sample_id)}` : 'Not recorded'}</dd>
                    <dt>Assembly requested</dt><dd>{detail.provenance.staged_workflow.assembler ?? 'Not recorded'}</dd>
                    <dt>Assembler selected</dt><dd>{detail.provenance.staged_workflow.selected_assembler ?? 'Not recorded'}</dd>
                    <dt>VFDB searched</dt><dd>{detail.provenance.staged_workflow.run_virulence ? 'Yes' : 'No'}</dd>
                    <dt>CARD searched</dt><dd>{detail.provenance.staged_workflow.run_amr ? 'Yes' : 'No'}</dd>
                    <dt>Minimum identity</dt><dd>{detail.provenance.staged_workflow.effective_min_identity != null ? `${String(detail.provenance.staged_workflow.effective_min_identity)}%${detail.provenance.staged_workflow.min_identity == null ? ' (default at run time)' : ''}` : 'Not recorded'}</dd>
                    <dt>Minimum gene coverage</dt><dd>{detail.provenance.staged_workflow.effective_min_coverage != null ? `${String(detail.provenance.staged_workflow.effective_min_coverage)}%${detail.provenance.staged_workflow.min_coverage == null ? ' (default at run time)' : ''}` : 'Not recorded'}</dd>
                    {detail.provenance.staged_workflow.sample_composition ? <><dt>Declared sample type</dt><dd>{detail.provenance.staged_workflow.sample_composition}</dd></> : null}
                    {detail.provenance.staged_workflow.genome_size_bp != null ? <><dt>Expected genome size</dt><dd>{formatBases(detail.provenance.staged_workflow.genome_size_bp)}</dd></> : null}
                  </>
                ) : detail.provenance?.archive_import ? (
                  <>
                    <dt>Provenance</dt>
                    <dd>Results loaded from a finished run: {detail.provenance.archive_import.run_label ?? 'run not named'}{detail.provenance.archive_import.run_date ? `, ${detail.provenance.archive_import.run_date}` : ''}</dd>
                  </>
                ) : (
                  <>
                    <dt>Provenance</dt>
                    <dd>Not recorded (locally uploaded sample)</dd>
                  </>
                )}
              </dl>
            </details>
          </>
        ) : null}

        <WorkflowPanel key={sampleId} sampleId={sampleId} onResult={onSelectResult ?? (() => {})} collapsedByDefault={staged !== undefined || hasResults} hasResults={hasResults} />
        {isPartial && failure === undefined ? <p className="muted small">This is a partial or incomplete workflow result. A combined classification and report are unavailable.</p> : null}
        <p className="muted small">The sample profile below shows this sample's stored results; Save report saves them as a file on this computer and opens it. Open the result sample from a completed workflow to inspect that workflow's output.</p>
        <details>
        <summary className="small">Previous analysis form</summary>
        <fieldset className="run-box" disabled={submitting || polling.polling}>
          <legend>Run analysis</legend>
          <div className="row">
            <label className="field">
              <span>Aligner</span>
              <select
                value={params.tool}
                onChange={(event) => {
                  setParams((current) => ({ ...current, tool: event.target.value }));
                }}
              >
                <option value="blastn">blastn</option>
              </select>
            </label>
            <label className="field">
              <span>Assembly</span>
              <select
                value={params.assembler}
                aria-describedby="assembly-help"
                onChange={(event) => {
                  const assembler = event.target.value as Assembler;
                  setParams((current) => ({ ...current, assembler }));
                }}
              >
                <option value="none">No assembly — search input directly</option>
                <option value="flye">Assemble reads with Flye</option>
                <option value="unicycler">Assemble reads with Unicycler</option>
                <option value="auto">Automatic: decide from sample statistics (provisional)</option>
              </select>
            </label>
            <label className="field">
              <span>Min identity %</span>
              <input
                type="number"
                min={0}
                max={100}
                step={0.5}
                value={params.min_identity}
                onChange={(event) => {
                  setParams((current) => ({
                    ...current,
                    min_identity: Number(event.target.value),
                  }));
                }}
              />
            </label>
            <label className="field">
              <span>Min coverage %</span>
              <input
                type="number"
                min={0}
                max={100}
                step={0.5}
                value={params.min_coverage}
                onChange={(event) => {
                  setParams((current) => ({
                    ...current,
                    min_coverage: Number(event.target.value),
                  }));
                }}
              />
            </label>
            <label className="checkbox">
              <input
                type="checkbox"
                checked={params.run_virulence}
                onChange={(event) => {
                  setParams((current) => ({ ...current, run_virulence: event.target.checked }));
                }}
              />
              VFDB virulence
            </label>
            <label className="checkbox">
              <input
                type="checkbox"
                checked={params.run_amr}
                onChange={(event) => {
                  setParams((current) => ({ ...current, run_amr: event.target.checked }));
                }}
              />
              CARD resistance
            </label>
            <button
              type="button"
              className="btn btn--primary"
              disabled={submitting || polling.polling || autoBlocked !== null}
              onClick={() => {
                void runAnalysis();
              }}
            >
              {submitting || polling.polling ? 'Running…' : 'Analyse'}
            </button>
          </div>

          <p className="muted small" id="assembly-help">
            Assembly is optional for sequencing reads. Leave it off for reference genomes or already
            assembled sequences. Automatic selection estimates coverage and applies provisional
            cut-offs; it shows its decision before the analysis starts.
          </p>

          {automatic ? (
            <div className="stack" data-testid="auto-assembly-inputs">
              <div className="row">
                <label className="field">
                  <span>Sample type</span>
                  <select
                    value={composition}
                    onChange={(event) => {
                      const value = event.target.value;
                      setComposition(
                        value === 'single_isolate' || value === 'mixed_or_unknown' ? value : '',
                      );
                    }}
                  >
                    <option value="">Choose sample type…</option>
                    <option value="single_isolate">Single isolate (one organism)</option>
                    <option value="mixed_or_unknown">Mixed or unknown</option>
                  </select>
                </label>
                {composition === 'single_isolate' ? (
                  <label className="field">
                    <span>Expected genome size (Mb)</span>
                    <input
                      type="number"
                      min={GENOME_SIZE_MIN_MB}
                      max={GENOME_SIZE_MAX_MB}
                      step={0.1}
                      placeholder="e.g. 5.0"
                      aria-describedby="genome-size-help"
                      value={genomeSizeMb}
                      onChange={(event) => {
                        setGenomeSizeMb(event.target.value);
                      }}
                    />
                  </label>
                ) : null}
              </div>
              {composition === 'single_isolate' ? (
                <p className="muted small" id="genome-size-help">
                  Use the approximate size of a reference genome of the species (for example about
                  5 Mb for E. coli or 2.8 Mb for S. aureus). Coverage is estimated as the bases in
                  reads of at least 1 kb divided by this size, so a wrong size changes the decision.
                </p>
              ) : null}
              {autoInputs.problem !== null ? (
                <p className="small" role="status">
                  {autoInputs.problem}
                </p>
              ) : null}
              {autoInputs.problem === null && preview.loading ? (
                <LoadingBlock label="automatic assembly decision" />
              ) : null}
              {autoInputs.problem === null && preview.error !== null ? (
                <ErrorNotice
                  title="Could not compute the automatic decision"
                  message={preview.error}
                  onRetry={preview.reload}
                />
              ) : null}
              {autoInputs.problem === null && previewCurrent && preview.data !== null ? (
                <AssemblyDecisionView
                  decision={preview.data}
                  title="Automatic decision for this run (preview)"
                />
              ) : null}
            </div>
          ) : null}

          {submitError !== null ? (
            <div style={{ marginTop: 8 }}>
              <ErrorNotice title="Could not start the analysis" message={submitError} />
            </div>
          ) : null}

          <div style={{ marginTop: 8 }}>
            <JobProgress
              job={polling.job}
              pollError={polling.error}
              polling={polling.polling}
              assemblyEnabled={
                automatic ? preview.data?.selected !== 'none' : params.assembler !== 'none'
              }
              onDismiss={() => {
                setJobId(null);
              }}
            />
          </div>
        </fieldset>
        </details>

        <div>
          <div className="tabs" role="tablist" aria-label="Sample views">
            <button
              type="button"
              role="tab"
              className="tab"
              aria-selected={tab === 'profile'}
              onClick={() => {
                setTab('profile');
              }}
            >
              Pathogenicity profile
            </button>
            <button
              type="button"
              role="tab"
              className="tab"
              aria-selected={tab === 'genes'}
              onClick={() => {
                setTab('genes');
              }}
            >
              Genes
            </button>
            <button
              type="button"
              role="tab"
              className="tab"
              aria-selected={tab === 'hits'}
              onClick={() => {
                setTab('hits');
              }}
            >
              Alignment hits
            </button>
          </div>

          <div style={{ paddingTop: 10 }}>
            {classification.error !== null && tab !== 'hits' ? (
              <ErrorNotice
                title="Could not load the classification"
                message={classification.error}
                onRetry={classification.reload}
              />
            ) : null}
            {classification.loading && classificationData === null && tab !== 'hits' ? (
              <LoadingBlock label="classification" />
            ) : null}

            {tab === 'profile' && classificationData !== null ? (
              <div className="stack">
                <div
                  className={`risk-summary risk-summary--${classificationData.risk_level.toLowerCase()}`}
                >
                  <p className="risk-summary__title">
                    Composite score: {LEVEL_WORDS[classificationData.risk_level]} (
                    {formatScore(classificationData.risk_score)} / 100)
                  </p>
                  {classificationData.risk_rationale.length > 0 ? (
                    <ul className="rationale">
                      {classificationData.risk_rationale.map((line) => {
                        const { text, points } = splitPoints(line);
                        return (
                          <li key={line}>
                            <span className="rationale__text">{text}</span>
                            {points !== null ? (
                              <span className="rationale__pts">{points}</span>
                            ) : null}
                          </li>
                        );
                      })}
                    </ul>
                  ) : (
                    <p className="notice__body">No rationale returned.</p>
                  )}
                </div>
                {classificationData.caveats.length > 0 ? (
                  <div className="notice notice--warning">
                    <p className="notice__title">Limits of this assessment</p>
                    <ul>
                      {classificationData.caveats.map((line) => (
                        <li key={line}>{line}</li>
                      ))}
                    </ul>
                  </div>
                ) : null}
                <p className="section-note">
                  {classificationData.abundance_interpretable
                    ? `Abundance per functional category. Virulence categories are VFDB's curated VFC
                       categories; resistance categories come from the CARD Antibiotic Resistance
                       Ontology. Units are reads per kilobase of reference gene per gigabase sequenced.`
                    : `This sample is assembled sequence, not reads, so abundance is not shown: a contig
                       aligns once per reference gene regardless of that gene's copy number. Categories
                       below are presence/absence with gene counts. Virulence categories are VFDB's
                       curated VFC categories; resistance categories come from the CARD Antibiotic
                       Resistance Ontology.`}
                </p>
                <CategoryChart
                  categories={classificationData.categories}
                  abundanceInterpretable={classificationData.abundance_interpretable}
                />
              </div>
            ) : null}

            {tab === 'genes' && classificationData !== null ? (
              <div className="stack">
                <h3 className="panel__title">
                  Antimicrobial resistance — CARD ({amrGenes.length})
                </h3>
                <GeneTable
                  genes={amrGenes}
                  abundanceInterpretable={classificationData.abundance_interpretable}
                  caption={
                    classificationData.abundance_interpretable
                      ? 'CARD resistance genes. ARO accession, drug classes and resistance mechanism come from the Antibiotic Resistance Ontology. Abundance in reads per kb per Gb.'
                      : 'CARD resistance genes detected in assembled sequence. ARO accession, drug classes and resistance mechanism come from the Antibiotic Resistance Ontology. Presence/absence only — abundance is not interpretable for an assembly.'
                  }
                />
                <h3 className="panel__title" style={{ marginTop: 10 }}>
                  Virulence — VFDB ({virulenceGenes.length})
                </h3>
                <GeneTable
                  genes={virulenceGenes}
                  abundanceInterpretable={classificationData.abundance_interpretable}
                  caption={
                    classificationData.abundance_interpretable
                      ? "VFDB virulence factors, categorised by VFDB's own curated VFC categories. Abundance in reads per kb per Gb."
                      : "VFDB virulence factors in assembled sequence, categorised by VFDB's own curated VFC categories. Presence/absence only — abundance is not interpretable for an assembly."
                  }
                />
              </div>
            ) : null}

            {tab === 'hits' ? (
              <div className="stack">
                <div className="row">
                  <label className="field">
                    <span>Hit set</span>
                    <select
                      value={hitType}
                      onChange={(event) => {
                        setHitType(event.target.value === 'amr' ? 'amr' : 'virulence');
                        setHitOffset(0);
                      }}
                    >
                      <option value="virulence">Virulence (VFDB)</option>
                      <option value="amr">Resistance (CARD)</option>
                    </select>
                  </label>
                  <span className="muted small">
                    {hits.data !== null
                      ? `${formatInteger(hits.data.offset + 1)}–${formatInteger(
                          Math.min(hits.data.offset + hits.data.items.length, hits.data.total),
                        )} of ${formatInteger(hits.data.total)}`
                      : ''}
                  </span>
                  <button
                    type="button"
                    className="btn btn--small"
                    disabled={hitOffset === 0}
                    onClick={() => {
                      setHitOffset((offset) => Math.max(0, offset - HIT_PAGE_SIZE));
                    }}
                  >
                    Previous
                  </button>
                  <button
                    type="button"
                    className="btn btn--small"
                    disabled={
                      hits.data === null || hitOffset + HIT_PAGE_SIZE >= hits.data.total
                    }
                    onClick={() => {
                      setHitOffset((offset) => offset + HIT_PAGE_SIZE);
                    }}
                  >
                    Next
                  </button>
                </div>

                {hits.error !== null ? (
                  <ErrorNotice
                    title="Could not load alignment hits"
                    message={hits.error}
                    onRetry={hits.reload}
                  />
                ) : null}
                {hits.loading && hits.data === null ? <LoadingBlock label="alignment hits" /> : null}

                {hits.data !== null && hits.data.items.length === 0 ? (
                  <EmptyState message="No alignment hits in this page." />
                ) : null}

                {hits.data !== null && hits.data.items.length > 0 ? (
                  <div className="table-scroll">
                    <table className="data">
                      <caption>
                        Gene coverage is the fraction of the reference gene covered and is the
                        detection-relevant measure. Query coverage is the fraction of the query
                        sequence covered; it is near zero by design for genome-scale queries and is
                        not a quality defect.
                      </caption>
                      <thead>
                        <tr>
                          <th scope="col">Query</th>
                          <th scope="col">Reference</th>
                          <th scope="col">Gene</th>
                          <th scope="col">Category</th>
                          <th scope="col" className="num">
                            Identity %
                          </th>
                          <th scope="col" className="num">
                            Gene cov. %
                          </th>
                          <th scope="col" className="num">
                            Query cov. %
                          </th>
                          <th scope="col" className="num">
                            Aln len
                          </th>
                          <th scope="col" className="num">
                            E-value
                          </th>
                          <th scope="col" className="num">
                            Bitscore
                          </th>
                        </tr>
                      </thead>
                      <tbody>
                        {hits.data.items.map((hit, index) => (
                          <tr key={`${hit.query_id}:${hit.reference_id}:${String(index)}`}>
                            <td className="id">{hit.query_id}</td>
                            <td className="id">{hit.reference_id}</td>
                            <td className="id">{hit.gene_name}</td>
                            <td>{hit.category}</td>
                            <td className="num">{formatPercent(hit.identity)}</td>
                            <td className="num">{formatPercent(hit.gene_coverage)}</td>
                            <td className="num muted">{formatPercent(hit.query_coverage, 3)}</td>
                            <td className="num">{formatInteger(hit.alignment_length)}</td>
                            <td className="num">{formatEvalue(hit.evalue)}</td>
                            <td className="num">{formatNumber(hit.bitscore, 1)}</td>
                          </tr>
                        ))}
                      </tbody>
                    </table>
                  </div>
                ) : null}
              </div>
            ) : null}
          </div>
        </div>
      </div>
    </section>
  );
}
