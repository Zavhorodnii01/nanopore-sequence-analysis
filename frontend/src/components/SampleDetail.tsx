import { useCallback, useMemo, useState } from 'react';
import type { ReactElement } from 'react';
import { getClassification, getHits, getSample, reportUrl, startAnalysis } from '../api/client';
import { describeError } from '../api/errors';
import { useAsyncResource } from '../hooks/useAsyncResource';
import { useJobPolling } from '../hooks/useJobPolling';
import type { AnalyseRequest, Assembler, HitType, JobState } from '../types/api';
import {
  formatBases,
  formatEvalue,
  formatInteger,
  formatNumber,
  formatPercent,
  formatTimestamp,
} from '../utils/format';
import { CategoryChart } from './CategoryChart';
import { EmptyState } from './EmptyState';
import { ErrorNotice } from './ErrorNotice';
import { GeneTable } from './GeneTable';
import { JobProgress } from './JobProgress';
import { LoadingBlock } from './LoadingBlock';
import { RiskBadge } from './RiskBadge';

export interface SampleDetailProps {
  /** `null` renders a prompt to pick a sample rather than an empty panel. */
  readonly sampleId: number | null;
  /** Called after an analysis job settles so the sample list can refresh. */
  readonly onAnalysisComplete: (job: JobState) => void;
}

type Tab = 'profile' | 'genes' | 'hits';

const HIT_PAGE_SIZE = 50;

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
export function SampleDetail({ sampleId, onAnalysisComplete }: SampleDetailProps): ReactElement {
  const [tab, setTab] = useState<Tab>('profile');
  const [jobId, setJobId] = useState<string | null>(null);
  const [submitError, setSubmitError] = useState<string | null>(null);
  const [submitting, setSubmitting] = useState(false);
  const [params, setParams] = useState<Required<AnalyseRequest>>({
    tool: 'blastn',
    assembler: 'none',
    min_identity: 80,
    min_coverage: 60,
    run_virulence: true,
    run_amr: true,
  });
  const [hitType, setHitType] = useState<HitType>('virulence');
  const [hitOffset, setHitOffset] = useState(0);
  const [classificationToken, setClassificationToken] = useState(0);

  const sampleLoader = useMemo(
    () => (sampleId === null ? null : (signal: AbortSignal) => getSample(sampleId, signal)),
    [sampleId],
  );
  const sample = useAsyncResource(sampleLoader);

  const classificationLoader = useMemo(() => {
    if (sampleId === null) {
      return null;
    }
    // classificationToken forces a refetch after a job settles.
    void classificationToken;
    return (signal: AbortSignal) => getClassification(sampleId, signal);
  }, [sampleId, classificationToken]);
  const classification = useAsyncResource(classificationLoader);

  const hitsLoader = useMemo(() => {
    if (sampleId === null) {
      return null;
    }
    return (signal: AbortSignal) =>
      getHits(sampleId, hitType, HIT_PAGE_SIZE, hitOffset, signal);
  }, [sampleId, hitType, hitOffset]);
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

  const runAnalysis = useCallback(async (): Promise<void> => {
    if (sampleId === null) {
      return;
    }
    setSubmitError(null);
    setSubmitting(true);
    try {
      const accepted = await startAnalysis(sampleId, params);
      setJobId(accepted.job_id);
    } catch (cause: unknown) {
      setSubmitError(describeError(cause));
    } finally {
      setSubmitting(false);
    }
  }, [sampleId, params]);

  if (sampleId === null) {
    return (
      <section className="panel">
        <div className="panel__header">
          <h2 className="panel__title">Sample</h2>
        </div>
        <EmptyState
          message="No sample selected."
          hint="Choose a sample from the list, or upload a new FASTA/FASTQ file."
        />
      </section>
    );
  }

  const detail = sample.data;
  const virulenceGenes = (classification.data?.genes ?? []).filter(
    (gene) => gene.aro_accession === null,
  );
  const amrGenes = (classification.data?.genes ?? []).filter((gene) => gene.aro_accession !== null);

  return (
    <section className="panel" aria-labelledby="sample-detail-title">
      <div className="panel__header">
        <h2 className="panel__title panel__title--sample" id="sample-detail-title">
          {detail !== null ? detail.sample_name : `Sample ${String(sampleId)}`}
        </h2>
        <div className="panel__actions">
          {classification.data !== null ? (
            <RiskBadge
              level={classification.data.risk_level}
              score={classification.data.risk_score}
              saturated={classification.data.risk_score_saturated}
              size="md"
            />
          ) : (
            <RiskBadge level={detail?.risk_level ?? null} size="md" />
          )}
          <a
            className="btn btn--small"
            href={reportUrl(sampleId, 'html')}
            target="_blank"
            rel="noreferrer"
          >
            HTML report
          </a>
        </div>
      </div>

      <div className="panel__body stack">
        {sample.error !== null ? (
          <ErrorNotice title="Could not load sample" message={sample.error} onRetry={sample.reload} />
        ) : null}
        {sample.loading && detail === null ? <LoadingBlock label="sample metadata" /> : null}

        {detail !== null ? (
          <>
            <div className="stat-grid">
              <div className="stat">
                <div className="stat__label">Reads</div>
                <div className="stat__value">{formatInteger(detail.total_reads)}</div>
              </div>
              <div className="stat">
                <div className="stat__label">Bases</div>
                <div className="stat__value">{formatBases(detail.total_bases)}</div>
              </div>
              <div className="stat">
                <div className="stat__label">Mean length</div>
                <div className="stat__value">{formatNumber(detail.mean_read_length, 0)} bp</div>
              </div>
              <div className="stat">
                <div className="stat__label">N50</div>
                <div className="stat__value">{formatInteger(detail.n50)}</div>
              </div>
              <div className="stat">
                <div className="stat__label">GC content</div>
                <div className="stat__value">{formatNumber(detail.mean_gc_content, 1)}%</div>
              </div>
              <div className="stat">
                <div className="stat__label">Format</div>
                <div className="stat__value">{detail.source_format.toUpperCase()}</div>
              </div>
              <div className="stat">
                <div className="stat__label">VFDB hits</div>
                <div className="stat__value">{formatInteger(detail.hit_counts.virulence)}</div>
              </div>
              <div className="stat">
                <div className="stat__label">CARD hits</div>
                <div className="stat__value">{formatInteger(detail.hit_counts.amr)}</div>
              </div>
            </div>

            <details>
              <summary className="small">File and provenance</summary>
              <dl className="kv" style={{ marginTop: 6 }}>
                <dt>File</dt>
                <dd>{detail.file_path}</dd>
                <dt>Registered</dt>
                <dd>{formatTimestamp(detail.created_at)}</dd>
                {detail.provenance !== null ? (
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
                <option value="diamond">diamond</option>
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
              disabled={submitting || polling.polling}
              onClick={() => {
                void runAnalysis();
              }}
            >
              {submitting || polling.polling ? 'Running…' : 'Analyse'}
            </button>
          </div>

          <p className="muted small" id="assembly-help">
            Assembly is optional for sequencing reads. Leave it off for reference genomes or already
            assembled sequences.
          </p>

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
              assemblyEnabled={params.assembler !== 'none'}
              onDismiss={() => {
                setJobId(null);
              }}
            />
          </div>
        </fieldset>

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
            {classification.loading && classification.data === null && tab !== 'hits' ? (
              <LoadingBlock label="classification" />
            ) : null}

            {tab === 'profile' && classification.data !== null ? (
              <div className="stack">
                <div
                  className={`risk-summary risk-summary--${classification.data.risk_level.toLowerCase()}`}
                >
                  <p className="risk-summary__title">
                    Risk {classification.data.risk_level} (score{' '}
                    {classification.data.risk_score_saturated ? '\u2265' : ''}
                    {formatNumber(classification.data.risk_score, 1)} / 100
                    {classification.data.risk_score_saturated
                      ? ', scale saturated \u2014 lower bound'
                      : ''}
                    )
                  </p>
                  {classification.data.risk_rationale.length > 0 ? (
                    <ul className="rationale">
                      {classification.data.risk_rationale.map((line) => {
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
                {classification.data.caveats.length > 0 ? (
                  <div className="notice notice--warning">
                    <p className="notice__title">Limits of this assessment</p>
                    <ul>
                      {classification.data.caveats.map((line) => (
                        <li key={line}>{line}</li>
                      ))}
                    </ul>
                  </div>
                ) : null}
                <p className="section-note">
                  {classification.data.abundance_interpretable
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
                  categories={classification.data.categories}
                  abundanceInterpretable={classification.data.abundance_interpretable}
                />
              </div>
            ) : null}

            {tab === 'genes' && classification.data !== null ? (
              <div className="stack">
                <h3 className="panel__title">
                  Antimicrobial resistance — CARD ({amrGenes.length})
                </h3>
                <GeneTable
                  genes={amrGenes}
                  abundanceInterpretable={classification.data.abundance_interpretable}
                  caption={
                    classification.data.abundance_interpretable
                      ? 'CARD resistance genes. ARO accession, drug classes and resistance mechanism come from the Antibiotic Resistance Ontology. Abundance in reads per kb per Gb.'
                      : 'CARD resistance genes detected in assembled sequence. ARO accession, drug classes and resistance mechanism come from the Antibiotic Resistance Ontology. Presence/absence only — abundance is not interpretable for an assembly.'
                  }
                />
                <h3 className="panel__title" style={{ marginTop: 10 }}>
                  Virulence — VFDB ({virulenceGenes.length})
                </h3>
                <GeneTable
                  genes={virulenceGenes}
                  abundanceInterpretable={classification.data.abundance_interpretable}
                  caption={
                    classification.data.abundance_interpretable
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
