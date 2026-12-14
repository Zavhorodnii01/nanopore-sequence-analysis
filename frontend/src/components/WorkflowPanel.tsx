import { useEffect, useMemo, useState } from 'react';
import type { ReactElement } from 'react';
import { createWorkflow, getWorkflow, getWorkflowAssemblyDecision, runWorkflow, startWorkflowStage } from '../api/client';
import { SaveReportButton } from './SaveReportButton';
import type { WorkflowState } from '../api/client';
import { describeError } from '../api/errors';
import type { Assembler, SampleComposition } from '../types/api';
import { AssemblyDecisionView } from './AssemblyDecisionView';
import { AssemblySettings } from './AssemblySettings';
import { DEFAULT_ASSEMBLY_SETTINGS, assemblySettingsBody, genomeSizeError } from '../utils/assemblySettings';
import { ErrorNotice } from './ErrorNotice';
import { LoadingBlock } from './LoadingBlock';
import { formatBases, formatInteger, formatNumber } from '../utils/format';
import type { LengthBreakdownRow } from '../api/client';
import { useAsyncResource } from '../hooks/useAsyncResource';
import { useDebouncedValue } from '../hooks/useDebouncedValue';

interface Props {
  readonly sampleId: number;
  readonly onResult: (sampleId: number) => void;
  /**
   * Result samples already hold a finished run, so their (empty) step forms are collapsed
   * instead of showing "Not yet calculated" and "Run statistics first". The user can open them.
   */
  readonly collapsedByDefault?: boolean;
  /**
   * The sample already has results (a score and a profile). The steps then start a
   * separate new analysis of the same file, and the wording must not suggest that the
   * sample itself is uncalculated.
   */
  readonly hasResults?: boolean;
}

type Action = 'statistics' | 'assembly' | 'alignment' | 'all';

/** Ordered, run-specific analysis. The server owns continuous execution. */
export function WorkflowPanel({ sampleId, onResult, collapsedByDefault = false, hasResults = false }: Props): ReactElement {
  const storageKey = `nanopore-workflow-${String(sampleId)}`;
  const [workflow, setWorkflow] = useState<WorkflowState | null>(null);
  const [workflowId, setWorkflowId] = useState<string | null>(() => sessionStorage.getItem(storageKey));
  const [pollVersion, setPollVersion] = useState(0);
  const [busy, setBusy] = useState(false);
  // The action whose request is in flight, so its step can show a progress bar before
  // the server reports the running stage.
  const [pending, setPending] = useState<Action | null>(null);
  const [error, setError] = useState<string | null>(null);
  // The button pressed last: its problem is shown next to it, not at the end of the long form.
  const [lastAction, setLastAction] = useState<Action | null>(null);
  const [assembler, setAssembler] = useState<Assembler>('none');
  const [composition, setComposition] = useState<SampleComposition | ''>('');
  const [genomeMb, setGenomeMb] = useState('');
  const [asmSettings, setAsmSettings] = useState(DEFAULT_ASSEMBLY_SETTINGS);
  const [virulence, setVirulence] = useState(true);
  const [amr, setAmr] = useState(true);
  const [aligner, setAligner] = useState<'auto' | 'blastn'>('auto');
  const [identity, setIdentity] = useState(70);
  const [coverage, setCoverage] = useState(60);
  const [resultName, setResultName] = useState('');
  const [open, setOpen] = useState(!collapsedByDefault);

  // The sample's metadata may arrive after the panel mounted, so follow the prop when it changes.
  useEffect(() => { setOpen(!collapsedByDefault); }, [collapsedByDefault]);

  // Selecting another sample resets the view; completed workflow IDs can be recovered
  // for the current browser session while the server still has them.
  useEffect(() => {
    setWorkflow(null);
    setWorkflowId(sessionStorage.getItem(storageKey));
    setError(null);
    setLastAction(null);
  }, [storageKey]);

  useEffect(() => {
    if (workflowId === null) return;
    const controller = new AbortController();
    let timer: ReturnType<typeof setTimeout> | undefined;
    const poll = async (): Promise<void> => {
      try {
        const next = await getWorkflow(workflowId, controller.signal);
        if (controller.signal.aborted) return;
        setWorkflow(next);
        if (next.status === 'running') timer = setTimeout(() => { void poll(); }, 1200);
      } catch (cause: unknown) {
        if (controller.signal.aborted) return;
        setError(`Cannot retrieve this workflow: ${describeError(cause)}. Start a new workflow if the server restarted.`);
      }
    };
    void poll();
    return () => { controller.abort(); if (timer !== undefined) clearTimeout(timer); };
  }, [workflowId, pollVersion]);

  const size = Number(genomeMb);
  const autoError = assembler !== 'auto' ? null : composition === ''
    ? 'Choose a sample type for automatic selection.'
    : composition === 'single_isolate' && (genomeMb.trim() === '' || !Number.isFinite(size) || size < 0.1 || size > 20)
      ? 'Enter an expected genome size between 0.1 and 20 Mb.' : null;
  const previewEligible = !!workflow?.statistics && workflow.assembly === null && workflow.status === 'idle';
  const previewInput = useDebouncedValue(
    assembler === 'auto' && autoError === null && composition !== '' && previewEligible
      ? `${composition}|${composition === 'single_isolate' ? String(Math.round(size * 1_000_000)) : ''}` : null,
    400,
  );
  const [previewComposition, previewSize] = previewInput?.split('|') ?? [];
  const previewLoader = useMemo(() => {
    if (!previewEligible || !workflowId || (previewComposition !== 'single_isolate' && previewComposition !== 'mixed_or_unknown')) return null;
    const key = `${workflowId}|${previewComposition}|${previewSize ?? ''}`;
    return async (signal: AbortSignal) => ({ key, decision: await getWorkflowAssemblyDecision(workflowId, previewComposition,
      previewSize ? Number(previewSize) : null, signal) });
  }, [workflowId, previewComposition, previewSize, previewEligible]);
  const preview = useAsyncResource(previewLoader);
  const previewCurrent = preview.data !== null && !preview.loading && previewComposition === composition &&
    preview.data.key === `${workflowId}|${previewComposition}|${previewSize ?? ''}` &&
    (composition === 'mixed_or_unknown' || Number(previewSize) === Math.round(size * 1_000_000));
  const previewBlocked = assembler === 'auto' && previewEligible &&
    (!previewCurrent || preview.error !== null || preview.data?.decision.selected_tool_available === false);
  const settingsError = assembler === 'flye' ? genomeSizeError(asmSettings.genomeMb) : null;
  const assemblyBody = {
    assembler,
    ...(assembler === 'auto' && composition !== '' ? { sample_composition: composition } : {}),
    ...(assembler === 'auto' && composition === 'single_isolate' && autoError === null
      ? { genome_size_bp: Math.round(size * 1_000_000) } : {}),
    ...assemblySettingsBody(assembler, asmSettings),
  };
  const alignmentBody = { run_virulence: virulence, run_amr: amr, min_identity: identity, min_coverage: coverage };
  const alignmentError = !virulence && !amr ? 'Select at least one reference database.' :
    !Number.isFinite(identity) || identity < 0 || identity > 100 || !Number.isFinite(coverage) || coverage < 0 || coverage > 100
      ? 'Identity and coverage must be between 0 and 100%.' : null;
  const running = busy || workflow?.status === 'running';
  const stageRunning = (stage: 'statistics' | 'assembly' | 'alignment'): boolean =>
    (workflow?.status === 'running' && workflow.stage === stage) ||
    (busy && (pending === stage || (pending === 'all' && stage === 'statistics')));

  const launch = async (action: Action): Promise<void> => {
    setError(null);
    setLastAction(action);
    setBusy(true);
    setPending(action);
    try {
      let current = workflow;
      if (action === 'statistics' || action === 'all') {
        current = await createWorkflow(sampleId, resultName.trim() === '' ? undefined : resultName.trim());
        sessionStorage.setItem(storageKey, current.workflow_id);
        setWorkflowId(current.workflow_id);
      }
      if (current === null) throw new Error('Start with read statistics.');
      const next = action === 'all'
        ? await runWorkflow(current.workflow_id, { ...assemblyBody, ...alignmentBody })
        : await startWorkflowStage(current.workflow_id, action,
            action === 'assembly' ? assemblyBody : action === 'alignment' ? alignmentBody : {});
      setWorkflow(next);
      // Trigger a fresh poll even when reusing the same workflow ID.
      setPollVersion((version) => version + 1);
    } catch (cause: unknown) {
      setError(describeError(cause));
    } finally {
      setBusy(false);
      setPending(null);
    }
  };

  const problems = <>
    {workflow?.status === 'failed' ? <ErrorNotice title="Workflow stopped" message={workflow.error ?? 'The step failed.'} /> : null}
    {error ? <ErrorNotice title="Could not run workflow" message={error} /> : null}
  </>;

  return <section className="workflow" aria-labelledby="workflow-title">
    <details open={open} onToggle={(event) => { setOpen(event.currentTarget.open); }}>
    <summary className="workflow__summary"><h3 id="workflow-title">{hasResults ? 'Run a new analysis of this file' : 'Analysis steps'}</h3></summary>
    <div className="workflow__body">
    {hasResults ? <p className="muted small">This sample already has results, shown on this page. The steps below analyse the same file again and save the outcome as a new result sample; the results shown here do not change.</p> : null}
    <p className="muted small">Run each step and review its result, or configure the steps and run them in order. Each workflow has its own results.</p>
    <p className="muted small">The workflow is kept while this server is running. Restarting the server removes its step state.</p>
    <div className="workflow__step">
      <h4>1. Read statistics</h4>
      <p className="muted small">Count reads and bases, and measure lengths, N50 and GC content. This does not identify the organism.</p>
      <button type="button" className="btn" disabled={running} onClick={() => { void launch('statistics'); }}>Run read statistics</button>
      {lastAction === 'statistics' ? problems : null}
      {stageRunning('statistics') ? <LoadingBlock label="read statistics" text="Calculating read statistics…" prominent /> : null}
      {workflow?.statistics ? <div className="workflow__result" role="status">
        <strong>Statistics for this workflow</strong><br />
        {formatInteger(workflow.statistics.total_records)} sequences · {formatBases(workflow.statistics.total_bases)} · mean length {formatNumber(workflow.statistics.mean_length, 0)} bp · N50 {formatInteger(workflow.statistics.n50)} bp · GC {formatNumber(workflow.statistics.mean_gc_content, 1)}%
        {workflow.statistics.median_length !== undefined ? <><br />Median length {formatInteger(workflow.statistics.median_length)} bp · shortest {formatInteger(workflow.statistics.min_length)} bp · longest {formatInteger(workflow.statistics.max_length)} bp</> : null}
        {workflow.statistics.expected_error_rate !== undefined ? <ReadAccuracy errorRate={workflow.statistics.expected_error_rate} format={workflow.statistics.detected_format} /> : null}
        {workflow.statistics.length_breakdown ? <LengthTable rows={workflow.statistics.length_breakdown} totalReads={workflow.statistics.total_records} totalBases={workflow.statistics.total_bases} /> : null}
      </div> : stageRunning('statistics') ? null : <p className="muted small">{hasResults ? 'Not run in this new analysis. The saved statistics of this sample are shown at the top of the page.' : 'Not run yet.'}</p>}
    </div>
    <div className="workflow__step">
      <h4>2. Assembly</h4>
      <p className="muted small">Optionally combine overlapping reads into contigs before searching. Already assembled references can be searched directly.</p>
      <label className="field"><span>Assembly method for step 2</span>
        <select value={assembler} onChange={(event) => setAssembler(event.target.value as Assembler)} disabled={running}>
          <option value="none">No assembly — search input sequences</option>
          <option value="flye">Flye — assemble long reads (adjustable settings)</option>
          <option value="unicycler">Unicycler — assemble long reads (adjustable read filter)</option>
          <option value="auto">Automatic recommendation — provisional</option>
        </select>
      </label>
      {assembler === 'none' ? <p className="muted small">Search the uploaded sequences directly, without building contigs. Choose Flye or Unicycler to see the assembly settings (read filter, read type, sample type, overlap, polishing).</p> : null}
      {assembler === 'flye' ? <p className="muted small">Flye builds contigs from overlapping long reads. It handles single isolates and mixed samples.</p> : null}
      {assembler === 'unicycler' ? <p className="muted small">Unicycler builds contigs from the supplied long reads. Assembly can lose genes when coverage is low.</p> : null}
      {assembler === 'flye' || assembler === 'unicycler' ? <AssemblySettings assembler={assembler} value={asmSettings}
        onChange={setAsmSettings} disabled={running} breakdown={workflow?.statistics?.length_breakdown}
        totalReads={workflow?.statistics?.total_records} totalBases={workflow?.statistics?.total_bases}
        expectedErrorRate={workflow?.statistics?.expected_error_rate} /> : null}
      {settingsError ? <p role="status" className="small">{settingsError}</p> : null}
      {assembler === 'auto' ? <div className="stack">
        <p className="muted small">The rule uses filtered read bases and your expected genome size. Below 8× it searches reads; 8–25× selects Flye; 25× or more selects Unicycler. These provisional cutoffs come from limited evidence and are not clinical validation.</p>
        <label className="field"><span>Sample type for automatic selection</span>
          <select value={composition} onChange={(event) => setComposition(event.target.value as SampleComposition | '')} disabled={running}>
            <option value="">Choose sample type…</option><option value="single_isolate">Single isolate</option><option value="mixed_or_unknown">Mixed or unknown</option>
          </select>
        </label>
        <p className="muted small">A single isolate means one organism grown separately. Mixed means reads may come from several organisms; choose unknown if you are unsure. This is your description, not a test performed by the pipeline.</p>
        {composition === 'single_isolate' ? <><label className="field"><span>Expected genome size for step 2 (Mb)</span><input type="number" min="0.1" max="20" step="0.1" placeholder="e.g. 2.9" value={genomeMb} onChange={(event) => setGenomeMb(event.target.value)} disabled={running} /></label><p className="muted small">Use an approximate reference size for the organism, such as about 2.9 Mb for the supplied MRSA test reads. An incorrect size changes the coverage estimate and recommendation.</p></> : null}
        {composition === 'mixed_or_unknown' ? <p className="muted small">Without a single genome size, automatic selection searches input sequences directly. You can still choose an assembler manually.</p> : null}
        {autoError ? <p role="status" className="small">{autoError}</p> : null}
        {previewEligible && preview.loading ? <p role="status">Calculating the recommendation from these statistics…</p> : null}
        {previewEligible && preview.error ? <ErrorNotice title="Could not preview the recommendation" message={preview.error} onRetry={preview.reload} /> : null}
        {previewEligible && previewCurrent && preview.data ? <AssemblyDecisionView decision={preview.data.decision} title="Automatic recommendation for this workflow" /> : null}
        {previewEligible && previewCurrent && preview.data?.decision.selected_tool_available === false ? <p role="alert">The recommended assembler is not available. Choose an installed method or no assembly.</p> : null}
      </div> : null}
      <button type="button" className="btn" disabled={running || !workflow?.statistics || !!workflow.assembly || !!autoError || !!settingsError || previewBlocked || workflow.status === 'failed'} onClick={() => { void launch('assembly'); }}>Run assembly step</button>
      {lastAction === 'assembly' ? problems : null}
      {stageRunning('assembly') ? <LoadingBlock label="assembly" text="Running the assembly step…" prominent /> : null}
      {!workflow?.statistics ? <p className="muted small">Run statistics first.</p> : null}
      {workflow?.assembly ? <AssemblyDecisionView decision={workflow.assembly} title="Assembly decision and outcome" outcomeLabel="Alignment input" /> : null}
    </div>
    <div className="workflow__step">
      <h4>3. Alignment</h4>
      <p className="muted small">BLASTN compares DNA sequences with DNA references. Automatic alignment uses BLASTN, the currently supported method. FASTA and FASTQ are file formats; neither determines the aligner. DIAMOND searches protein references and is not available in this website workflow.</p>
      <label className="field"><span>Alignment method for step 3</span>
        <select value={aligner} disabled={running} onChange={(event) => setAligner(event.target.value as 'auto' | 'blastn')}>
          <option value="auto">Automatic — use BLASTN</option>
          <option value="blastn">BLASTN — compare DNA sequences</option>
        </select>
      </label>
      <div className="row"><label className="checkbox"><input type="checkbox" checked={virulence} disabled={running} onChange={(event) => setVirulence(event.target.checked)} /> VFDB — virulence factors</label>
      <label className="checkbox"><input type="checkbox" checked={amr} disabled={running} onChange={(event) => setAmr(event.target.checked)} /> CARD — resistance genes</label></div>
      <div className="row"><label className="field"><span>Minimum identity (%)</span><input type="number" min="0" max="100" value={identity} disabled={running} onChange={(event) => setIdentity(Number(event.target.value))} /></label>
      <label className="field"><span>Minimum gene coverage (%)</span><input type="number" min="0" max="100" value={coverage} disabled={running} onChange={(event) => setCoverage(Number(event.target.value))} /></label></div>
      {alignmentError ? <p role="status" className="small">{alignmentError}</p> : null}
      <button type="button" className="btn" disabled={running || !workflow?.assembly || !!workflow.alignment || !!alignmentError || workflow.status === 'failed'} onClick={() => { void launch('alignment'); }}>Run BLASTN alignment</button>
      {lastAction === 'alignment' ? problems : null}
      {stageRunning('alignment') ? <LoadingBlock label="alignment" text="Running the BLASTN alignment…" prominent /> : null}
      {!workflow?.assembly ? <p className="muted small">Complete the assembly step first, including choosing no assembly.</p> : null}
      {workflow?.alignment ? <div className="workflow__result"><strong>Alignment completed</strong><br />Searched: {workflow.alignment.searched}. VFDB hits: {workflow.alignment.virulence_hits ?? 'Not searched'}; CARD hits: {workflow.alignment.amr_hits ?? 'Not searched'}.
        {workflow.alignment.notice ? <p>{workflow.alignment.notice}</p> : null}
        {workflow.alignment.virulence_hits === null || workflow.alignment.amr_hits === null ? <p>Partial search: a combined classification and report are not available.</p> : null}
        <div className="row">{workflow.alignment.virulence_hits !== null && workflow.alignment.amr_hits !== null ? <button type="button" className="btn btn--small" onClick={() => onResult(workflow.alignment!.result_sample_id)}>Open result sample</button> : null}
        {workflow.alignment.virulence_hits !== null && workflow.alignment.amr_hits !== null ? <SaveReportButton sampleId={workflow.alignment.result_sample_id} /> : null}</div></div> : null}
    </div>
    <div className="workflow__actions">
      <label className="field"><span>Name of the result sample (optional)</span>
        <input type="text" maxLength={100} placeholder="e.g. T4 — MRSA252" value={resultName} disabled={running} onChange={(event) => setResultName(event.target.value)} /></label>
      <button type="button" className="btn btn--primary" disabled={running || !!autoError || !!settingsError || !!alignmentError} onClick={() => { void launch('all'); }}>Run all three steps</button>
      <span className="muted small">Starts a new workflow: statistics → assembly choice → BLASTN and report.</span></div>
    {workflow?.status === 'running' || busy ? <p role="status">Running {workflow?.stage ?? 'workflow'}… The next step waits for this one to finish.</p> : null}
    {lastAction === null || lastAction === 'all' ? problems : null}
    </div>
    </details>
  </section>;
}

/** The basecaller's own accuracy estimate, available only for FASTQ input. */
function ReadAccuracy({ errorRate, format }: { readonly errorRate: number | null; readonly format: string }): ReactElement {
  if (errorRate === null) {
    return <><br /><span className="muted">{`Read accuracy: not available. ${format.toUpperCase()} input carries no quality scores, so only a comparison with a reference genome could measure it.`}</span></>;
  }
  return <><br />{`Predicted read accuracy ${formatNumber(100 * (1 - errorRate), 1)}% (about ${formatNumber(100 * errorRate, 1)} errors per 100 bases), the basecaller's own estimate from the quality scores, not a measurement against a reference.`}</>;
}

/** How many reads and bases each offered minimum read length would keep for assembly. */
function LengthTable({ rows, totalReads, totalBases }: { readonly rows: readonly LengthBreakdownRow[];
  readonly totalReads: number; readonly totalBases: number }): ReactElement {
  return <table className="length-table small">
    <caption className="muted">Reads that each assembly read filter would keep</caption>
    <thead><tr><th scope="col">Reads at least</th><th scope="col">Reads kept</th><th scope="col">Bases kept</th></tr></thead>
    <tbody>{rows.map((row) => <tr key={row.min_length}>
      <td>{`${formatInteger(row.min_length)} bp`}</td>
      <td>{`${formatInteger(row.reads)} (${formatNumber(totalReads ? 100 * row.reads / totalReads : 0, 1)}%)`}</td>
      <td>{`${formatBases(row.bases)} (${formatNumber(totalBases ? 100 * row.bases / totalBases : 0, 1)}%)`}</td>
    </tr>)}</tbody>
  </table>;
}
