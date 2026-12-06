import type { ReactElement } from 'react';
import type { AssemblyDecision, AssemblyPreview } from '../types/api';
import { formatBases, formatInteger, formatNumber } from '../utils/format';

export interface AssemblyDecisionViewProps {
  readonly decision: AssemblyDecision | AssemblyPreview;
  /** Heading; differs between the preview, the running job and the last stored run. */
  readonly title: string;
  readonly outcomeLabel?: string;
}

/** Explanation shown whenever the sample is declared mixed or unknown. */
export const MIXED_OR_UNKNOWN_EXPLANATION =
  'A mixed or unknown sample has no single genome size, so coverage cannot be estimated and ' +
  'the automatic rule does not assemble: the raw reads are searched. This is a conservative ' +
  'default, not evidence that assembly would fail or that the sample is mixed. To assemble a ' +
  'mixed sample anyway, choose Flye explicitly (it runs in metagenome mode).';

/** Shown with every automatic decision, in addition to the server's threshold basis. */
export const NOT_CLINICAL_NOTE =
  'This is a processing choice for a research pipeline. It is not clinically validated and ' +
  'says nothing about the organism or its pathogenicity.';

function assemblerLabel(decision: AssemblyDecision): string {
  if (decision.selected === 'none') {
    return 'No assembly (input searched directly)';
  }
  if (decision.selected === 'flye') {
    if (decision.flye_mode === null) return 'Flye';
    const details = [`${decision.flye_mode} mode`];
    if (decision.flye_read_type) details.push(`--${decision.flye_read_type}`);
    details.push(`--genome-size ${decision.flye_genome_size ?? '?'}`);
    if (decision.flye_min_overlap !== undefined) {
      details.push(decision.flye_min_overlap === null ? 'minimum overlap chosen by Flye'
        : `--min-overlap ${String(decision.flye_min_overlap)}`);
    }
    if (decision.flye_iterations !== undefined && decision.flye_iterations !== null) {
      details.push(`${String(decision.flye_iterations)} polishing round${decision.flye_iterations === 1 ? '' : 's'}`);
    }
    return `Flye (${details.join(', ')})`;
  }
  return 'Unicycler';
}

function isPreview(decision: AssemblyDecision | AssemblyPreview): decision is AssemblyPreview {
  return 'selected_tool_available' in decision;
}

/**
 * Which assembler runs (or ran) and why, with the numbers behind an automatic decision and
 * its limits. Used for the pre-run preview, the job progress and the sample page.
 */
export function AssemblyDecisionView({ decision, title, outcomeLabel = 'Searched' }: AssemblyDecisionViewProps): ReactElement {
  const automatic = decision.decided_by === 'automatic';
  const mixed = decision.sample_composition === 'mixed_or_unknown';
  const thresholds = decision.thresholds;
  const outcome = decision.outcome;

  return (
    <section className="assembly-decision" aria-label={title} data-testid="assembly-decision">
      <div className="assembly-decision__head">
        <span className="assembly-decision__title">{title}</span>
        <span
          className={
            'assembly-decision__tag' + (automatic ? ' assembly-decision__tag--provisional' : '')
          }
        >
          {automatic ? 'Automatic, provisional rule' : 'Chosen by user'}
        </span>
      </div>

      <dl className="kv">
        <dt>Assembler</dt>
        <dd>{assemblerLabel(decision)}</dd>
        {automatic ? (
          <>
            <dt>Sample type</dt>
            <dd>{mixed ? 'Mixed or unknown (declared)' : 'Single isolate (declared)'}</dd>
            <dt>Genome size</dt>
            <dd>
              {decision.genome_size_bp !== null
                ? `${formatBases(decision.genome_size_bp)} (entered by user)`
                : 'Unknown'}
            </dd>
            <dt>Bases used</dt>
            <dd>
              {decision.assembler_input_bases !== null
                ? `${formatBases(decision.assembler_input_bases)} in reads ≥ ${formatInteger(
                    decision.min_read_length,
                  )} bp`
                : 'Not computed'}
            </dd>
            <dt>Estimated coverage</dt>
            <dd>
              {decision.estimated_coverage !== null
                ? `≈ ${formatNumber(decision.estimated_coverage, 1)}x (estimate; depends on the genome size)`
                : 'Not estimable without a single genome size'}
            </dd>
            {thresholds !== null ? (
              <>
                <dt>Rule</dt>
                <dd>
                  {`below ${String(thresholds.min_assembly_coverage)}x: no assembly; ` +
                    `${String(thresholds.min_assembly_coverage)}x to below ${String(
                      thresholds.unicycler_min_coverage,
                    )}x: Flye; ` +
                    `${String(thresholds.unicycler_min_coverage)}x and above: Unicycler`}
                </dd>
              </>
            ) : null}
          </>
        ) : null}
        {!automatic && decision.selected !== 'none' ? (
          <>
            <dt>Read filter</dt>
            <dd>{`reads of at least ${formatInteger(decision.min_read_length)} bp were assembled`}</dd>
          </>
        ) : null}
        <dt>Reason</dt>
        <dd>{decision.reason}</dd>
        {outcome !== null ? (
          <>
            <dt>{outcomeLabel}</dt>
            <dd>
              {outcome.searched}
              {outcome.contigs !== null
                ? ` (${formatInteger(outcome.contigs)} contigs, N50 ${formatInteger(outcome.n50)})`
                : ''}
            </dd>
            {outcome.error !== null ? (
              <>
                <dt>Assembly error</dt>
                <dd>{outcome.error}</dd>
              </>
            ) : null}
          </>
        ) : null}
      </dl>

      {isPreview(decision) && decision.selected_tool_available === false ? (
        <div className="notice notice--error" role="alert">
          <p className="notice__body">
            {`${assemblerLabel(decision)} is not installed on the server, so this automatic ` +
              'choice cannot run. Choose another option.'}
          </p>
        </div>
      ) : null}

      {automatic && mixed ? <p className="small">{MIXED_OR_UNKNOWN_EXPLANATION}</p> : null}

      {decision.notes && decision.notes.length > 0 ? (
        <div className="notice notice--warning">
          {decision.notes.map((note) => <p key={note} className="notice__body">{note}</p>)}
        </div>
      ) : null}

      {decision.provisional ? (
        <div className="notice notice--warning">
          <p className="notice__title">Provisional thresholds</p>
          <p className="notice__body">{decision.threshold_basis}</p>
          <p className="notice__body">{NOT_CLINICAL_NOTE}</p>
        </div>
      ) : null}
    </section>
  );
}
