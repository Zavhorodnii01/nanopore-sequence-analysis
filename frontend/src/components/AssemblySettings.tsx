import type { ReactElement } from 'react';
import type { LengthBreakdownRow } from '../api/client';
import type { FlyeMode, FlyeReadType } from '../types/api';
import { formatBases, formatInteger, formatNumber } from '../utils/format';
import { DEFAULT_ASSEMBLY_SETTINGS, DEFAULT_GENOME_BP, FLYE_MIN_OVERLAP_FLOOR, OVERLAP_CHOICES,
  READ_LENGTH_CHOICES, genomeSizeError, isDefaultSettings } from '../utils/assemblySettings';
import type { AssemblySettingsValue } from '../utils/assemblySettings';

interface Props {
  readonly assembler: 'flye' | 'unicycler';
  readonly value: AssemblySettingsValue;
  readonly onChange: (value: AssemblySettingsValue) => void;
  readonly disabled: boolean;
  /** From the read statistics of this workflow, when they have been calculated. */
  readonly breakdown?: readonly LengthBreakdownRow[];
  readonly totalReads?: number;
  readonly totalBases?: number;
  readonly expectedErrorRate?: number | null;
}

/** The "Assembly settings" box of step 2, shown for a manual Flye or Unicycler run. */
export function AssemblySettings({ assembler, value, onChange, disabled, breakdown, totalReads,
  totalBases, expectedErrorRate }: Props): ReactElement {
  const set = (patch: Partial<AssemblySettingsValue>): void => { onChange({ ...value, ...patch }); };
  const kept = breakdown?.find((row) => row.min_length === value.minReadLength);
  const genomeError = genomeSizeError(value.genomeMb);
  const genomeBp = value.genomeMb.trim() === '' || genomeError !== null
    ? DEFAULT_GENOME_BP : Number(value.genomeMb) * 1_000_000;
  const overlapFloor = value.minOverlap === 'auto' ? FLYE_MIN_OVERLAP_FLOOR : value.minOverlap;
  const flye = assembler === 'flye';

  return <details className="assembly-settings" open>
    <summary><strong>Assembly settings</strong> <span className="muted small">
      {isDefaultSettings(assembler, value) ? '(defaults: the configuration evaluated in the thesis)' : '(changed from the defaults)'}
    </span></summary>
    <div className="stack">
      <label className="field"><span>Minimum read length for assembly</span>
        <select value={value.minReadLength} disabled={disabled}
          onChange={(event) => set({ minReadLength: Number(event.target.value) })}>
          {READ_LENGTH_CHOICES.map((n) => <option key={n} value={n}>
            {`${formatInteger(n)} bp${n === DEFAULT_ASSEMBLY_SETTINGS.minReadLength ? ' (default)' : ''}`}</option>)}
        </select>
      </label>
      <p className="muted small">Shorter reads are left out of the assembly only. The original file keeps every read, and searching without assembly uses all of them.</p>
      {kept && totalReads && totalBases ? <p className="small" role="status">
        {`Keeps ${formatInteger(kept.reads)} of ${formatInteger(totalReads)} reads ` +
          `(${formatNumber(100 * kept.reads / totalReads, 1)}%) and ${formatBases(kept.bases)} of ` +
          `${formatBases(totalBases)} (${formatNumber(100 * kept.bases / totalBases, 1)}% of the bases).`}
      </p> : <p className="muted small">Run read statistics to see how many reads this keeps.</p>}

      {flye ? <>
        <label className="field"><span>Sample type for Flye</span>
          <select value={value.mode} disabled={disabled} onChange={(event) => set({ mode: event.target.value as FlyeMode })}>
            <option value="metagenome">Mixture or unknown: metagenome mode, --meta (default)</option>
            <option value="isolate">Single isolate: one organism</option>
          </select>
        </label>
        <p className="muted small">Normal mode assumes every part of one genome is covered about equally often. Metagenome mode allows uneven coverage, so it keeps organisms present at low depth (down to about 3x).</p>

        <label className="field"><span>Read type</span>
          <select value={value.readType} disabled={disabled} onChange={(event) => set({ readType: event.target.value as FlyeReadType })}>
            <option value="nano-raw">Nanopore, older basecalling: up to about 20% errors, --nano-raw (default)</option>
            <option value="nano-hq">Nanopore high accuracy (Guppy 5+ SUP or Q20): under about 5% errors, --nano-hq</option>
            <option value="nano-corr">Nanopore reads corrected by another tool: under about 3% errors, --nano-corr</option>
          </select>
        </label>
        {expectedErrorRate !== undefined && expectedErrorRate !== null
          ? <p className="small">{`The basecaller predicts about ${formatNumber(100 * expectedErrorRate, 1)}% errors for these reads (from the FASTQ quality scores, not measured against a reference).`}</p>
          : <p className="muted small">The read accuracy is unknown for FASTA input, which carries no quality scores. If unsure, keep the default.</p>}

        <label className="field"><span>Expected genome size (Mb, optional)</span>
          <input type="number" min="0.1" max="20" step="0.1" placeholder="5 (default)" value={value.genomeMb}
            disabled={disabled} onChange={(event) => set({ genomeMb: event.target.value })} />
        </label>
        {genomeError ? <p role="status" className="small">{genomeError}</p> : null}
        {kept ? <p className="small">{`Estimated coverage of the assembly input: about ${formatNumber(kept.bases / genomeBp, 1)}x` +
          `${value.genomeMb.trim() === '' ? ', assuming 5 Mb' : ''}. In the thesis evaluation, Flye still recovered most reference genes at about 8x, while Unicycler recovered almost none below 5x.`}</p> : null}

        <label className="field"><span>Minimum overlap between reads</span>
          <select value={String(value.minOverlap)} disabled={disabled}
            onChange={(event) => set({ minOverlap: event.target.value === 'auto' ? 'auto' : Number(event.target.value) })}>
            {OVERLAP_CHOICES.map((n) => <option key={n} value={n}>
              {n === 1000 ? '1,000 bp: the lowest Flye accepts (default)' : `${formatInteger(n)} bp`}</option>)}
            <option value="auto">Automatic: Flye chooses from the read lengths, never below 1,000 bp</option>
          </select>
        </label>
        {value.minReadLength < overlapFloor ? <p className="small" role="status">
          {`Reads shorter than ${formatInteger(overlapFloor)} bp cannot overlap other reads in Flye, so lowering the read filter below the minimum overlap adds little to the assembly.`}
        </p> : null}

        <label className="field"><span>Polishing rounds</span>
          <select value={value.iterations} disabled={disabled} onChange={(event) => set({ iterations: Number(event.target.value) })}>
            {[0, 1, 2, 3].map((n) => <option key={n} value={n}>{`${String(n)}${n === 1 ? ' (default)' : ''}`}</option>)}
          </select>
        </label>
        <p className="muted small">Each round compares the contigs with the reads again and corrects remaining errors. More rounds take longer.</p>
      </> : <p className="muted small">Unicycler is designed for a single bacterial isolate and has no setting for mixed samples, so Flye in metagenome mode suits a mixture better. Its --mode option only changes hybrid assembly with short reads, so it is not offered here.</p>}

      {!isDefaultSettings(assembler, value) ? <button type="button" className="btn btn--small" disabled={disabled}
        onClick={() => { onChange(DEFAULT_ASSEMBLY_SETTINGS); }}>Reset to defaults</button> : null}
    </div>
  </details>;
}
