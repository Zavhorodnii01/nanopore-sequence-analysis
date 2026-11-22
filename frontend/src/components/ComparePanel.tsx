import { useMemo } from 'react';
import type { ReactElement } from 'react';
import {
  Bar,
  BarChart,
  CartesianGrid,
  Cell,
  ReferenceLine,
  ResponsiveContainer,
  Tooltip,
  XAxis,
  YAxis,
} from 'recharts';
import { compareSamples } from '../api/client';
import { useAsyncResource } from '../hooks/useAsyncResource';
import { formatLog2Fc, formatNumber } from '../utils/format';
import { EmptyState } from './EmptyState';
import { ErrorNotice } from './ErrorNotice';
import { LoadingBlock } from './LoadingBlock';

export interface ComparePanelProps {
  /** Exactly two sample ids are required by `GET /api/compare?sample_ids=1,2`. */
  readonly sampleIds: readonly number[];
  readonly onClear: () => void;
}

interface CompareRow {
  readonly category: string;
  /** reads/kb/Gb — only plotted when the backend reports the samples comparable. */
  readonly left: number;
  readonly right: number;
  /** Distinct genes detected — plotted instead when abundance is not comparable. */
  readonly leftGenes: number;
  readonly rightGenes: number;
  readonly log2fc: number | null;
  readonly presentIn: 'both' | 'a_only' | 'b_only';
}

/** Presence wording for the table when abundance cannot be compared. Filled at render
 *  time with the real sample names. */
const PRESENCE_LABEL: Record<string, string> = {
  both: 'both',
  a_only: 'first only',
  b_only: 'second only',
};

// Violet and aqua: validated dataviz slots, deliberately not the VFDB/CARD blue and orange,
// so one hue never means two things on the same page. Aqua is below 3:1 on white, which the
// per-category table below satisfies (relief rule).
const LEFT_FILL = '#6250d6';
const RIGHT_FILL = '#1baf7a';
// log2_fold_change is log2(first / second) (pathogenicity.py compare_samples). A positive bar
// means the first sample is higher, so it takes the first sample's colour.
const UP_FILL = LEFT_FILL;
const DOWN_FILL = RIGHT_FILL;
const GRID = '#eceef2';
const AXIS = '#d1d5db';
const TICK = { fontSize: 11.5, fill: '#6b7280' };
const CATEGORY_TICK = { fontSize: 12, fill: '#374151' };
const AXIS_LABEL = { fontSize: 12, fill: '#4b5563' };
const CURSOR = { fill: 'rgba(17,24,39,0.04)' };

interface GroupedTooltipProps {
  readonly active?: boolean;
  readonly payload?: readonly { readonly payload?: CompareRow }[];
  readonly leftName: string;
  readonly rightName: string;
  /** Mirrors `CompareResponse.abundance_comparable` — selects which measure is shown. */
  readonly comparable: boolean;
}

function GroupedTooltip({
  active,
  payload,
  leftName,
  rightName,
  comparable,
}: GroupedTooltipProps): ReactElement | null {
  if (active !== true || payload === undefined || payload.length === 0) {
    return null;
  }
  const row = payload[0]?.payload;
  if (row === undefined) {
    return null;
  }
  // When abundance is not comparable the chart plots gene counts, so the tooltip must
  // report counts too — otherwise it would surface the very numbers the chart withholds.
  return (
    <div className="chart-tooltip">
      <div className="chart-tooltip__title">{row.category}</div>
      <div className="chart-tooltip__row">
        {leftName}: {comparable ? formatNumber(row.left, 1) : row.leftGenes}
      </div>
      <div className="chart-tooltip__row">
        {rightName}: {comparable ? formatNumber(row.right, 1) : row.rightGenes}
      </div>
      {comparable ? (
        <div className="chart-tooltip__row">log2 FC: {formatLog2Fc(row.log2fc)}</div>
      ) : (
        <div className="chart-tooltip__row">genes detected (abundance not comparable)</div>
      )}
    </div>
  );
}

/**
 * `GET /api/compare?sample_ids=a,b`.
 *
 * Left: grouped bars of abundance per category for both samples. Right: the
 * diverging log2 fold change the API returns; it is `null` when either value is
 * zero, and those categories are drawn as "n/a" in the table rather than as 0.
 * Units throughout are reads per kilobase per gigabase, not TPM.
 */
export function ComparePanel({ sampleIds, onClear }: ComparePanelProps): ReactElement {
  const ids = useMemo(() => sampleIds.slice(0, 2), [sampleIds]);
  const key = ids.join(',');

  const loader = useMemo(() => {
    if (ids.length !== 2) {
      return null;
    }
    const parsed = key.split(',').map(Number);
    return (signal: AbortSignal) => compareSamples(parsed, signal);
  }, [ids.length, key]);

  const comparison = useAsyncResource(loader);

  const leftName = comparison.data?.samples[0]?.name ?? 'Sample A';
  const rightName = comparison.data?.samples[1]?.name ?? 'Sample B';

  const rows = useMemo<CompareRow[]>(() => {
    const categories = comparison.data?.categories ?? [];
    return categories
      .map((entry) => ({
        category: entry.category,
        left: entry.values[0] ?? 0,
        right: entry.values[1] ?? 0,
        leftGenes: entry.gene_counts?.[0] ?? 0,
        rightGenes: entry.gene_counts?.[1] ?? 0,
        log2fc: entry.log2_fold_change,
        presentIn: entry.present_in,
      }))
      .sort((a, b) => Math.max(b.left, b.right) - Math.max(a.left, a.right));
  }, [comparison.data]);

  const divergingRows = useMemo(
    () => rows.filter((row): row is CompareRow & { log2fc: number } => row.log2fc !== null),
    [rows],
  );

  // The backend decides whether these values may be compared quantitatively: `values`
  // are reads/kb/Gb, which for an assembled sample is a function of reference gene
  // length rather than of the sample (F25). Default to `false` when the field is
  // absent so an older backend degrades to the cautious presentation rather than the
  // confident one.
  const abundanceComparable = comparison.data?.abundance_comparable ?? false;
  const comparabilityCaveat = comparison.data?.caveat ?? null;

  // Plot gene counts when abundance is not comparable. Rows are re-sorted by whatever is
  // actually plotted, so bar order matches bar length rather than a hidden measure.
  const leftKey = abundanceComparable ? 'left' : 'leftGenes';
  const rightKey = abundanceComparable ? 'right' : 'rightGenes';
  const measureLabel = abundanceComparable
    ? 'reads / kb of gene / Gb sequenced'
    : 'distinct genes detected';
  const plotRows = useMemo(() => {
    if (abundanceComparable) {
      return rows;
    }
    return [...rows].sort(
      (a, b) => Math.max(b.leftGenes, b.rightGenes) - Math.max(a.leftGenes, a.rightGenes),
    );
  }, [rows, abundanceComparable]);

  return (
    <section className="panel" aria-labelledby="compare-title">
      <div className="panel__header">
        <h2 className="panel__title" id="compare-title">
          Compare samples
        </h2>
        <div className="panel__actions">
          <span className="muted small mono">
            {ids.length > 0 ? `ids ${ids.join(', ')}` : 'none selected'}
          </span>
          <button
            type="button"
            className="btn btn--small"
            onClick={onClear}
            disabled={ids.length === 0}
          >
            Clear
          </button>
        </div>
      </div>

      <div className="panel__body stack">
        {ids.length !== 2 ? (
          <EmptyState
            message="Select exactly two samples to compare."
            hint={`Use the checkboxes in the sample list. Currently selected: ${String(ids.length)}.`}
          />
        ) : null}

        {comparison.error !== null ? (
          <ErrorNotice
            title="Could not load the comparison"
            message={comparison.error}
            onRetry={comparison.reload}
          />
        ) : null}

        {comparison.loading && comparison.data === null ? (
          <LoadingBlock label="comparison" />
        ) : null}

        {comparison.data !== null && rows.length === 0 ? (
          <EmptyState message="The two samples share no functional categories to compare." />
        ) : null}

        {comparison.data !== null && rows.length > 0 ? (
          <>
            {abundanceComparable ? (
              <p className="section-note">
                Abundance per functional category in both samples, in reads per kilobase of
                reference gene per gigabase sequenced. Fold change is log2({leftName} /{' '}
                {rightName}), so a positive value means higher in {leftName}; the API returns null where either value is zero, and those
                categories are omitted from the fold-change panel.
              </p>
            ) : (
              <p className="section-note section-note--warning" role="note">
                {comparabilityCaveat ??
                  'One or both samples are not read-level input, so these values are not a ' +
                    'quantitative comparison.'}{' '}
                Gene counts per category are shown instead of abundance, and the fold-change
                panel is withheld.
              </p>
            )}

            <div className="chart-frame">
              <ResponsiveContainer width="100%" height={Math.max(280, rows.length * 34 + 60)}>
                <BarChart
                  data={plotRows}
                  layout="vertical"
                  margin={{ top: 4, right: 20, bottom: 26, left: 8 }}
                  barGap={2}
                >
                  <CartesianGrid stroke={GRID} horizontal={false} />
                  <XAxis
                    type="number"
                    tick={TICK}
                    stroke={AXIS}
                    label={{
                      value: abundanceComparable
                        ? 'Abundance (reads per kb per Gb)'
                        : 'Distinct genes detected',
                      position: 'insideBottom',
                      offset: -14,
                      style: AXIS_LABEL,
                    }}
                  />
                  <YAxis
                    type="category"
                    dataKey="category"
                    width={190}
                    interval={0}
                    tick={CATEGORY_TICK}
                    stroke={AXIS}
                  />
                  <Tooltip
                    cursor={CURSOR}
                    content={
                      <GroupedTooltip
                        leftName={leftName}
                        rightName={rightName}
                        comparable={abundanceComparable}
                      />
                    }
                  />
                  <Bar
                    dataKey={leftKey}
                    fill={LEFT_FILL}
                    name={leftName}
                    isAnimationActive={false}
                    radius={[0, 3, 3, 0]}
                  />
                  <Bar
                    dataKey={rightKey}
                    fill={RIGHT_FILL}
                    name={rightName}
                    isAnimationActive={false}
                    radius={[0, 3, 3, 0]}
                  />
                </BarChart>
              </ResponsiveContainer>
              <div className="chart-legend">
                <span>
                  <span className="chart-legend__swatch" style={{ background: LEFT_FILL }} />
                  {leftName}
                </span>
                <span>
                  <span className="chart-legend__swatch" style={{ background: RIGHT_FILL }} />
                  {rightName}
                </span>
                <span className="chart-legend__measure">{measureLabel}</span>
              </div>
            </div>

            {abundanceComparable && divergingRows.length > 0 ? (
              <div className="chart-frame">
                <h3 className="panel__title">Log2 fold change</h3>
                <ResponsiveContainer
                  width="100%"
                  height={Math.max(240, divergingRows.length * 26 + 60)}
                >
                  <BarChart
                    data={divergingRows}
                    layout="vertical"
                    margin={{ top: 4, right: 20, bottom: 26, left: 8 }}
                  >
                    <CartesianGrid stroke={GRID} horizontal={false} />
                    <XAxis
                      type="number"
                      tick={TICK}
                      stroke={AXIS}
                      label={{
                        value: `log2( ${leftName} / ${rightName} )`,
                        position: 'insideBottom',
                        offset: -14,
                        style: AXIS_LABEL,
                      }}
                    />
                    <YAxis
                      type="category"
                      dataKey="category"
                      width={190}
                      interval={0}
                      tick={CATEGORY_TICK}
                      stroke={AXIS}
                    />
                    <Tooltip
                      cursor={CURSOR}
                      content={
                        <GroupedTooltip
                          leftName={leftName}
                          rightName={rightName}
                          comparable
                        />
                      }
                    />
                    <ReferenceLine x={0} stroke="#9ca3af" />
                    <Bar dataKey="log2fc" isAnimationActive={false} name="log2 fold change">
                      {divergingRows.map((row) => (
                        <Cell
                          key={row.category}
                          fill={row.log2fc >= 0 ? UP_FILL : DOWN_FILL}
                        />
                      ))}
                    </Bar>
                  </BarChart>
                </ResponsiveContainer>
                <div className="chart-legend">
                  <span>
                    <span className="chart-legend__swatch" style={{ background: UP_FILL }} />
                    higher in {leftName}
                  </span>
                  <span>
                    <span className="chart-legend__swatch" style={{ background: DOWN_FILL }} />
                    higher in {rightName}
                  </span>
                </div>
              </div>
            ) : null}

            <div className="table-scroll">
              <table className="data">
                <caption>
                  {abundanceComparable
                    ? 'Per-category abundance (reads per kb per Gb) and fold change.'
                    : 'Per-category gene counts. Abundance and fold change are omitted ' +
                      'because the samples are not quantitatively comparable.'}
                </caption>
                <thead>
                  <tr>
                    <th scope="col">Category</th>
                    <th scope="col" className="num">
                      {leftName}
                    </th>
                    <th scope="col" className="num">
                      {rightName}
                    </th>
                    <th scope="col" className="num">
                      {abundanceComparable ? 'log2 FC' : 'Detected in'}
                    </th>
                  </tr>
                </thead>
                <tbody>
                  {plotRows.map((row) => (
                    <tr key={row.category}>
                      <th scope="row">{row.category}</th>
                      <td className="num">
                        {abundanceComparable ? formatNumber(row.left, 1) : row.leftGenes}
                      </td>
                      <td className="num">
                        {abundanceComparable ? formatNumber(row.right, 1) : row.rightGenes}
                      </td>
                      <td className="num">
                        {abundanceComparable
                          ? formatLog2Fc(row.log2fc)
                          : PRESENCE_LABEL[row.presentIn] ?? '—'}
                      </td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          </>
        ) : null}
      </div>
    </section>
  );
}
