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
import { MAX_COMPARE_SAMPLES } from '../types/api';
import { formatLog2Fc, formatNumber } from '../utils/format';
import { EmptyState } from './EmptyState';
import { ErrorNotice } from './ErrorNotice';
import { LoadingBlock } from './LoadingBlock';

export interface ComparePanelProps {
  /** 2 to MAX_COMPARE_SAMPLES ids for `GET /api/compare?sample_ids=1,2,3`. */
  readonly sampleIds: readonly number[];
  readonly onClear: () => void;
}

interface CompareRow {
  readonly category: string;
  /** reads/kb/Gb per sample — only plotted when the backend reports them comparable. */
  readonly values: readonly number[];
  /** Distinct genes detected per sample — plotted instead when abundance is not comparable. */
  readonly genes: readonly number[];
  readonly detected: readonly boolean[];
  /** Pairwise only: `null` for more than two samples or when either value is zero. */
  readonly log2fc: number | null;
  readonly presentIn: string;
}

/** Recharts reads plotted values from flat keys, one per sample: s0, s1, ... */
type PlotRow = { readonly category: string } & Record<string, number | string>;

/** Presence wording for a two-sample table when abundance cannot be compared. */
const PRESENCE_LABEL: Record<string, string> = {
  both: 'both',
  a_only: 'first only',
  b_only: 'second only',
};

// Violet and aqua first: validated dataviz slots, deliberately not the VFDB/CARD blue and
// orange, so one hue never means two things on the same page. The others extend the set
// for up to six samples, also avoiding blue and orange. Aqua and ochre are below 3:1 on
// white, which the per-category table below satisfies (relief rule).
const SERIES_FILLS = ['#6250d6', '#1baf7a', '#c2418f', '#a07800', '#8c564b', '#4b5563'];
const LEFT_FILL = SERIES_FILLS[0] ?? '#6250d6';
const RIGHT_FILL = SERIES_FILLS[1] ?? '#1baf7a';
// log2_fold_change is log2(first / second) (pathogenicity.py compare_many). A positive bar
// means the first sample is higher, so it takes the first sample's colour.
const UP_FILL = LEFT_FILL;
const DOWN_FILL = RIGHT_FILL;
const GRID = '#eceef2';
const AXIS = '#d1d5db';
const TICK = { fontSize: 12, fill: '#6b7280' };
const CATEGORY_TICK = { fontSize: 12, fill: '#374151' };
const AXIS_LABEL = { fontSize: 12, fill: '#4b5563' };
const CURSOR = { fill: 'rgba(17,24,39,0.04)' };

interface GroupedTooltipProps {
  readonly active?: boolean;
  readonly payload?: readonly { readonly payload?: { readonly category: string } }[];
  readonly rowsByCategory: ReadonlyMap<string, CompareRow>;
  readonly names: readonly string[];
  /** Mirrors `CompareResponse.abundance_comparable` — selects which measure is shown. */
  readonly comparable: boolean;
}

function GroupedTooltip({
  active,
  payload,
  rowsByCategory,
  names,
  comparable,
}: GroupedTooltipProps): ReactElement | null {
  if (active !== true || payload === undefined || payload.length === 0) {
    return null;
  }
  const category = payload[0]?.payload?.category;
  const row = category === undefined ? undefined : rowsByCategory.get(category);
  if (row === undefined) {
    return null;
  }
  // When abundance is not comparable the chart plots gene counts, so the tooltip must
  // report counts too — otherwise it would surface the very numbers the chart withholds.
  return (
    <div className="chart-tooltip">
      <div className="chart-tooltip__title">{row.category}</div>
      {names.map((name, index) => (
        <div className="chart-tooltip__row" key={name + String(index)}>
          {name}:{' '}
          {comparable ? formatNumber(row.values[index] ?? 0, 1) : String(row.genes[index] ?? 0)}
        </div>
      ))}
      {comparable && names.length === 2 ? (
        <div className="chart-tooltip__row">log2 FC: {formatLog2Fc(row.log2fc)}</div>
      ) : null}
      {!comparable ? (
        <div className="chart-tooltip__row">genes detected (abundance not comparable)</div>
      ) : null}
    </div>
  );
}

/** "A", "A and B", "A, B and C" */
function joinNames(names: readonly string[]): string {
  if (names.length <= 1) {
    return names[0] ?? '';
  }
  return `${names.slice(0, -1).join(', ')} and ${names[names.length - 1] ?? ''}`;
}

/**
 * `GET /api/compare?sample_ids=a,b[,c...]`.
 *
 * Grouped bars per category, one bar per sample: abundance (reads per kilobase per
 * gigabase, not TPM) when the backend reports the samples comparable, otherwise gene
 * counts. For exactly two comparable samples a diverging log2 fold-change panel follows;
 * it is `null` when either value is zero, and those categories are drawn as "n/a" in the
 * table rather than as 0. A fold change is pairwise, so it is not shown for more samples.
 */
export function ComparePanel({ sampleIds, onClear }: ComparePanelProps): ReactElement {
  const ids = useMemo(() => sampleIds.slice(0, MAX_COMPARE_SAMPLES), [sampleIds]);
  const key = ids.join(',');

  const loader = useMemo(() => {
    if (ids.length < 2) {
      return null;
    }
    const parsed = key.split(',').map(Number);
    return (signal: AbortSignal) => compareSamples(parsed, signal);
  }, [ids.length, key]);

  const comparison = useAsyncResource(loader);

  const names = useMemo(
    () => (comparison.data?.samples ?? []).map((entry) => entry.name),
    [comparison.data],
  );
  const count = names.length;
  const pairwise = count === 2;
  const leftName = names[0] ?? 'Sample A';
  const rightName = names[1] ?? 'Sample B';

  const rows = useMemo<CompareRow[]>(() => {
    const categories = comparison.data?.categories ?? [];
    return categories
      .map((entry) => ({
        category: entry.category,
        values: entry.values,
        genes: entry.gene_counts ?? [],
        detected:
          entry.detected_in ?? (entry.gene_counts ?? []).map((genes) => genes > 0),
        log2fc: entry.log2_fold_change,
        presentIn: entry.present_in,
      }))
      .sort((a, b) => Math.max(0, ...b.values) - Math.max(0, ...a.values));
  }, [comparison.data]);

  const rowsByCategory = useMemo(
    () => new Map(rows.map((row) => [row.category, row])),
    [rows],
  );

  const divergingRows = useMemo(
    () =>
      pairwise
        ? rows.filter((row): row is CompareRow & { log2fc: number } => row.log2fc !== null)
        : [],
    [rows, pairwise],
  );

  // The backend decides whether these values may be compared quantitatively: `values`
  // are reads/kb/Gb, which for an assembled sample is a function of reference gene
  // length rather than of the sample (F25). Default to `false` when the field is
  // absent so an older backend degrades to the cautious presentation rather than the
  // confident one.
  const abundanceComparable = comparison.data?.abundance_comparable ?? false;
  const comparabilityCaveat = comparison.data?.caveat ?? null;
  const notReads = (comparison.data?.samples ?? [])
    .filter((entry) => entry.input_kind !== 'reads')
    .map((entry) => entry.name);

  // Plot gene counts when abundance is not comparable. Rows are re-sorted by whatever is
  // actually plotted, so bar order matches bar length rather than a hidden measure.
  const measureLabel = abundanceComparable
    ? 'reads / kb of gene / Gb sequenced'
    : 'distinct genes detected';
  const plotRows = useMemo<PlotRow[]>(() => {
    const ordered = abundanceComparable
      ? rows
      : [...rows].sort((a, b) => Math.max(0, ...b.genes) - Math.max(0, ...a.genes));
    return ordered.map((row) => {
      const plotted: PlotRow = { category: row.category };
      const measure = abundanceComparable ? row.values : row.genes;
      measure.forEach((value, index) => {
        plotted[`s${String(index)}`] = value;
      });
      return plotted;
    });
  }, [rows, abundanceComparable]);
  const orderedRows = plotRows
    .map((plotted) => rowsByCategory.get(plotted.category))
    .filter((row): row is CompareRow => row !== undefined);

  const caption = abundanceComparable
    ? pairwise
      ? 'Per-category abundance (reads per kb per Gb) and fold change.'
      : 'Per-category abundance (reads per kb per Gb). Fold change is shown only for two samples.'
    : notReads.length > 0
      ? `Gene counts per category. Abundance is not compared because ${joinNames(notReads)} ${
          notReads.length === 1 ? 'is' : 'are'
        } assembled sequence, not reads.`
      : 'Gene counts per category. Abundance is not compared because not all samples are reads.';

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
        {ids.length < 2 ? (
          <EmptyState
            message={`Select 2 to ${String(MAX_COMPARE_SAMPLES)} samples to compare.`}
            hint={`Tick the samples in the list on the left. Currently selected: ${String(ids.length)}.`}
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
          <LoadingBlock label="comparison" prominent />
        ) : null}

        {comparison.data !== null && rows.length === 0 ? (
          <EmptyState message="The selected samples share no functional categories to compare." />
        ) : null}

        {comparison.data !== null && rows.length > 0 ? (
          <>
            {abundanceComparable ? (
              <p className="section-note">
                Abundance per functional category in each sample, in reads per kilobase of
                reference gene per gigabase sequenced.
                {pairwise ? (
                  <>
                    {' '}Fold change is log2({leftName} / {rightName}), so a positive value means
                    higher in {leftName}; the API returns null where either value is zero, and
                    those categories are omitted from the fold-change panel.
                  </>
                ) : null}
              </p>
            ) : (
              <p className="section-note section-note--warning" role="note">
                {comparabilityCaveat ??
                  'At least one sample is not read-level input, so these values are not a ' +
                    'quantitative comparison.'}
                {pairwise ? ' The fold-change panel is withheld.' : null}
              </p>
            )}

            <div className="chart-frame">
              <ResponsiveContainer
                width="100%"
                height={Math.max(280, rows.length * (14 + count * 10) + 60)}
              >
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
                        rowsByCategory={rowsByCategory}
                        names={names}
                        comparable={abundanceComparable}
                      />
                    }
                  />
                  {names.map((name, index) => (
                    <Bar
                      key={name + String(index)}
                      dataKey={`s${String(index)}`}
                      fill={SERIES_FILLS[index % SERIES_FILLS.length]}
                      name={name}
                      isAnimationActive={false}
                      radius={[0, 3, 3, 0]}
                    />
                  ))}
                </BarChart>
              </ResponsiveContainer>
              <div className="chart-legend">
                {names.map((name, index) => (
                  <span key={name + String(index)}>
                    <span
                      className="chart-legend__swatch"
                      style={{ background: SERIES_FILLS[index % SERIES_FILLS.length] }}
                    />
                    {name}
                  </span>
                ))}
                <span className="chart-legend__measure">{measureLabel}</span>
              </div>
            </div>

            {abundanceComparable && pairwise && divergingRows.length > 0 ? (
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
                          rowsByCategory={rowsByCategory}
                          names={names}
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
                <caption>{caption}</caption>
                <thead>
                  <tr>
                    <th scope="col">Category</th>
                    {names.map((name, index) => (
                      <th scope="col" className="num" key={name + String(index)}>
                        {name}
                      </th>
                    ))}
                    <th scope="col" className="num">
                      {abundanceComparable && pairwise ? 'log2 FC' : 'Detected in'}
                    </th>
                  </tr>
                </thead>
                <tbody>
                  {orderedRows.map((row) => (
                    <tr key={row.category}>
                      <th scope="row">{row.category}</th>
                      {names.map((name, index) => (
                        <td className="num" key={name + String(index)}>
                          {abundanceComparable
                            ? formatNumber(row.values[index] ?? 0, 1)
                            : String(row.genes[index] ?? 0)}
                        </td>
                      ))}
                      <td className="num">
                        {abundanceComparable && pairwise
                          ? formatLog2Fc(row.log2fc)
                          : pairwise
                            ? PRESENCE_LABEL[row.presentIn] ?? '—'
                            : `${String(row.detected.filter(Boolean).length)} of ${String(count)}`}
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
