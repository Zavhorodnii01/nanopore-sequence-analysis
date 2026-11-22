import type { ReactElement } from 'react';
import { useMemo } from 'react';
import {
  Bar,
  BarChart,
  CartesianGrid,
  Cell,
  ResponsiveContainer,
  Tooltip,
  XAxis,
  YAxis,
} from 'recharts';
import type { CategoryAbundance } from '../types/api';
import { formatInteger, formatNumber } from '../utils/format';
import { EmptyState } from './EmptyState';

export interface CategoryChartProps {
  readonly categories: readonly CategoryAbundance[];
  /** Chart height in pixels. */
  readonly height?: number;
  /**
   * `false` for assembled input (`abundance_interpretable` on the classification
   * response). The chart then plots gene counts instead of abundance, because a
   * contig aligns once per reference gene regardless of copy number, which makes
   * reads/kb/Gb a function of gene length rather than of abundance.
   */
  readonly abundanceInterpretable?: boolean;
}

interface ChartRow {
  readonly category: string;
  readonly source: string;
  readonly vfcId: string | null;
  readonly abundance: number;
  readonly geneCount: number;
  readonly readCount: number;
}

// Categorical slots 1 and 2 of the validated dataviz palette (CVD and contrast checked).
const SOURCE_FILL: Readonly<Record<string, string>> = {
  VFDB: '#2a78d6',
  CARD: '#eb6834',
};

interface TooltipPayloadEntry {
  readonly payload?: ChartRow;
}

interface CategoryTooltipProps {
  readonly active?: boolean;
  readonly payload?: readonly TooltipPayloadEntry[];
  /** Mirrors the chart's mode: abundance rows are omitted for assembled input. */
  readonly showAbundance?: boolean;
}

function CategoryTooltip({
  active,
  payload,
  showAbundance = true,
}: CategoryTooltipProps): ReactElement | null {
  if (active !== true || payload === undefined || payload.length === 0) {
    return null;
  }
  const row = payload[0]?.payload;
  if (row === undefined) {
    return null;
  }
  return (
    <div className="chart-tooltip">
      <div className="chart-tooltip__title">{row.category}</div>
      <div className="chart-tooltip__row">
        {row.source}
        {row.vfcId !== null ? ` · ${row.vfcId}` : ''}
      </div>
      {showAbundance ? (
        <>
          <div className="chart-tooltip__row">{formatNumber(row.abundance, 1)} reads/kb/Gb</div>
          <div className="chart-tooltip__row">
            {formatInteger(row.geneCount)} genes · {formatInteger(row.readCount)} reads
          </div>
        </>
      ) : (
        <div className="chart-tooltip__row">{formatInteger(row.geneCount)} distinct genes</div>
      )}
    </div>
  );
}

/**
 * Abundance per functional category.
 *
 * Virulence categories are VFDB's own 14 curated VFC categories (the VFC id is
 * shown in the tooltip); resistance categories come from the CARD Antibiotic
 * Resistance Ontology. The measure plotted is `reads_per_kb_per_gb` - reads per
 * kilobase of reference gene per gigabase sequenced. It is not TPM.
 *
 * For assembled input (`abundanceInterpretable={false}`) the chart plots the number
 * of distinct genes per category instead. Plotting reads/kb/Gb there would show a
 * quantity determined by reference gene length rather than by the sample.
 */
export function CategoryChart({
  categories,
  height = 320,
  abundanceInterpretable = true,
}: CategoryChartProps): ReactElement {
  const rows = useMemo<ChartRow[]>(
    () =>
      [...categories]
        .map((entry) => ({
          category: entry.category,
          source: entry.source,
          vfcId: entry.vfc_id,
          abundance: entry.reads_per_kb_per_gb,
          geneCount: entry.gene_count,
          readCount: entry.read_count,
        }))
        // Sort by whatever is actually plotted, so bar order matches bar length.
        .sort((a, b) =>
          abundanceInterpretable ? b.abundance - a.abundance : b.geneCount - a.geneCount,
        ),
    [categories, abundanceInterpretable],
  );
  const valueKey = abundanceInterpretable ? 'abundance' : 'geneCount';
  const axisLabel = abundanceInterpretable
    ? 'Abundance (reads per kb of gene per Gb sequenced)'
    : 'Distinct genes detected (presence/absence; assembled input)';

  if (rows.length === 0) {
    return (
      <EmptyState
        message="No functional categories to plot."
        hint="Categories appear once the sample has been analysed against VFDB and CARD."
      />
    );
  }

  const chartHeight = Math.max(height, rows.length * 26 + 60);

  return (
    <div className="chart-frame">
      <ResponsiveContainer width="100%" height={chartHeight}>
        <BarChart
          data={rows}
          layout="vertical"
          margin={{ top: 4, right: 24, bottom: 26, left: 8 }}
          barCategoryGap={6}
        >
          <CartesianGrid stroke="#eceef2" horizontal={false} />
          <XAxis
            type="number"
            tick={{ fontSize: 11.5, fill: '#6b7280' }}
            stroke="#d1d5db"
            tickLine={false}
            label={{
              value: axisLabel,
              position: 'insideBottom',
              offset: -14,
              style: { fontSize: 12, fill: '#4b5563' },
            }}
          />
          <YAxis
            type="category"
            dataKey="category"
            width={200}
            tick={{ fontSize: 12, fill: '#374151' }}
            stroke="#d1d5db"
            tickLine={false}
            interval={0}
          />
          <Tooltip
            content={<CategoryTooltip showAbundance={abundanceInterpretable} />}
            cursor={{ fill: 'rgba(17,24,39,0.04)' }}
          />
          <Bar
            dataKey={valueKey}
            isAnimationActive={false}
            radius={[0, 4, 4, 0]}
            name={abundanceInterpretable ? 'reads/kb/Gb' : 'genes'}
          >
            {rows.map((row) => (
              <Cell key={row.category} fill={SOURCE_FILL[row.source] ?? '#4a5158'} />
            ))}
          </Bar>
        </BarChart>
      </ResponsiveContainer>
      <div className="chart-legend">
        <span>
          <span className="chart-legend__swatch" style={{ background: SOURCE_FILL['VFDB'] }} />
          VFDB virulence (14 curated VFC categories)
        </span>
        <span>
          <span className="chart-legend__swatch" style={{ background: SOURCE_FILL['CARD'] }} />
          CARD resistance (ARO drug classes)
        </span>
      </div>
    </div>
  );
}
