/** Presentation-layer formatting. No API access, no React. */

/** Fixed-decimal number, or an em dash for null/undefined/NaN. */
export function formatNumber(value: number | null | undefined, digits = 1): string {
  if (value === null || value === undefined || !Number.isFinite(value)) {
    return '—';
  }
  return value.toLocaleString('en-US', {
    minimumFractionDigits: digits,
    maximumFractionDigits: digits,
  });
}

/** Thousands-separated integer, or an em dash. */
export function formatInteger(value: number | null | undefined): string {
  if (value === null || value === undefined || !Number.isFinite(value)) {
    return '—';
  }
  return Math.round(value).toLocaleString('en-US');
}

/** Base counts abbreviated to kb / Mb / Gb. */
export function formatBases(bases: number | null | undefined): string {
  if (bases === null || bases === undefined || !Number.isFinite(bases)) {
    return '—';
  }
  if (bases >= 1e9) {
    return `${(bases / 1e9).toFixed(2)} Gb`;
  }
  if (bases >= 1e6) {
    return `${(bases / 1e6).toFixed(2)} Mb`;
  }
  if (bases >= 1e3) {
    return `${(bases / 1e3).toFixed(1)} kb`;
  }
  return `${String(Math.round(bases))} bp`;
}

/** A percentage value already expressed on a 0-100 scale. */
export function formatPercent(value: number | null | undefined, digits = 1): string {
  if (value === null || value === undefined || !Number.isFinite(value)) {
    return '—';
  }
  return `${value.toFixed(digits)}%`;
}

/** ISO-8601 UTC timestamp rendered in the viewer's locale, or the raw string if unparseable. */
export function formatTimestamp(iso: string | null | undefined): string {
  if (iso === null || iso === undefined || iso === '') {
    return '—';
  }
  const parsed = new Date(iso);
  if (Number.isNaN(parsed.getTime())) {
    return iso;
  }
  return parsed.toLocaleString('en-GB', {
    year: 'numeric',
    month: 'short',
    day: '2-digit',
    hour: '2-digit',
    minute: '2-digit',
  });
}

/** Scientific notation for e-values, which span many orders of magnitude. */
export function formatEvalue(value: number | null | undefined): string {
  if (value === null || value === undefined || !Number.isFinite(value)) {
    return '—';
  }
  if (value === 0) {
    return '0';
  }
  return value.toExponential(1);
}

/** Signed log2 fold change; `null` (undefined ratio) renders as "n/a". */
export function formatLog2Fc(value: number | null | undefined): string {
  if (value === null || value === undefined || !Number.isFinite(value)) {
    return 'n/a';
  }
  const sign = value > 0 ? '+' : '';
  return `${sign}${value.toFixed(2)}`;
}

/** Human-readable job stage label. Mirrors the `stage` enum in the API contract. */
export function formatStage(stage: string): string {
  const labels: Readonly<Record<string, string>> = {
    read_statistics: 'Read statistics',
    assembly: 'Assembly',
    alignment_virulence: 'Alignment - VFDB (virulence)',
    alignment_amr: 'Alignment - CARD (resistance)',
    classification: 'Classification',
    report: 'Report generation',
    done: 'Done',
  };
  return labels[stage] ?? stage;
}

/**
 * The score as written next to the band. A score that reached the cap of 100 is written as
 * "100 / 100, capped" (compact: "100, capped"), because the sum of contributions was cut off
 * at 100 and the number is a floor, not a measurement.
 */
export function formatScore(score: number, saturated: boolean, size: 'sm' | 'md'): string {
  if (!saturated) return score.toFixed(1);
  const value = Number.isInteger(score) ? String(score) : score.toFixed(1);
  return size === 'md' ? `${value} / 100, capped` : `${value}, capped`;
}
