import type { ReactElement } from 'react';
import type { RiskLevel } from '../types/api';
import { formatScore } from '../utils/format';

export interface RiskBadgeProps {
  /** `null` renders an explicit "not analysed" badge rather than nothing. */
  readonly level: RiskLevel | null;
  /** Optional 0-100 composite score rendered next to the band. The score is never capped. */
  readonly score?: number | null;
  readonly size?: 'sm' | 'md';
}

const MODIFIER: Readonly<Record<RiskLevel, string>> = {
  Low: 'low',
  Medium: 'medium',
  High: 'high',
  Critical: 'critical',
};

/**
 * Words shown to the user. They are the band names of the thesis (classifier/risk_model.py
 * RISK_BANDS: Critical >= 42, High >= 30, Medium >= 15, Low < 15), written in lower case after
 * "Composite score:". They describe the composite score band, not clinical risk. The API enum
 * value and the CSS modifier (`data-level`) are unchanged.
 */
export const LEVEL_WORDS: Readonly<Record<RiskLevel, string>> = {
  Low: 'low',
  Medium: 'medium',
  High: 'high',
  Critical: 'critical',
};

/** Colour-coded composite score band. Colour is never the only carrier: the band is written out. */
export function RiskBadge({ level, score = null, size = 'sm' }: RiskBadgeProps): ReactElement {
  const modifier = level === null ? 'unknown' : MODIFIER[level];
  const words = level === null ? 'Not analysed' : LEVEL_WORDS[level];
  // The compact (list) badge drops "Composite" so that long sample names still fit beside it.
  const text =
    level === null ? words : `${size === 'md' ? 'Composite score' : 'Score'}: ${words}`;
  const hasScore = level !== null && score !== null && Number.isFinite(score);
  const label = !hasScore
    ? `Composite score ${words}`
    : `Composite score ${words}, ${formatScore(score)} of 100`;

  return (
    <span
      className={`risk-badge risk-badge--${modifier} risk-badge--${size}`}
      data-testid="risk-badge"
      data-level={level ?? 'none'}
      aria-label={label}
      title={label}
    >
      <span>{text}</span>
      {hasScore ? (
        <span className="risk-badge__score">{formatScore(score)}</span>
      ) : null}
    </span>
  );
}
