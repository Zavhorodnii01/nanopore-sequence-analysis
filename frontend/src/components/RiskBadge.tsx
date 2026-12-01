import type { ReactElement } from 'react';
import type { RiskLevel } from '../types/api';
import { formatScore } from '../utils/format';

export interface RiskBadgeProps {
  /** `null` renders an explicit "not analysed" badge rather than nothing. */
  readonly level: RiskLevel | null;
  /** Optional 0-100 composite score rendered next to the band. */
  readonly score?: number | null;
  /**
   * True when the score hit the top of the scale (API `risk_score_saturated`).
   * The badge then renders the score as a floor rather than a measurement,
   * because saturated scores are not comparable (docs/AUDIT_FINDINGS.md F34).
   */
  readonly saturated?: boolean;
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
 * RISK_BANDS: Critical >= 70, High >= 50, Medium >= 25, Low < 25), written in lower case after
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
export function RiskBadge({
  level,
  score = null,
  size = 'sm',
  saturated = false,
}: RiskBadgeProps): ReactElement {
  const modifier = level === null ? 'unknown' : MODIFIER[level];
  const words = level === null ? 'Not analysed' : LEVEL_WORDS[level];
  // The compact (list) badge drops "Composite" so that long sample names still fit beside it.
  const text =
    level === null ? words : `${size === 'md' ? 'Composite score' : 'Score'}: ${words}`;
  const hasScore = level !== null && score !== null && Number.isFinite(score);
  const showSaturated = hasScore && saturated;
  const label = !hasScore
    ? `Composite score ${words}`
    : showSaturated
      ? `Composite score ${words}, ${score.toFixed(0)} of 100, capped ` +
        `(the sum of contributions was capped at 100: the score is a lower bound and cannot be ` +
        `ranked against other capped samples)`
      : `Composite score ${words}, ${score.toFixed(1)} of 100`;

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
        <span className="risk-badge__score" data-saturated={showSaturated ? 'true' : 'false'}>
          {formatScore(score, showSaturated, size)}
        </span>
      ) : null}
    </span>
  );
}
