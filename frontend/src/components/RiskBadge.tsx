import type { ReactElement } from 'react';
import type { RiskLevel } from '../types/api';

export interface RiskBadgeProps {
  /** `null` renders an explicit "not analysed" badge rather than nothing. */
  readonly level: RiskLevel | null;
  /** Optional 0-100 risk score rendered next to the level. */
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

/** Colour-coded risk level. Colour is never the only carrier: the level is written out. */
export function RiskBadge({
  level,
  score = null,
  size = 'sm',
  saturated = false,
}: RiskBadgeProps): ReactElement {
  const modifier = level === null ? 'unknown' : MODIFIER[level];
  const text = level === null ? 'Not analysed' : level;
  const hasScore = level !== null && score !== null && Number.isFinite(score);
  const showSaturated = hasScore && saturated;
  const label = !hasScore
    ? `Risk level ${text}`
    : showSaturated
      ? `Risk level ${text}, risk score at or above ${score.toFixed(1)} of 100 ` +
        `(scale saturated: the score is a lower bound and cannot be ranked against ` +
        `other saturated samples)`
      : `Risk level ${text}, risk score ${score.toFixed(1)} of 100`;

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
          {showSaturated ? `\u2265${score.toFixed(1)}` : score.toFixed(1)}
        </span>
      ) : null}
    </span>
  );
}
