import { describe, expect, it } from 'vitest';
import { render, screen } from '@testing-library/react';
import { LEVEL_WORDS, RiskBadge } from './RiskBadge';
import { formatScore } from '../utils/format';
import type { RiskLevel } from '../types/api';

const LEVELS: readonly RiskLevel[] = ['Low', 'Medium', 'High', 'Critical'];

describe('RiskBadge', () => {
  it.each(LEVELS)('renders the %s level with its own modifier class', (level) => {
    render(<RiskBadge level={level} />);
    const badge = screen.getByTestId('risk-badge');
    expect(badge).toHaveTextContent(`Score: ${LEVEL_WORDS[level]}`);
    expect(badge.className).toContain(`risk-badge--${level.toLowerCase()}`);
    expect(badge).toHaveAttribute('data-level', level);
  });

  it('shows the thesis band names after "Composite score:" and never the word "risk"', () => {
    const expected: Record<RiskLevel, string> = {
      Critical: 'Composite score: critical',
      High: 'Composite score: high',
      Medium: 'Composite score: medium',
      Low: 'Composite score: low',
    };
    for (const level of LEVELS) {
      const { unmount } = render(<RiskBadge level={level} size="md" />);
      const text = screen.getByTestId('risk-badge').textContent ?? '';
      expect(text).toBe(expected[level]);
      expect(text.toLowerCase()).not.toContain('risk');
      expect(text.toLowerCase()).not.toContain('very high');
      unmount();
    }
  });

  it('gives every level a distinct modifier class', () => {
    const classes = LEVELS.map((level) => {
      const { container } = render(<RiskBadge level={level} />);
      const badge = container.querySelector('[data-testid="risk-badge"]');
      return badge?.className ?? '';
    });
    expect(new Set(classes).size).toBe(LEVELS.length);
  });

  it('renders an explicit "not analysed" state instead of nothing when the level is null', () => {
    render(<RiskBadge level={null} />);
    const badge = screen.getByTestId('risk-badge');
    expect(badge).toHaveTextContent('Not analysed');
    expect(badge.className).toContain('risk-badge--unknown');
  });

  it('shows the risk score and announces it accessibly', () => {
    render(<RiskBadge level="Critical" score={87.25} />);
    const badge = screen.getByTestId('risk-badge');
    expect(badge).toHaveTextContent('87.3');
    expect(badge).toHaveAttribute('aria-label', 'Composite score critical, 87.3 of 100');
  });

  it('writes a capped score compactly in the list badge', () => {
    render(<RiskBadge level="Critical" score={100} saturated size="sm" />);
    expect(screen.getByTestId('risk-badge')).toHaveTextContent('Score: critical100, capped');
    expect(formatScore(100, true, 'md')).toBe('100 / 100, capped');
    expect(formatScore(62.5, false, 'md')).toBe('62.5');
  });

  it('omits the score when it is null', () => {
    render(<RiskBadge level="Low" score={null} />);
    expect(screen.getByTestId('risk-badge')).toHaveAttribute('aria-label', 'Composite score low');
  });

  it('marks a saturated score as a lower bound rather than a measurement', () => {
    render(<RiskBadge level="Critical" score={100} saturated size="md" />);
    const badge = screen.getByTestId('risk-badge');
    // The numeral alone would read as "this sample scored 100"; the sum was cut off at 100.
    expect(badge).toHaveTextContent('Composite score: critical');
    expect(badge).toHaveTextContent('100 / 100, capped');
    expect(badge.textContent).not.toContain('\u2265');
    expect(badge.querySelector('.risk-badge__score')).toHaveAttribute('data-saturated', 'true');
  });

  it('tells a screen-reader user that a saturated score cannot be ranked', () => {
    render(<RiskBadge level="Critical" score={100} saturated />);
    const label = screen.getByTestId('risk-badge').getAttribute('aria-label') ?? '';
    expect(label).toContain('capped');
    expect(label).toContain('cannot be ranked');
  });

  it('does not add the saturation marker to an unsaturated score', () => {
    render(<RiskBadge level="High" score={62.5} saturated={false} />);
    const badge = screen.getByTestId('risk-badge');
    expect(badge).toHaveTextContent('62.5');
    expect(badge.textContent).not.toContain('\u2265');
    expect(badge.querySelector('.risk-badge__score')).toHaveAttribute('data-saturated', 'false');
  });

  it('ignores the saturation flag when there is no score to qualify', () => {
    render(<RiskBadge level="Low" score={null} saturated />);
    expect(screen.getByTestId('risk-badge')).toHaveAttribute('aria-label', 'Composite score low');
  });
});
