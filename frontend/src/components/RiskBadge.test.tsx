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
    render(<RiskBadge level="Critical" score={85} />);
    const badge = screen.getByTestId('risk-badge');
    expect(badge).toHaveTextContent('85');
    expect(badge).toHaveAttribute('aria-label', 'Composite score critical, 85 of 100');
  });

  it('writes the score as a whole number and a value of 100 as a plain value', () => {
    render(<RiskBadge level="Critical" score={100} size="sm" />);
    expect(screen.getByTestId('risk-badge')).toHaveTextContent('Score: critical100');
    expect(screen.getByTestId('risk-badge').textContent).not.toMatch(/capped|lower bound/i);
    expect(formatScore(100)).toBe('100');
    expect(formatScore(37)).toBe('37');
    expect(formatScore(37.5)).toBe('37.5');
  });

  it('omits the score when it is null', () => {
    render(<RiskBadge level="Low" score={null} />);
    expect(screen.getByTestId('risk-badge')).toHaveAttribute('aria-label', 'Composite score low');
  });

  it('does not mark a score of 100 as capped, because the scale has no cap', () => {
    render(<RiskBadge level="Critical" score={100} size="md" />);
    const badge = screen.getByTestId('risk-badge');
    expect(badge).toHaveTextContent('Composite score: critical');
    expect(badge).toHaveTextContent('100');
    expect(badge.getAttribute('aria-label')).toBe('Composite score critical, 100 of 100');
    expect(badge.textContent).not.toMatch(/capped|lower bound|\u2265/i);
  });
});
