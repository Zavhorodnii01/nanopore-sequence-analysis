import { describe, expect, it } from 'vitest';
import { render, screen } from '@testing-library/react';
import { RiskBadge } from './RiskBadge';
import type { RiskLevel } from '../types/api';

const LEVELS: readonly RiskLevel[] = ['Low', 'Medium', 'High', 'Critical'];

describe('RiskBadge', () => {
  it.each(LEVELS)('renders the %s level with its own modifier class', (level) => {
    render(<RiskBadge level={level} />);
    const badge = screen.getByTestId('risk-badge');
    expect(badge).toHaveTextContent(level);
    expect(badge.className).toContain(`risk-badge--${level.toLowerCase()}`);
    expect(badge).toHaveAttribute('data-level', level);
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
    expect(badge).toHaveAttribute('aria-label', 'Risk level Critical, risk score 87.3 of 100');
  });

  it('omits the score when it is null', () => {
    render(<RiskBadge level="Low" score={null} />);
    expect(screen.getByTestId('risk-badge')).toHaveAttribute('aria-label', 'Risk level Low');
  });

  it('marks a saturated score as a lower bound rather than a measurement', () => {
    render(<RiskBadge level="Critical" score={100} saturated />);
    const badge = screen.getByTestId('risk-badge');
    // The numeral alone would read as "this sample scored 100"; it scored *at least* 100.
    expect(badge).toHaveTextContent('\u2265100.0');
    expect(badge.querySelector('.risk-badge__score')).toHaveAttribute('data-saturated', 'true');
  });

  it('tells a screen-reader user that a saturated score cannot be ranked', () => {
    render(<RiskBadge level="Critical" score={100} saturated />);
    const label = screen.getByTestId('risk-badge').getAttribute('aria-label') ?? '';
    expect(label).toContain('at or above');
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
    expect(screen.getByTestId('risk-badge')).toHaveAttribute('aria-label', 'Risk level Low');
  });
});
