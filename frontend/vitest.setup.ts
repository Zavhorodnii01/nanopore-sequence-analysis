import '@testing-library/jest-dom/vitest';
import { afterEach } from 'vitest';
import { cleanup } from '@testing-library/react';

/**
 * jsdom implements no layout engine, so it provides no `ResizeObserver` and reports
 * every element as 0x0. Recharts' ResponsiveContainer constructs a ResizeObserver on
 * mount and renders nothing until it observes a non-zero box, so without this stub
 * chart tests first throw a ReferenceError and then render an empty container.
 *
 * The stub reports one fixed viewport (below) as soon as an element is observed. That
 * makes axes, labels and bars render deterministically. It does NOT make layout real:
 * exact pixel positions and bar widths are a function of this constant, not of the
 * browser, so chart tests assert on DOM text (axis labels, tooltip content, empty
 * states) rather than on measured geometry.
 */
const TEST_VIEWPORT = { width: 800, height: 400 } as const;

class ResizeObserverStub implements ResizeObserver {
  constructor(private readonly callback: ResizeObserverCallback) {}

  observe(target: Element): void {
    const entry = {
      target,
      contentRect: { ...TEST_VIEWPORT, top: 0, left: 0, bottom: 400, right: 800, x: 0, y: 0 },
    } as unknown as ResizeObserverEntry;
    this.callback([entry], this);
  }

  unobserve(): void {}
  disconnect(): void {}
}

if (!('ResizeObserver' in globalThis)) {
  globalThis.ResizeObserver = ResizeObserverStub;
}

afterEach(() => {
  cleanup();
});
