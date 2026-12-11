import type { Sample } from '../types/api';

export type OverviewSort = 'newest' | 'oldest' | 'name';

export interface SampleGroup {
  readonly title: string | null;
  readonly samples: readonly Sample[];
}

/** Day of registration, e.g. "05 Dec 2026"; the key keeps same-day samples together. */
export function registrationDay(iso: string): { key: string; label: string } {
  const parsed = new Date(iso);
  if (Number.isNaN(parsed.getTime())) {
    return { key: iso, label: iso };
  }
  return {
    key: parsed.toDateString(),
    label: parsed.toLocaleDateString('en-GB', { year: 'numeric', month: 'short', day: '2-digit' }),
  };
}

export function registrationTime(iso: string): string {
  const parsed = new Date(iso);
  return Number.isNaN(parsed.getTime())
    ? '—'
    : parsed.toLocaleTimeString('en-GB', { hour: '2-digit', minute: '2-digit' });
}

/** Sorted samples; date sorts are grouped by registration day, the name sort is one group. */
export function groupSamples(samples: readonly Sample[], sort: OverviewSort): SampleGroup[] {
  const sorted = [...samples].sort((a, b) => {
    if (sort === 'name') {
      return a.sample_name.localeCompare(b.sample_name);
    }
    const diff = new Date(a.created_at).getTime() - new Date(b.created_at).getTime();
    return sort === 'newest' ? -diff || b.id - a.id : diff || a.id - b.id;
  });
  if (sort === 'name') {
    return [{ title: null, samples: sorted }];
  }
  const groups: { key: string; title: string; samples: Sample[] }[] = [];
  for (const sample of sorted) {
    const day = registrationDay(sample.created_at);
    const last = groups[groups.length - 1];
    if (last !== undefined && last.key === day.key) {
      last.samples.push(sample);
    } else {
      groups.push({ key: day.key, title: day.label, samples: [sample] });
    }
  }
  return groups;
}

