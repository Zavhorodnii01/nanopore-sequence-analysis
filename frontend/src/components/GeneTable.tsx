import type { ReactElement } from 'react';
import { useMemo, useState } from 'react';
import type { GeneCall } from '../types/api';
import { formatInteger, formatNumber, formatPercent } from '../utils/format';
import { AroTooltip } from './AroTooltip';
import { EmptyState } from './EmptyState';

export type GeneSortKey =
  | 'gene_name'
  | 'category'
  | 'organism'
  | 'identity'
  | 'gene_coverage'
  | 'read_count'
  | 'reads_per_kb_per_gb';

export type SortDirection = 'asc' | 'desc';

export interface GeneTableProps {
  readonly genes: readonly GeneCall[];
  /** Column sorted on first render. */
  readonly initialSortKey?: GeneSortKey;
  readonly initialSortDirection?: SortDirection;
  /** Caption text; describes the units so the table is self-explanatory. */
  readonly caption?: string;
  /**
   * `false` when the sample is assembled sequence rather than reads
   * (`abundance_interpretable` on the classification response). Abundance columns
   * are then hidden rather than shown as numbers that cannot be interpreted: a
   * contig aligns once per reference gene irrespective of that gene's copy number,
   * so reads/kb/Gb reflects gene length rather than abundance.
   */
  readonly abundanceInterpretable?: boolean;
}

interface ColumnSpec {
  readonly key: GeneSortKey;
  readonly label: string;
  readonly numeric: boolean;
  readonly title?: string;
}

const COLUMNS: readonly ColumnSpec[] = [
  { key: 'gene_name', label: 'Gene', numeric: false },
  { key: 'category', label: 'Category', numeric: false },
  { key: 'organism', label: 'Organism', numeric: false },
  {
    key: 'identity',
    label: 'Identity %',
    numeric: true,
    title: 'Percent identity of the alignment',
  },
  {
    key: 'gene_coverage',
    label: 'Gene cov. %',
    numeric: true,
    title:
      'Fraction of the reference gene covered by alignments. This is the detection-relevant coverage.',
  },
  { key: 'read_count', label: 'Reads', numeric: true, title: 'Deduplicated supporting reads' },
  {
    key: 'reads_per_kb_per_gb',
    label: 'Reads/kb/Gb',
    numeric: true,
    title: 'Reads per kilobase of reference gene per gigabase sequenced (abundance)',
  },
];

function compare(a: GeneCall, b: GeneCall, key: GeneSortKey): number {
  const left = a[key];
  const right = b[key];
  if (typeof left === 'number' && typeof right === 'number') {
    return left - right;
  }
  return String(left).localeCompare(String(right), 'en', { numeric: true });
}

/**
 * Sortable table of detected genes.
 *
 * Coverage shown is `gene_coverage` (fraction of the reference gene covered).
 * `query_coverage` is deliberately not shown here: for genome-scale queries it is
 * near zero by design and would read as a quality problem (docs/AUDIT_FINDINGS.md).
 * Abundance is reads per kilobase per gigabase, not TPM. When the sample is an
 * assembly rather than reads, the abundance columns are hidden entirely
 * (`abundanceInterpretable={false}`) because a contig aligns once per reference gene
 * regardless of copy number, so the value would reflect gene length.
 */
export function GeneTable({
  genes,
  initialSortKey,
  initialSortDirection = 'desc',
  caption,
  abundanceInterpretable = true,
}: GeneTableProps): ReactElement {
  const columns = useMemo(
    () =>
      abundanceInterpretable
        ? COLUMNS
        : COLUMNS.filter((c) => c.key !== 'reads_per_kb_per_gb' && c.key !== 'read_count'),
    [abundanceInterpretable],
  );
  // Sorting on a hidden column would be unreachable, so fall back to the strongest
  // evidence available for presence/absence data.
  const defaultSortKey: GeneSortKey = abundanceInterpretable
    ? 'reads_per_kb_per_gb'
    : 'identity';
  const [sortKey, setSortKey] = useState<GeneSortKey>(initialSortKey ?? defaultSortKey);
  const [direction, setDirection] = useState<SortDirection>(initialSortDirection);

  const sorted = useMemo(() => {
    const copy = [...genes];
    copy.sort((a, b) => (direction === 'asc' ? compare(a, b, sortKey) : compare(b, a, sortKey)));
    return copy;
  }, [genes, sortKey, direction]);

  if (genes.length === 0) {
    return (
      <EmptyState
        message="No genes reported for this selection."
        hint="Run an analysis, or relax the identity / coverage thresholds."
      />
    );
  }

  const toggle = (key: GeneSortKey): void => {
    if (key === sortKey) {
      setDirection((current) => (current === 'asc' ? 'desc' : 'asc'));
      return;
    }
    setSortKey(key);
    setDirection(key === 'gene_name' || key === 'category' || key === 'organism' ? 'asc' : 'desc');
  };

  return (
    <div className="table-scroll">
      <table className="data" data-testid="gene-table">
        <caption>
          {caption ??
            'Abundance is reads per kilobase of reference gene per gigabase sequenced. ' +
              'Coverage is the fraction of the reference gene covered.'}
        </caption>
        <thead>
          <tr>
            {columns.map((column) => {
              const active = column.key === sortKey;
              return (
                <th
                  key={column.key}
                  scope="col"
                  className={column.numeric ? 'num' : undefined}
                  aria-sort={active ? (direction === 'asc' ? 'ascending' : 'descending') : 'none'}
                  title={column.title}
                >
                  <button
                    type="button"
                    className="sort-btn"
                    onClick={() => {
                      toggle(column.key);
                    }}
                  >
                    <span>{column.label}</span>
                    <span className="sort-btn__marker" aria-hidden="true">
                      {active ? (direction === 'asc' ? '▲' : '▼') : ''}
                    </span>
                    <span className="visually-hidden">
                      {active
                        ? `, sorted ${direction === 'asc' ? 'ascending' : 'descending'}`
                        : ', activate to sort'}
                    </span>
                  </button>
                </th>
              );
            })}
            <th scope="col">Annotation</th>
          </tr>
        </thead>
        <tbody>
          {sorted.map((gene) => (
            <tr key={gene.gene_id}>
              <th scope="row" className="id" style={{ fontWeight: 600 }}>
                {gene.gene_name}
                <div className="muted small mono">{gene.gene_id}</div>
              </th>
              <td>
                {gene.category}
                <div className="muted small">{gene.product}</div>
              </td>
              <td>
                <span style={{ fontStyle: 'italic' }}>{gene.organism}</span>
              </td>
              <td className="num">{formatPercent(gene.identity)}</td>
              <td className="num">{formatPercent(gene.gene_coverage)}</td>
              {abundanceInterpretable && (
                <>
                  <td className="num">{formatInteger(gene.read_count)}</td>
                  <td className="num">{formatNumber(gene.reads_per_kb_per_gb, 1)}</td>
                </>
              )}
              <td>
                {gene.aro_accession !== null ? (
                  <AroTooltip
                    aroAccession={gene.aro_accession}
                    drugClasses={gene.drug_classes}
                    resistanceMechanism={gene.resistance_mechanism}
                  />
                ) : (
                  <span className="tag tag--vfdb">VFDB virulence factor</span>
                )}
                {gene.aro_accession !== null && gene.drug_classes.length > 0 ? (
                  <div style={{ marginTop: 3 }}>
                    {gene.drug_classes.map((drugClass) => (
                      <span className="tag tag--card" key={drugClass}>
                        {drugClass}
                      </span>
                    ))}
                  </div>
                ) : null}
              </td>
            </tr>
          ))}
        </tbody>
      </table>
    </div>
  );
}
