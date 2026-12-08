"""Re-filter SAVED blastn alignments at several identity cutoffs with the pipeline's own hit_filtering.py.
EVIDENCE ONLY. No BLAST is run. Only the identity cutoff changes (reference coverage >=60 %, e-value <=1e-10,
locus de-duplication 0.5 are those of the pipeline).

usage: cutoff_sweep.py <T1|T4> <blast6-prefix-dir> <genes.json> <rows_all.json> <out_prefix>
  T1: raw/T1_{vfdb,card}.blast6, work/t1_genes.json, work/t1_rows_all[_mask0].json
  T4: t4/raw/T4_{vfdb,card}.blast6, t4/work/t4_genes.json, t4/work/t4_rows_all[_mask0].json
"""
import sys, json, csv, collections, importlib.util
from pathlib import Path
from types import SimpleNamespace as NS

REPO = Path(__file__).resolve().parents[3]
# hit_filtering.py is loaded by file path (standard library only, works under python -I).
# It is byte-identical (SHA-256 f1004ed0...) to the file used for the thesis numbers.
spec = importlib.util.spec_from_file_location('hf', REPO / 'nanopore_pipeline/alignment/hit_filtering.py')
hf = importlib.util.module_from_spec(spec); sys.modules['hf'] = hf; spec.loader.exec_module(hf)

label, RAW, GENES, ROWS, OUT = sys.argv[1:6]
CUTS = (60.0, 65.0, 70.0, 75.0, 80.0)
genes = json.load(open(GENES))
rows_all = json.load(open(ROWS))
for g in genes:
    g.setdefault('replicon', 'NC_002952.2'); g.setdefault('intervals', [(g['start'], g['end'])])
cols = "qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen".split()


def ov(a1, a2, b1, b2): return max(0, min(a2, b2) - max(a1, b1) + 1)
def gspans(g): return [(min(a, b), max(a, b)) for a, b in g['intervals']]
def glen(g): return sum(e - s + 1 for s, e in gspans(g))
def frac_gene(g, s2, e2): return sum(ov(s, e, s2, e2) for s, e in gspans(g)) / min(glen(g), e2 - s2 + 1)
def span(r): return min(r.qstart, r.qend), max(r.qstart, r.qend)


def load(db):
    out = []
    for line in open(f'{RAW}/{label}_{db}.blast6'):
        r = dict(zip(cols, line.rstrip('\n').split('\t')))
        for k in ('pident', 'evalue', 'bitscore'): r[k] = float(r[k])
        for k in ('length', 'mismatch', 'gapopen', 'qstart', 'qend', 'sstart', 'send', 'qlen', 'slen'): r[k] = int(r[k])
        out.append(NS(**r))
    return out


gi = collections.defaultdict(list)
for g in genes: gi[g['replicon']].append(g)
result, csvrows = {}, []
for db in ('vfdb', 'card'):
    raw = load(db)
    tier = {r['gene_id']: r['protein_tier'] for r in rows_all if r['db'] == db.upper()}
    prow = {r['gene_id']: r for r in rows_all if r['db'] == db.upper()}
    strict_ids = {i for i, t in tier.items() if t in ('strict', 'strict_nt_only_entry')}
    def in_list(i, pid, cov):
        r = prow[i]
        return r['protein_identity'] != '' and float(r['protein_identity']) >= pid and float(r['protein_ref_coverage']) >= cov
    lists = {'80/80 (strict, incl. nt-only)': strict_ids,
             '70/70': {i for i in tier if in_list(i, 70, 70)},
             '50/70': {i for i in tier if in_list(i, 50, 70)}}
    for c in CUTS:
        kept = hf.filter_hits(raw, c, 60.0, 1e-10)
        loci = hf.deduplicate_by_locus(kept, 0.5)
        cls = collections.Counter(); hit_genes = set()
        for l in loci:
            s1, s2 = span(l)
            over = [g for g in gi[l.qseqid] if frac_gene(g, s1, s2) >= 0.5]
            for g in over: hit_genes.add(g['id'])
            ts = {tier[g['id']] for g in over}
            k = ('strict' if ts & {'strict', 'strict_nt_only_entry'} else 'broad' if 'broad' in ts
                 else 'weak_or_none' if over else 'no_annotated_gene')
            cls[k] += 1
        rec = {'cutoff': c, 'raw': len(raw), 'numeric_pass': len(kept), 'loci': len(loci),
               'on_expected_80/80': cls['strict'], 'on_broad_50-80': cls['broad'],
               'on_weak_or_none': cls['weak_or_none'], 'on_no_annotated_gene': cls['no_annotated_gene']}
        for name, ids in lists.items():
            rec[f'found {name}'] = f'{len(ids & hit_genes)}/{len(ids)}'
        result.setdefault(db, []).append(rec); csvrows.append({'db': db.upper(), **rec})
json.dump(result, open(f'{OUT}.json', 'w'), indent=1)
with open(f'{OUT}.csv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(csvrows[0])); w.writeheader(); w.writerows(csvrows)
for db, recs in result.items():
    print(f'== {label} {db.upper()} (raw alignments {recs[0]["raw"]})')
    keys = list(recs[0])[1:]
    print('| cutoff | ' + ' | '.join(keys[1:]) + ' |'); print('|' + '---|' * len(keys))
    for r in recs: print(f"| {r['cutoff']:.0f} % | " + ' | '.join(str(r[k]) for k in keys[1:]) + ' |')
