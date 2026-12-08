"""T4 (MRSA252) run of the T1 recall.py, unchanged logic, only file names and the replicon table adapted
(GFF-derived t4_genes.json is converted to the T1 unit schema). Gives the precision side (loci -> genes) with the identical rules.
usage: t4_recall.py <workdir-with-t4_genes.json> <rawdir> <outdir> [_mask0]
Same rules as the T4 check (output/t4-recall-check-2026-11-24/scripts/recall.py), generalised to
several replicons, multi-interval genes and the nt-only VFDB tier.
"""
import sys, json, csv, collections
W, R, O = sys.argv[1:4]
TAG = sys.argv[4] if len(sys.argv) > 4 else ''  # '' = main (DIAMOND default masking); '_mask0' = supplementary
genes = json.load(open(f'{W}/t4_genes.json'))
for g in genes:  # adapt GFF units to the T1 unit schema (one replicon, single interval, strand does not matter for overlap)
    g.update(replicon='NC_002952.2', intervals=[(g['start'], g['end'])], protein_id='')
filt = json.load(open(f'{R}/filtered.json'))
DBS = {'vfdb': 'vfdb_pro', 'card': 'card_pro'}
REPNAME = {'NC_002952.2': 'chromosome'}


def ov(a1, a2, b1, b2): return max(0, min(a2, b2) - max(a1, b1) + 1)


def gspans(g): return [(min(a, b), max(a, b)) for a, b in g['intervals']]


def glen(g): return sum(e - s + 1 for s, e in gspans(g))


def frac_gene(g, s2, e2):
    o = sum(ov(s, e, s2, e2) for s, e in gspans(g))
    return o / min(glen(g), e2 - s2 + 1)


def span(r): return min(r['qstart'], r['qend']), max(r['qstart'], r['qend'])


def reason(r):
    if r['pident'] < 70: return 'identity_below_70'
    if r['evalue'] > 1e-10: return 'evalue'
    cov = min(100.0, (abs(r['send'] - r['sstart']) + 1) / r['slen'] * 100)
    if cov < 60: return 'ref_coverage_below_60'
    return 'passed_filters_lost_in_locus_dedup'


def tier(h):
    if h is None: return 'none'
    if h['pid'] >= 80 and h['scov'] >= 80: return 'strict'
    if h['pid'] >= 50 and h['scov'] >= 70: return 'broad'
    return 'weak'


def read_tsv(path):
    best = {}
    for line in open(path):
        q, s, pid, ln, qs, qe, ss, se, ev, bs, ql, sl = line.rstrip('\n').split('\t')
        h = dict(sseqid=s, pid=float(pid), scov=(int(se) - int(ss) + 1) / int(sl) * 100, bits=float(bs),
                 qcov=(abs(int(qe) - int(qs)) + 1) / int(ql) * 100)
        if q not in best or h['bits'] > best[q]['bits']: best[q] = h
    return best


# nt-only VFDB entries (no protein record): >=80% identity and >=80% of the entry covered
ntbest = {}
for line in open(f'{R}/T4_genes_vs_vfdb_nt_only.tsv'):
    q, s, pid, ln, qs, qe, ss, se, ev, bs, ql, sl = line.rstrip('\n').split('\t')
    pid, cov, bs = float(pid), (abs(int(se) - int(ss)) + 1) / int(sl) * 100, float(bs)
    if pid >= 80 and cov >= 80 and (q not in ntbest or bs > ntbest[q]['bits']):
        ntbest[q] = dict(sseqid=s, pid=pid, scov=cov, bits=bs)

summary, rows_out, loc_rows = {}, [], []
for d, pdb in DBS.items():
    best = read_tsv(f'{R}/T4_genes_vs_{pdb}{TAG}.tsv')
    raw = filt[d]['raw']; loci = [raw[i] for i in filt[d]['loci_rows']]
    gtier = {}
    for g in genes:
        h = best.get(g['id']); t = tier(h)
        nt = ntbest.get(g['id']) if d == 'vfdb' else None
        if t != 'strict' and nt: t = 'strict_nt_only_entry'
        gtier[g['id']] = t
        s0, e0 = g['start'], g['end']
        hit_loci = [l for l in loci if l['qseqid'] == g['replicon'] and frac_gene(g, *span(l)) >= 0.5]
        cand = [r for r in raw if r['qseqid'] == g['replicon'] and frac_gene(g, *span(r)) >= 0.5]
        bc = max(cand, key=lambda r: r['bitscore']) if cand else None
        status = 'found' if hit_loci else ('missed_no_blast_alignment' if not bc else 'missed_' + reason(bc))
        rows_out.append(dict(db=d.upper(), replicon=REPNAME[g['replicon']], gene_id=g['id'], type=g['type'], name=g['name'],
            locus_tag=g['locus_tag'], protein_id=g['protein_id'], start=s0, end=e0,
            intervals=';'.join(f'{a}..{b}' for a, b in g['intervals']), strand=g['strand'], product=g['product'],
            protein_tier=t, best_protein_hit=h['sseqid'] if h else (nt['sseqid'] if nt else ''),
            protein_identity=round(h['pid'], 1) if h else '', protein_ref_coverage=round(h['scov'], 1) if h else '',
            nt_only_entry=nt['sseqid'] if nt else '', nt_only_identity=round(nt['pid'], 2) if nt else '',
            nt_only_coverage=round(nt['scov'], 1) if nt else '',
            status=status, pipeline_locus=hit_loci[0]['sseqid'] if hit_loci else '',
            pipeline_loci_all='|'.join(l['sseqid'] for l in hit_loci),
            best_nt_candidate_identity=bc['pident'] if bc else '',
            best_nt_candidate_ref_cov=round(min(100, (abs(bc['send'] - bc['sstart']) + 1) / bc['slen'] * 100), 1) if bc else ''))
    # retained loci vs gene tiers
    extras = collections.Counter(); extra_list = []; per_rep_loci = collections.Counter()
    gi = collections.defaultdict(list)
    for g in genes: gi[g['replicon']].append(g)
    for l in loci:
        s1, s2 = span(l)
        over = [g for g in gi[l['qseqid']] if frac_gene(g, s1, s2) >= 0.5]
        ts = {gtier[g['id']] for g in over}
        k = 'strict' if ts & {'strict', 'strict_nt_only_entry'} else 'broad' if 'broad' in ts else 'weak_or_none' if over else 'no_annotated_gene'
        extras[k] += 1; per_rep_loci[(REPNAME[l['qseqid']], k)] += 1
        loc_rows.append(dict(db=d.upper(), replicon=REPNAME[l['qseqid']], span=f'{s1}-{s2}', entry=l['sseqid'],
                             nt_identity=l['pident'], ref_cov=round(min(100, (abs(l['send'] - l['sstart']) + 1) / l['slen'] * 100), 1),
                             gene_tier=k, genes='|'.join(g['name'] or g['id'] for g in over)))
        if k != 'strict':
            extra_list.append(dict(replicon=REPNAME[l['qseqid']], locus=l['sseqid'], span=f'{s1}-{s2}', nt_identity=l['pident'],
                                   tier=k, genes=[(g['name'] or g['id']) + ' ' + gtier[g['id']] for g in over]))
    S = {}
    for t in ('strict', 'strict_nt_only_entry', 'broad'):
        sel = [r for r in rows_out if r['db'] == d.upper() and r['protein_tier'] == t]
        c = collections.Counter(r['status'] for r in sel)
        S[t] = dict(expected=len(sel), found=c['found'], missed=len(sel) - c['found'], by_status=dict(c),
                    pseudogenes=sum(r['type'] == 'pseudogene' for r in sel))
    for rep in REPNAME.values():
        S['by_replicon_' + rep] = {}
        for t in ('strict', 'strict_nt_only_entry', 'broad'):
            sel = [r for r in rows_out if r['db'] == d.upper() and r['protein_tier'] == t and r['replicon'] == rep]
            S['by_replicon_' + rep][t] = dict(expected=len(sel), found=sum(r['status'] == 'found' for r in sel))
        S['by_replicon_' + rep]['retained_loci'] = sum(1 for l in loci if REPNAME[l['qseqid']] == rep)
    S['retained_loci'] = len(loci); S['loci_by_gene_tier'] = dict(extras)
    S['loci_by_replicon_and_tier'] = {f'{a}|{b}': v for (a, b), v in per_rep_loci.items()}
    S['loci_outside_strict'] = extra_list
    summary[d] = S

with open(f'{O}/t4_recall_per_gene{TAG}.csv', 'w', newline='') as fh:
    keep = [r for r in rows_out if r['protein_tier'] in ('strict', 'strict_nt_only_entry', 'broad') or r['status'] == 'found']
    w = csv.DictWriter(fh, fieldnames=list(rows_out[0])); w.writeheader(); w.writerows(keep)
with open(f'{O}/t4_all_retained_loci{TAG}.csv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(loc_rows[0])); w.writeheader(); w.writerows(loc_rows)
# full table (all genes, all tiers) for the sweep script
json.dump(rows_out, open(f'{W}/t4_rows_all{TAG}.json', 'w'))
json.dump(summary, open(f'{O}/t4_recall_summary{TAG}.json', 'w'), indent=1)
for d, S in summary.items():
    print(d.upper(), 'retained loci', S['retained_loci'], 'loci by tier', S['loci_by_gene_tier'])
    for t in ('strict', 'strict_nt_only_entry', 'broad'):
        print('  ', t, {k: v for k, v in S[t].items()})
