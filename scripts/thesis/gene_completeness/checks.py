"""T1 completeness: same-entry agreement, threshold sensitivity and the list of misses (printed).

usage: checks.py <workdir with t1_rows_all.json> <folder with t1_recall_summary.json> [_mask0]
"""
import csv, json, re, sys, collections
W, O = sys.argv[1:3]
TAG = sys.argv[3] if len(sys.argv) > 3 else ''
rows = json.load(open(f'{W}/t1_rows_all{TAG}.json'))
REPS = ('chromosome', 'pOSAK1', 'pO157')
def key(db, s):
    if db == 'VFDB': m = re.match(r'(VFG\d+)', s); return m.group(1) if m else s
    m = re.search(r'ARO:(\d+)', s); return m.group(1) if m else s
print('== same-entry agreement (protein-strict genes; best protein hit vs pipeline locus)')
for db in ('VFDB', 'CARD'):
    f = [r for r in rows if r['db'] == db and r['protein_tier'] == 'strict']
    first = sum(key(db, r['best_protein_hit']) == key(db, r['pipeline_locus']) for r in f)
    anyl = sum(key(db, r['best_protein_hit']) in {key(db, x) for x in r['pipeline_loci_all'].split('|') if x} for r in f)
    print(f'{db}: {first}/{len(f)} first-locus same entry; {anyl}/{len(f)} any overlapping locus same entry')
    for r in f:
        if key(db, r['best_protein_hit']) != key(db, r['pipeline_locus']):
            print('   diff:', r['replicon'], r['name'] or r['gene_id'], r['product'][:40], '| prot:', r['best_protein_hit'][:40], '| locus:', r['pipeline_locus'][:45], '| any:', key(db, r['best_protein_hit']) in {key(db, x) for x in r['pipeline_loci_all'].split('|') if x})
print('== threshold sensitivity (protein identity / ref coverage), protein hits only; nt-only entries separate')
for pid, cov in ((95, 90), (90, 90), (80, 80), (70, 70), (60, 70), (50, 70)):
    for db in ('VFDB', 'CARD'):
        sel = [r for r in rows if r['db'] == db and r['protein_identity'] != '' and float(r['protein_identity']) >= pid and float(r['protein_ref_coverage']) >= cov]
        fnd = sum(r['status'] == 'found' for r in sel)
        per = ' '.join(f"{rep}:{sum(1 for r in sel if r['replicon']==rep and r['status']=='found')}/{sum(1 for r in sel if r['replicon']==rep)}" for rep in REPS)
        print(f'  aa>={pid} cov>={cov} {db}: expected {len(sel)}, found {fnd}, missed {len(sel)-fnd} | {per}')
print('== genes with an nt-only VFDB entry hit (>=80/80)')
for r in rows:
    if r['db'] == 'VFDB' and r['nt_only_entry']:
        print(' ', r['replicon'], r['name'] or r['gene_id'], r['product'][:40], r['nt_only_entry'], r['nt_only_identity'], r['nt_only_coverage'], r['protein_tier'], r['status'])
print('== broad-tier misses (protein 50-80% aa)')
for r in rows:
    if r['protein_tier'] == 'broad' and r['status'] != 'found':
        print(f"  {r['db']} {r['replicon']} {(r['name'] or r['gene_id']):<12} {r['type'][:4]} aa {r['protein_identity']:>5} cov {r['protein_ref_coverage']:>5} | nt cand {r['best_nt_candidate_identity'] or '-'} cov {r['best_nt_candidate_ref_cov'] or '-'} | {r['status']} | {r['product'][:40]}")
s = json.load(open(f'{O}/t1_recall_summary{TAG}.json'))
print('== retained loci not on a strict-tier gene')
for db in ('vfdb', 'card'):
    for e in s[db]['loci_outside_strict']: print(' ', db, e)
for db in ('vfdb', 'card'):
    print('== by replicon', db, json.dumps(s[db]['loci_by_replicon_and_tier']))
