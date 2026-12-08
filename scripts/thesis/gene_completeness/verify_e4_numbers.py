"""Check every number of Table tab:recall and its text against the saved summaries.

usage: verify_e4_numbers.py <analysis folder with raw/, work/ and t4/>   (prints BAD COUNT 0 when all agree)
"""
import json, os, re, sys
os.chdir(sys.argv[1])
t1=json.load(open('raw/t1_recall_summary.json')); t1m=json.load(open('raw/t1_recall_summary_mask0.json'))
t4=json.load(open('t4/t4_recall_summary.json')); t4m=json.load(open('t4/t4_recall_summary_mask0.json'))
def exp(s,db): return s[db]['strict']['expected']+s[db]['strict_nt_only_entry']['expected']
def fnd(s,db): return s[db]['strict']['found']+s[db]['strict_nt_only_entry']['found']
def missed(s,db,p,c):
    rows=json.load(open({id(t1):'work/t1_rows_all.json',id(t4):'t4/work/t4_rows_all.json'}[id(s)]))
    sel=[r for r in rows if r['db']==db.upper() and r['protein_identity']!='' and float(r['protein_identity'])>=p and float(r['protein_ref_coverage'])>=c]
    return sum(r['status']!='found' for r in sel)
checks=[('T1 VFDB expected',exp(t1,'vfdb'),215),('T1 VFDB found',fnd(t1,'vfdb'),215),('T1 CARD expected',exp(t1,'card'),49),('T1 CARD found',fnd(t1,'card'),49),
 ('T4 VFDB expected',exp(t4,'vfdb'),80),('T4 VFDB found',fnd(t4,'vfdb'),80),('T4 CARD expected',exp(t4,'card'),22),('T4 CARD found',fnd(t4,'card'),22),
 ('T1 VFDB miss 70/70',missed(t1,'vfdb',70,70),15),('T1 CARD miss 70/70',missed(t1,'card',70,70),0),('T4 VFDB miss 70/70',missed(t4,'vfdb',70,70),0),('T4 CARD miss 70/70',missed(t4,'card',70,70),0),
 ('T1 VFDB miss 50/70',missed(t1,'vfdb',50,70),108),('T1 CARD miss 50/70',missed(t1,'card',50,70),16),('T4 VFDB miss 50/70',missed(t4,'vfdb',50,70),18),('T4 CARD miss 50/70',missed(t4,'card',50,70),4),
 ('T1 VFDB loci',t1['vfdb']['retained_loci'],260),('T1 CARD loci',t1['card']['retained_loci'],53),('T4 VFDB loci',t4['vfdb']['retained_loci'],93),('T4 CARD loci',t4['card']['retained_loci'],24)]
for db,s,tag in (('vfdb',t1,'T1 VFDB'),('card',t1,'T1 CARD'),('vfdb',t4,'T4 VFDB'),('card',t4,'T4 CARD')):
    g=s[db]['loci_by_gene_tier']; exp_v={'T1 VFDB':(216,35,8,1),'T1 CARD':(49,3,1,0),'T4 VFDB':(80,9,4,0),'T4 CARD':(22,2,0,0)}[tag]
    got=(g.get('strict',0),g.get('broad',0),g.get('weak_or_none',0),g.get('no_annotated_gene',0))
    checks.append((tag+' loci tiers',got,exp_v))
checks+=[('T1 mask0 VFDB expected',exp(t1m,'vfdb'),220),('T1 mask0 VFDB found',fnd(t1m,'vfdb'),220),('T4 mask0 VFDB expected',exp(t4m,'vfdb'),81),('T4 mask0 VFDB found',fnd(t4m,'vfdb'),81),
 ('T1 mask0 CARD expected',exp(t1m,'card'),49),('T4 mask0 CARD expected',exp(t4m,'card'),22)]
rows=json.load(open('t4/work/t4_rows_all.json')); rm=json.load(open('t4/work/t4_rows_all_mask0.json'))
def g(rs,n): return [r for r in rs if r['db']=='VFDB' and r['name']==n][0]
checks+=[('clfA default tier',g(rows,'clfA')['protein_tier'],'weak'),('clfA mask0 tier',g(rm,'clfA')['protein_tier'],'strict'),('hld mask0 tier',g(rm,'hld')['protein_tier'],'weak'),
 ('T1 VFDB mask0 miss70/70',None,None)]
checks=checks[:-1]
bad=0
for n,a,b in checks:
    ok = a==b; bad+= (not ok); print('OK ' if ok else 'BAD',n,a,b)
print('T1 CARD outside-expected genes:',[e['genes'] for e in t1['card']['loci_outside_strict']]); print('T4 CARD outside:',[e['genes'] for e in t4['card']['loci_outside_strict']])
rm1=json.load(open('work/t1_rows_all_mask0.json'))
sel=[r for r in rm1 if r['db']=='VFDB' and r['protein_identity']!='' and float(r['protein_identity'])>=70 and float(r['protein_ref_coverage'])>=70]
print('T1 mask0 VFDB misses 70/70:',sum(r['status']!='found' for r in sel),'(text: 15)')
sel=[r for r in json.load(open('t4/work/t4_rows_all_mask0.json')) if r['db']=='VFDB' and r['protein_identity']!='' and float(r['protein_identity'])>=70 and float(r['protein_ref_coverage'])>=70]
print('T4 mask0 VFDB misses 70/70:',sum(r['status']!='found' for r in sel),'(text: 0)')
# hld lengths
import csv
hl=[r for r in csv.DictReader(open('t4/t4_recall_per_gene_mask0.csv')) if r['name']=='hld' and r['db']=='VFDB'][0]
print('hld',hl['start'],hl['end'],int(hl['end'])-int(hl['start'])+1,'nt ->',(int(hl['end'])-int(hl['start'])+1)//3-1,'aa; best hit',hl['best_protein_hit'],hl['protein_identity'],hl['protein_ref_coverage'])
print('BAD COUNT',bad)
