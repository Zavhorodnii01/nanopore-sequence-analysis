"""Cut every protein-coding gene and pseudogene of the T4 (MRSA252) RefSeq GFF out of the genome.

usage: t4_features.py <annotation.gff> <genome.fasta> <workdir>
Writes <workdir>/t4_gene_regions.fna and <workdir>/t4_genes.json.
"""
import sys, json, urllib.parse
gff, fasta, W = sys.argv[1:4]
seq = ''.join(l.strip() for l in open(fasta) if not l.startswith('>'))
comp = str.maketrans('ACGTacgtNn', 'TGCAtgcaNn')
def attrs(s): return {k: urllib.parse.unquote(v) for k, v in (x.split('=', 1) for x in s.split(';') if '=' in x)}
genes, prod = {}, {}
for line in open(gff):
    if line.startswith('#') or not line.strip(): continue
    f = line.rstrip('\n').split('\t')
    if len(f) < 9: continue
    a = attrs(f[8])
    if f[2] in ('gene', 'pseudogene') and (f[2] == 'pseudogene' or a.get('gene_biotype') == 'protein_coding'):
        genes[a['ID']] = dict(id=a['ID'], type=f[2], start=int(f[3]), end=int(f[4]), strand=f[6],
                              name=a.get('Name', ''), locus_tag=a.get('locus_tag', ''))
    elif f[2] == 'CDS' and 'Parent' in a:
        prod.setdefault(a['Parent'], a.get('product', ''))
out = []
with open(f'{W}/t4_gene_regions.fna', 'w') as fh:
    for g in genes.values():
        g['product'] = prod.get(g['id'], '')
        s = seq[g['start'] - 1:g['end']]
        if g['strand'] == '-': s = s.translate(comp)[::-1]
        fh.write(f">{g['id']}\n{s}\n"); out.append(g)
json.dump(out, open(f'{W}/t4_genes.json', 'w'))
print(len(seq), 'bp;', len(out), 'features:', sum(g['type']=='gene' for g in out), 'protein-coding genes,', sum(g['type']=='pseudogene' for g in out), 'pseudogenes')
