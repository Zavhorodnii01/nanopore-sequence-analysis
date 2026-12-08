"""Parse NCBI/DDBJ 5-column feature tables (.ft) and cut each gene's DNA from the FASTA.

usage: features.py <annotation_dir> <fasta> <workdir>
One unit = one protein-coding locus (CDS, including pseudogenes), counted once.
Chromosome: grouped by locus_tag. Plasmids (no locus_tag): gene+CDS with the same
location are one unit, a CDS without a gene feature is its own unit (id = protein_id
or replicon:start-end).  RNA genes (tRNA, rRNA, tmRNA), repeat_region and
misc_feature are not units.
"""
import sys, json, re, collections

ann_dir, fasta, W = sys.argv[1:4]
REPL = [('BA000007.3', 'chromosome'), ('AB011548.2', 'pOSAK1'), ('AB011549.2', 'pO157')]
seqs, n = {}, None
for l in open(fasta):
    if l.startswith('>'):
        n = l[1:].split()[0]; seqs[n] = []
    else:
        seqs[n].append(l.strip())
seqs = {k: ''.join(v).upper() for k, v in seqs.items()}
comp = str.maketrans('ACGTN', 'TGCAN')


def parse_ft(path):
    feats, cur = [], None
    for raw in open(path):
        line = raw.rstrip('\n')
        if not line.strip():
            continue
        if line.startswith('>Feature'):
            continue
        if line.startswith('\t\t\t'):
            f = line[3:].split('\t', 1)
            cur['q'].setdefault(f[0], []).append(f[1] if len(f) > 1 else '')
            continue
        f = line.split('\t')
        a = re.sub(r'[<>]', '', f[0]); b = re.sub(r'[<>]', '', f[1])
        partial = bool(re.search(r'[<>]', f[0] + f[1]))
        if len(f) >= 3 and f[2]:
            cur = dict(key=f[2], iv=[(int(a), int(b))], q={}, partial=partial)
            feats.append(cur)
        else:  # continuation interval of the previous feature
            cur['iv'].append((int(a), int(b)))
            cur['partial'] |= partial
    return feats


def extract(seq, ivs):
    out = []
    for a, b in ivs:
        if a <= b:
            out.append(seq[a - 1:b])
        else:
            out.append(seq[b - 1:a].translate(comp)[::-1])
    return ''.join(out)


def strand(ivs):
    return '-' if ivs[0][0] > ivs[0][1] else '+'


def span(ivs):
    pts = [x for iv in ivs for x in iv]
    return min(pts), max(pts)


units, notes = [], collections.Counter()
for acc, rname in REPL:
    feats = parse_ft(f'{ann_dir}/{acc}.ft')
    seq = seqs[acc]
    bykey = collections.Counter(f['key'] for f in feats)
    notes[f'{rname}: feature keys'] = dict(bykey)
    # In these tables locus_tag sits on the gene feature only; the CDS/RNA feature that follows
    # belongs to the most recent gene when its span lies inside the gene span and the gene is still
    # unclaimed.  A CDS that cannot be attached (plasmid CDS without a gene feature) is its own unit.
    groups = collections.OrderedDict(); last = None
    for f in feats:
        if f['key'] == 'gene':
            last = [f]; groups[('g', len(groups))] = last
        elif f['key'] in ('CDS', 'tRNA', 'rRNA', 'tmRNA', 'ncRNA'):
            if last is not None and len(last) == 1:
                gs, ge = span(last[0]['iv']); cs, ce = span(f['iv'])
                if gs <= cs and ce <= ge:
                    last.append(f); continue
            groups[('s', len(groups))] = [f]
    skipped_rna = gene_only = 0
    for gk, fs in groups.items():
        g = next((f for f in fs if f['key'] == 'gene'), None)
        c = next((f for f in fs if f['key'] == 'CDS'), None)
        if c is None:
            if any(f['key'] in ('tRNA', 'rRNA', 'tmRNA', 'ncRNA') for f in fs):
                skipped_rna += 1
            else:
                gene_only += 1
            continue
        loc = g or c
        lt = (g['q'].get('locus_tag', [''])[0] if g else '') or ''
        ivs = loc['iv']
        pseudo = any('pseudo' in f['q'] or 'pseudogene' in f['q'] for f in fs)
        name = (g['q'].get('gene', [''])[0] if g else '') or c['q'].get('gene', [''])[0]
        prod = (c['q'].get('product', [''])[0] or c['q'].get('prot_desc', [''])[0]
                or ' '.join(c['q'].get('note', [''])[:1]))
        pid = c['q'].get('protein_id', [''])[0].strip('|').split('|')[-1]
        locus = lt if lt else (pid or f'{acc}:{span(ivs)[0]}-{span(ivs)[1]}')
        dna = extract(seq, ivs)
        s, e = span(ivs)
        units.append(dict(id=locus, replicon=acc, replicon_name=rname, name=name, locus_tag=lt,
                          protein_id=pid, type='pseudogene' if pseudo else 'gene', intervals=ivs,
                          start=s, end=e, strand=strand(ivs), product=prod, dna_len=len(dna),
                          gene_cds_same_loc=(g is None or g['iv'] == c['iv']), partial=loc['partial'] or c['partial'],
                          multi_interval=len(ivs) > 1,
                          in_frame_len_ok=(len(extract(seq, c['iv'])) % 3 == 0), dna=dna))
    notes[f'{rname}: RNA-gene loci skipped'] = skipped_rna
    notes[f'{rname}: gene-only loci (no CDS, no RNA)'] = gene_only

ids = [u['id'] for u in units]
assert len(ids) == len(set(ids)), 'non-unique unit ids'
with open(f'{W}/t1_gene_regions.fna', 'w') as fh:
    for u in units:
        fh.write(f">{u['id']}\n{u['dna']}\n")
for u in units:
    del u['dna']
json.dump(units, open(f'{W}/t1_genes.json', 'w'))
json.dump(notes, open(f'{W}/t1_feature_parse_notes.json', 'w'), indent=1)
for acc, rname in REPL:
    us = [u for u in units if u['replicon'] == acc]
    print(rname, acc, len(seqs[acc]), 'bp:', len(us), 'units =', sum(u['type'] == 'gene' for u in us), 'genes +',
          sum(u['type'] == 'pseudogene' for u in us), 'pseudogenes;',
          'multi-interval', sum(u['multi_interval'] for u in us), '; partial', sum(u['partial'] for u in us),
          '; CDS len not %3', sum(not u['in_frame_len_ok'] for u in us),
          '; gene!=CDS loc', sum(not u['gene_cds_same_loc'] for u in us))
print(json.dumps({k: v for k, v in notes.items() if 'skipped' in k or 'gene-only' in k}))
print('total units', len(units))
