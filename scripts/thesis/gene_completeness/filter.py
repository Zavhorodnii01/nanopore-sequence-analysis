"""Filter saved blastn alignments with the pipeline's own hit_filtering.py (identity 70 %,
reference coverage 60 %, e-value 1e-10, locus de-duplication 0.5).

usage: filter.py <dir with PREFIX_vfdb.blast6 and PREFIX_card.blast6> <PREFIX>
Writes <dir>/filtered.json (raw rows, rows passing the numeric filters, retained loci).
"""
import sys, csv, json
from pathlib import Path
from types import SimpleNamespace as NS
import importlib.util
REPO = Path(__file__).resolve().parents[3]
# hit_filtering.py is loaded by file path (standard library only, works under python -I).
# It is byte-identical (SHA-256 f1004ed0...) to the file used for the thesis numbers.
spec = importlib.util.spec_from_file_location('hf', REPO / 'nanopore_pipeline/alignment/hit_filtering.py')
hf = importlib.util.module_from_spec(spec); sys.modules['hf'] = hf; spec.loader.exec_module(hf)
W, PFX = sys.argv[1], sys.argv[2]
cols = "qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen".split()
out = {}
for d in ('vfdb', 'card'):
    rows = []
    for i, line in enumerate(open(f'{W}/{PFX}_{d}.blast6')):
        v = line.rstrip('\n').split('\t'); r = dict(zip(cols, v))
        for k in ('pident','evalue','bitscore'): r[k] = float(r[k])
        for k in ('length','mismatch','gapopen','qstart','qend','sstart','send','qlen','slen'): r[k] = int(r[k])
        r['row'] = i; rows.append(NS(**r))
    kept = hf.filter_hits(rows, 70.0, 60.0, 1e-10)
    loci = hf.deduplicate_by_locus(kept, 0.5)
    print(d, 'raw', len(rows), 'numeric_pass', len(kept), 'retained_loci', len(loci))
    out[d] = {'raw': [vars(r) for r in rows], 'kept_rows': [r.row for r in kept], 'loci_rows': [r.row for r in loci]}
json.dump(out, open(f'{W}/filtered.json', 'w'))
