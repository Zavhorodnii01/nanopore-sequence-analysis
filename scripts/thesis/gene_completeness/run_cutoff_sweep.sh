#!/bin/bash
# usage: run_cutoff_sweep.sh <analysis folder>   (the folder with raw/, work/, t4/ and sweep/)
# Evidence only, no BLAST: re-filters the saved alignments at 60-80 % identity.
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
cd "$1"
mkdir -p sweep
python3 -I "$HERE"/cutoff_sweep.py T1 raw work/t1_genes.json work/t1_rows_all.json sweep/T1_sweep > sweep/T1_sweep.txt
python3 -I "$HERE"/cutoff_sweep.py T1 raw work/t1_genes.json work/t1_rows_all_mask0.json sweep/T1_sweep_mask0 > sweep/T1_sweep_mask0.txt
python3 -I "$HERE"/cutoff_sweep.py T4 t4/raw t4/work/t4_genes.json t4/work/t4_rows_all.json sweep/T4_sweep > sweep/T4_sweep.txt
python3 -I "$HERE"/cutoff_sweep.py T4 t4/raw t4/work/t4_genes.json t4/work/t4_rows_all_mask0.json sweep/T4_sweep_mask0 > sweep/T4_sweep_mask0.txt
