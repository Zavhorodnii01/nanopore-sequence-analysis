# Scripts behind the thesis tables and figures

This folder holds the analysis scripts that turned saved run outputs into thesis tables and
figures. The table below maps every results table and figure of the thesis to the code that
produced it, including code that lives elsewhere in this repository.

No sequence data or run output is stored in the repository. The only data files are two small
records that the thesis names: `sra_platform_counts_bacteria.csv` in this folder (the SRA counts
behind `fig:sra` and `tab:sra`, with the query in `sra_platform_counts_bacteria.query.txt`) and
`data/downloads/DRR198813/PROVENANCE.txt` (download date and MD5 check of dataset D1). Every script takes its input folders and output files as
arguments; none of them writes next to its inputs. Run them from the repository root with the
project's Python (3.10 or later). The scripts in `gene_completeness/` and `cutoff_scatter.py` use
the standard library only and can run under `python3 -I`.

## Which code ran where

- **The evaluation run (30–31 Oct 2026, Kaggle)** ran `kaggle/phase2/run_phase2.py` on a frozen
  copy of the project code (the "run bundle"), not on a commit. This version of the repository
  contains that code with later changes: the 100-point score, the 8× assembly cut-off, no
  assembler fallback, FASTQ-to-FASTA conversion before the search and the ABRicate key fix.
- **The two later Kaggle checks** (`kaggle/titration_crossing_check/`,
  `kaggle/t5t6_settings_check/`) also unpack the frozen run bundle. They document how those
  results were made; they do not run against this repository's code.
- **The scripts in this folder** read saved outputs only (no BLAST or assembly). Each one was
  re-run on the saved inputs before it was committed, and its output was byte-identical to the
  output used for the thesis.

## Thesis label → code

| Thesis label | What it shows | Code | Status |
|---|---|---|---|
| `tab:inputs` | the input datasets T1–T6 | none: see "Not scripted" below | no script |
| `tab:assembly`, `tab:annotation`, `tab:steps`, `tab:gradient`, `fig:runtime` | six-dataset baseline: assembly route, hits, genes, categories, timings | `kaggle/phase2/run_phase2.py` (`baseline()`), values read from its `baseline.json` | on main |
| `fig:t1_vfdb_report` | alignment-quality report of T1 | `nanopore_pipeline/reporter/visualisation.py`, written by the baseline run | on main |
| `tab:cmp` | Unicycler vs Flye on identical reads | `run_assembler_comparison.py` | on main |
| `tab:recall` | completeness of the reported genes against the GenBank annotation of T1 and T4 | `gene_completeness/` (see below) | added here |
| `tab:cutoff` | effect of the identity cut-off (60–80 %) | `gene_completeness/cutoff_sweep.py`, `run_cutoff_sweep.sh`, `make_cutoff_tex.py` | added here |
| `fig:cutoff_scatter` | where the thresholds cut (identity × reference coverage) | `cutoff_scatter.py` | added here |
| `tab:abricate_agreement` | pipeline vs ABRicate on T1 and T4 | `run_abricate_check.py` (run), `recompute_abricate_agreement.py` (corrected key, from saved outputs) | run on main, recompute added here |
| `tab:gene_recovery` | recovery by input type (reads, Unicycler, Flye) | `run_gene_recovery.py --word-size 11` | on main |
| `tab:titration_genes`, `tab:titration_assembly`, `fig:titration_recall` | real-Sakai coverage experiment | subsets made by `run_titration.py` (16 Oct); cells re-run by `kaggle/phase2/run_phase2.py` (`titration()`) | `run_titration.py` added here |
| `tab:titration_seeds` | 5×–8× repeated with three seeds | `kaggle/titration_crossing_check/` (run), `titration_seeds_table.py` (table) | added here |
| `tab:background` | four non-pathogenic genomes | `kaggle/phase2/run_phase2.py` (`baseline()`, T8 genomes); scores by `rescore_phase2.py` | rescore added here |
| composite scores of T1–T6 and the T6 Flye row | 100-point score | `rescore_phase2.py`; T6 Flye and T5 Flye-isolate inputs from `kaggle/t5t6_settings_check/` | added here |
| `tab:plm_test`, `tab:plm`, `fig:plm_tradeoff` | protein language model comparison | `nanopore_pipeline/plm/`, `run_plm_experiment.py`, `run_plm_round2.py`, `kaggle/plm_run.py`, `kaggle/round2/plm_round2.py`, `kaggle/phase2/run_phase2.py` (`plm_*`) | on main |

`fig:runtime`, `fig:titration_recall` and `fig:plm_tradeoff` are drawn in LaTeX from the values of
the tables named above; there is no separate plotting script. Background figures and tables
(`fig:sra`, `fig:timeline`, `fig:toy`, `tab:sra`, `tab:mge`, `tab:species_genomes`, `tab:db`,
`tab:tools`) come from the literature and public statistics, not from this software. Diagrams
(`fig:pipeline`, `fig:selector`, `fig:db_schema`, `fig:locus`) and web-application screenshots
(`fig:interface_example`, `fig:webapp_*`) are not analysis results.

## The scripts

### `rescore_phase2.py` — composite scores on the 100-point scale

Reads saved classification JSON files (read only) and recomputes score and band with the
current `risk_model`, in two independent ways that must agree (from the saved categories and drug
classes, and from the saved rationale lines). Exits with code 1 if a band changed or the two ways
disagree.

```bash
python scripts/thesis/rescore_phase2.py --out rescored.json \
    --extra <phase2>/remote/results/data/results/*_classification.json \
            <t5t6-check>/out/t6_flye_meta_classification.json
```

`--evidence <phase2>/review/phase2/evidence/baseline.json` rescores the completed samples of the
baseline file instead. Both inputs give the same scores.

### `recompute_abricate_agreement.py` — `tab:abricate_agreement`

Applies the corrected VFDB key of `run_abricate_check.py` to the saved phase-2 outputs. ABRicate
and BLAST are not run again. It first proves that its reconstruction of the ABRicate calls
reproduces every saved count, then compares the result with the numbers in the table.

```bash
python scripts/thesis/recompute_abricate_agreement.py --phase2 <phase2 folder> --out agreement.json
```

### `gene_completeness/` — `tab:recall` and `tab:cutoff`

Checks the reported genes of the two complete reference genomes (T1 *E. coli* O157:H7 Sakai,
T4 *S. aureus* MRSA252) against their GenBank annotation. The expected list is built
independently of the pipeline: each annotated gene is compared with the database proteins by
DIAMOND blastx. A gene is expected when its best protein hit has at least 80 % identity over at
least 80 % of the database protein. It is found when a retained locus of the same database
overlaps it by at least half of the shorter interval.

The analysis folder has this layout (the same folder is passed to every step):

```
raw/    T1_vfdb.blast6, T1_card.blast6               saved blastn alignments of the genome
        T1_genes_vs_{vfdb,card}_pro[_mask0].tsv       DIAMOND tables of the annotated genes
        T1_genes_vs_vfdb_nt_only.tsv                  megablast against the nucleotide-only VFDB entries
work/   written by features.py and recall.py
t4/raw, t4/work                                       the same for T4
sweep/  written by run_cutoff_sweep.sh
```

Steps (external tools first, then the scripts):

1. blastn of the genome against the VFDB set A nucleotide file and the CARD protein-homolog-model
   nucleotide file, as the pipeline runs it: `-word_size 11 -evalue 1e-10 -reward 1 -penalty -1 -gapopen 2 -gapextend 1
   -max_target_seqs 5000 -dust no`, 14-column `-outfmt "6 qseqid sseqid pident length mismatch
   gapopen qstart qend sstart send evalue bitscore qlen slen"`. Databases from the frozen
   reference snapshot, `makeblastdb` without `-parse_seqids`; VFDB headers re-encoded from
   Latin-1 to UTF-8 as in the run.
2. `filter.py raw T1` — the pipeline's own filters (identity 70 %, reference coverage 60 %,
   e-value 1e-10, locus de-duplication 0.5); writes `raw/filtered.json`. For T1 it gives the
   run's 260 VFDB and 53 CARD loci.
3. `features.py <annotation dir with BA000007.3.ft, AB011548.2.ft, AB011549.2.ft> <T1 genome.fasta> work`
   (NCBI 5-column feature tables) or `t4_features.py <MRSA252 .gff> <T4 genome.fasta> t4/work`.
4. DIAMOND 2.1.24 against the snapshot proteins (`diamond makedb --in <protein fasta> -d <db>`):
   `diamond blastx -d <db> -q work/t1_gene_regions.fna --ultra-sensitive --query-gencode 11
   -e 1e-10 -k 25 --outfmt 6 qseqid sseqid pident length qstart qend sstart send evalue bitscore
   qlen slen`, once with default masking (main result) and once with `--masking 0` (files with
   `_mask0`). The nucleotide-only VFDB entries: `blastn -task megablast -evalue 1e-10` with the
   same 12-column format.
5. `recall.py work raw <out> [_mask0]` and `checks.py work <out> [_mask0]`
   (`t4_recall.py`, `t4_checks.py` for T4).
6. `run_cutoff_sweep.sh <analysis folder>` — re-filters the saved alignments at 60, 65, 70, 75
   and 80 % identity (nothing else changes); then
   `make_cutoff_tex.py <analysis folder> cutoff.tex` writes Table `tab:cutoff` and its text after
   asserting every number.
7. `verify_e4_numbers.py <analysis folder>` checks every number of `tab:recall`; it prints
   `BAD COUNT 0` when all agree.

`filter.py` and `cutoff_sweep.py` load `nanopore_pipeline/alignment/hit_filtering.py` of this
repository. That file is byte-identical (SHA-256 `f1004ed0…`) to the one used for the thesis numbers.

### `cutoff_scatter.py` — `fig:cutoff_scatter`

Bins the saved T1 alignments (`raw/T1_vfdb.blast6`, `raw/T1_card.blast6`) by identity and
reference coverage and writes the TikZ `\fill` lines of the figure (3,010 hits, 755 retained at
70 % / 60 %).

```bash
python3 -I scripts/thesis/cutoff_scatter.py <analysis folder>/raw fills.tex
```

### `titration_seeds_table.py` — `tab:titration_seeds`

Merges the crossing-check cells with the seed-1 5× cells of the phase-2 titration and prints the
table and the coverage where Flye recall first exceeds raw-read recall.

```bash
python3 -I scripts/thesis/titration_seeds_table.py <crossing-check out folder> \
    <phase2>/remote/results/data/titration_phase2/sakai_real/results.json
```

### Elsewhere in the repository

- `run_titration.py` made the nested random read subsets of the real-Sakai titration
  (`subsample_to_coverages`, reads of at least 1,000 bp, seed 1). The evaluation run re-used
  these frozen subsets.
- `kaggle/titration_crossing_check/biote-titration-crossing-check.py`: the Kaggle kernel of the
  three-seed repetition (7 Dec 2026). It downloads DRR198813 from ENA, checks its MD5, subsamples
  with seeds 1–3 at 5×–8× and runs the reads, Unicycler and Flye arms with the frozen run bundle.
- `kaggle/t5t6_settings_check/`: the Kaggle kernel (`biote-t5-t6-settings-check.py`) and the
  script it runs (`run_check.py`, 6 Dec 2026). It searches and classifies three existing
  assemblies with the frozen run bundle: the T6 Unicycler assembly as a control, T5 with Flye in
  isolate mode (2.9 Mb, 1,000 bp reads) and T6 with Flye `--meta` (5 Mb, 1,000 bp reads). The
  control matched the baseline T6 classification in every field except the database row number
  (`sample_id`). The kernel did not exclude that field from its comparison, so its journal says
  `completed_validation_mismatch`.
- `scripts/recompute_scores.py` checks the stored score bands of an existing database after the
  change to the 100-point score.

## Not scripted

- **T2 and T3** were simulated with Badread locally in May 2026. The Badread command and
  parameters were not recorded. The simulator script found in the project used 50× and identity
  85–95 %, which contradicts the files (about 11.7× and 98.6 % identity), so it is not included.
- **T5** is the first 5,000 reads of ENA run ERR16664341 in file order, and **T6** joins
  2,500 reads of ERR16664341 (the first 2,500 of T5) with 2,500 reads of DRR198813. The commands
  that cut these subsets were not saved. `docs/DATA_PROVENANCE.md` describes every input file.

## Re-running the evaluation with this version

The default of `PipelineConfig.require_assembly_success` is now `True`, as on the website: a
failed assembly stops the run before the search, and no other assembler is started. Running the
evaluation (`kaggle/phase2/run_phase2.py`) with this version of the code therefore marks T5 as
failed after Unicycler fails at about 2× coverage. The thesis reports T5 from Flye in isolate mode (`kaggle/t5t6_settings_check/`).
`run_gene_recovery.py` now converts FASTQ input to FASTA before the search, so it gives the
corrected T2 and T3 raw-read rows of `tab:gene_recovery`.
