# Scripts

| Script | Purpose |
|---|---|
| `import_archive_results.py` | Load already-computed results from archived run databases into the application database. |
| `recompute_scores.py` | Recompute stored composite scores in place. |
| `thesis/` | Analysis scripts that generated the thesis tables and figures (see [thesis/README.md](thesis/README.md)). |

---

## `import_archive_results.py` — populate the web application from archived runs

The thesis evaluation runs were executed months ago. Their outputs are SQLite
databases written by this same pipeline, kept in the retired project folder
`~/PycharmProjects/biote` (read-only). This script copies samples, alignment
hits, classification rows and ground-truth evaluation rows out of those
archives so the web application can display them without re-running BLAST.

### Rebuilding the application database from scratch

```bash
python -m nanopore_pipeline.db.seed_references --reset
python scripts/import_archive_results.py --thesis
```

Seed the references **first**: hits are linked to reference entries by
accession at import time, and an empty reference table makes the script stop
rather than import unlinked hits. The seeder only replaces the two reference
tables; it leaves samples, hits and classifications untouched.

Preview without writing anything:

```bash
python scripts/import_archive_results.py --thesis --dry-run
```

To populate a database other than the default, set `NANOPORE_DB_URL` for both
commands. `data/demo.db` already carries the seeded references, so it needs
only the import:

```bash
NANOPORE_DB_URL="sqlite:///$(pwd)/data/demo.db" \
    python scripts/import_archive_results.py --thesis
```

`--thesis` loads the 16 runs the thesis reports, named by what was searched
(`THESIS_MANIFEST`). Load them into a database seeded with the **30 October 2026
snapshot** (VFDB 4,891 / CARD 6,059), the references those runs used:

| App entry | Source | Thesis table |
|---|---|---|
| T1, T4 complete genomes; T2, T3 Unicycler and Flye; T5 raw reads | Kaggle main evaluation, 31 Oct (`gene_recovery_ws11.db`) | tab:annotation, tab:gene_recovery |
| T5 Flye; T6 Unicycler; T6 Flye | Kaggle supplementary check, 6 Dec (`t5t6-settings-check-2026-12-06/check.db`) | tab:annotation |
| T2, T3 raw reads | corrected search, reads converted to FASTA, 8 Dec | tab:gene_recovery |
| Four non-pathogenic genomes | `scripts/search_genomes.py`, 13 Dec (`data/thesis_runs/background_genomes_ws11.db`) | tab:background |

On 13 Dec 2026 every entry reproduced every number its thesis row states.
Not loaded because the thesis does not report them: T5 Unicycler (failed),
T6 raw reads (never run), T7. The Kaggle T2/T3 raw-read rows (137, 301) are
not used: that run passed FASTQ files to BLAST unconverted.

`--all` loads the experiment runs (titration, gene recovery, ABRicate) instead.
The sections below that count Kaggle-derived samples describe an `--all` import.

Re-running is safe. A sample whose name is already present is skipped; pass
`--replace` to delete and reload it. Import one run at a time with
`--run KEY` (keys are listed by `--help` and defined in `ARCHIVE_RUNS`), or
point the script at any other pipeline-schema database:

```bash
python scripts/import_archive_results.py \
    --source /path/to/run.db --prefix "myrun_" \
    --run-label "my run" --run-date 2026-10-30
```

### What it does and does not do

* Source databases are opened **read-only** (`file:…?mode=ro`); the archive is
  never written to.
* **No value is invented.** Every column is copied from the source row, and a
  column with no source value stays `NULL`. The only text the script writes
  itself is the provenance line in `Sample.description` and the
  `archive_import` block added to `Sample.provenance`.
* Reference foreign keys are **not** copied. `alignment_hits.reference_id` and
  `amr_reference_id` are row ids of the *source* database and mean nothing in
  another one, so every hit is re-resolved against the freshly seeded tables
  through its BLAST subject id, falling back to the stable accession.
* A hit whose reference is missing from the seeded snapshot keeps its row and
  is still listed by the API as `reference_resolved: false`, but it cannot
  enter the recomputed category profile. The script counts these, prints them
  at the end of the run, writes a `CAVEAT:` line into the sample's
  `description` column and records `unresolved_hits` plus the accessions under
  `provenance.archive_import`.
  **Note:** the current frontend does not render either of those. It shows only
  `provenance.database`, `.accession`, `.organism`, `.platform`,
  `.retrieved_on` and `.citation`, and `description` is not returned by
  `/api/samples` or `/api/samples/{id}` at all. The caveat is therefore visible
  in the database and in the `/api/samples/{id}` JSON response, **not** on
  screen. Surfacing it in the UI would need a frontend change, which this
  script deliberately does not make.
* `staged_workflow` is never written into `provenance`: its presence switches
  on workflow gating in the API, which would hide an imported sample.

### Why the databases rather than the `*_classification.json` reports

`GET /api/samples/{id}/classification` recomputes the category profile **and**
the composite score from `alignment_hits` plus the sample's read statistics on
every request. The JSON reports carry neither the hits nor the read
statistics, so a sample imported from JSON alone would appear in the sidebar
with a risk badge but render an empty profile. The archived databases carry
the retained hits, which is what the application actually reads.

### Which runs are loaded, and their provenance

| Prefix | Run | Date | Notes |
|---|---|---|---|
| *(none)* | Baseline T1–T6, local re-run, 8 threads | 2026-12-06 | Names kept unprefixed so the saved HTML reports and assembly-decision files in `data/results/` resolve. |
| `k-titr-sakai_` | Kaggle phase-2 coverage titration, `sakai_real`, 4 cores | 2026-10-31 | |
| `k-titr-ecolisim_` | Kaggle phase-2 coverage titration, `ecoli_sim30x`, 4 cores | 2026-10-31 | Incomplete in the archive: stops at 5×. |
| `k-recov_` | Kaggle phase-2 gene recovery, 4 cores | 2026-10-31 | |
| `k-abr_` | Kaggle phase-2 ABRicate agreement inputs, 4 cores | 2026-10-31 | |
| `l-titr-sakai_` | Local coverage titration, `sakai_real` | 2026-10-16 | Baseline copies in the same database are excluded as duplicates. |
| `l-titr-ecolisim_` | Local coverage titration, `ecoli_sim30x` | 2026-10-16 | Incomplete in the archive: stops at 5×. |

> **The baseline samples are the 6 December 2026 local re-run, not the
> 30 October 2026 Kaggle run that the thesis tables cite.** The two differ
> slightly — the Kaggle T1 report lists 297 genes against 289 here. Do not
> screenshot application numbers into the thesis without checking which run
> they came from. The Kaggle baseline T1–T8 samples **cannot** be loaded at
> all: their only surviving outputs are classification JSON files, which carry
> no alignment hits, and `query_id`, `evalue`, `bitscore` and
> `alignment_length` are `NOT NULL` columns that no source value could fill.

### Known gap: the urease operon on Kaggle-derived samples

The phase-2 (Kaggle) run used a VFDB release of 4,891 records; this repository
seeds the frozen 4,595-record snapshot named in `config/settings.py`, and the
difference is recorded in the archive's `reference_delta.json`. The urease
operon (`ureA`–`ureG`, all VFDB category *Exoenzyme*) exists only in the newer
release — 14 accessions in all, seven in the Sakai allele numbering
(`VFG054909`–`VFG054968`) and seven in the MRSA numbering
(`VFG055231`–`VFG055333`), each set verified against the Kaggle T1 and T4
reports respectively.

As a result **479 hits across 28 Kaggle-derived samples** resolve to no
reference entry, and those samples show an *Exoenzyme* count **up to 7 lower**
than their own run reports (the shortfall is 7 on most samples but smaller
where the run itself detected only part of the operon, e.g. 12→9 on
`k-recov_gr_test5_mrsa_real_sra_reads`). Nothing else is affected: every other
category matches, and the risk band is unchanged on all 28.

Baseline T1–T6 and all local 16 October titration samples resolve completely
and match their stored rows, and the baseline additionally matches its archived
classification JSON, category for category.

### The composite score is recomputed, not archived

The score shown in the application is produced by the **current** code from the
archived hits; it is not a stored number from the original run. The 6 December
JSON reports contain no score at all, and the Kaggle reports contain a
different one — the Kaggle T1 report gives `risk_score 100` (unclamped 140,
saturated), whereas the application computes 85 for T1 from the 6 December
hits. Treat the on-screen score as "today's model applied to that run's hits",
and do not copy it into the thesis as a result of that run.
