# Nanopore Sequence Analysis

Research application for detecting the pathogenic potential of microbial Oxford Nanopore sequencing data. It aligns reads or assembled contigs against the Virulence Factor Database (VFDB) and the Comprehensive Antibiotic Resistance Database (CARD), summarises the hits per functional category and reports a composite risk score together with the caveats that limit it. The code was written for a diploma thesis on pathogenicity detection in clinical microbial Nanopore sequencing. It is a research tool and not a clinical decision aid.

The backend is a Python FastAPI service with a SQLite database. The frontend is a React and TypeScript application that the backend serves once it is built.

## What it does

1. **Add reads.** Upload a FASTA or FASTQ file (optionally gzip-compressed), or import a public Oxford Nanopore run from ENA by run accession.
2. **Staged workflow.** For a sample, the website creates a workflow that runs read statistics, then the assembly step, then the alignment step. The user can inspect the result of each step before starting the next one, or run all three at once. Each workflow writes a separate result sample, so earlier results are not overwritten. Workflow state is held in server memory and is lost when the server restarts.
3. **Assembly.** The assembler is `none` (search the input directly), `flye`, `unicycler` or `auto`. With `auto` the server estimates coverage from the read lengths and the stated genome size and picks the assembler. The cut-offs are provisional and every automatic decision is stored with its reason and the basis of the thresholds.
4. **Alignment.** `blastn` against VFDB, CARD or both, with an adjustable minimum identity (default 70 %) and gene coverage.
5. **Classification and report.** Gene hits are grouped into VFDB categories and CARD drug classes, a risk level and a composite score (capped at 100) are computed with their rationale, and an HTML and JSON report is written.
6. **ENA import.** Only public runs on the Oxford Nanopore platform with a single FASTQ file whose size and MD5 are stated by ENA are accepted by default. The download is checked against that size and MD5 before the sample is registered.

The REST interface is described in [docs/API_CONTRACT.md](docs/API_CONTRACT.md), including the staged workflow, the `assembler: "auto"` option and the ENA routes. Swagger documentation is served at `/docs` when the server runs.

## Requirements

* Python 3.10 or newer and Node.js 20 or newer.
* `blastn` (BLAST+) on the `PATH` for alignment. `flye` and `unicycler` are needed only for the assemblers of the same name. `GET /api/health` reports which tools were found.
* The reference data (VFDB and CARD FASTA files, CARD `aro.owl`) are not part of this repository. They are expected under `data/vfdb/` and `data/card/` (see `config/settings.py` for the exact file names and download URLs) and are loaded into the database with `python -m nanopore_pipeline.db.seed_references --reset`.

## Run locally

```sh
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt

# Build the frontend once. The backend then serves it at http://localhost:8000
cd frontend
npm ci
npm run build
cd ..

python main.py
```

The SQLite database is created under `data/` on first use. Samples, results and downloads are also written under `data/`, which is not tracked by git.

For frontend development, keep the backend running and start the Vite dev server in a second terminal. It listens on http://localhost:5173 and proxies `/api` to the backend.

```sh
cd frontend
npm run dev
```

The backend listens on `0.0.0.0:8000` by default (`API_HOST` and `API_PORT` in `config/settings.py`), so it is reachable from other machines on the same network. The application has no authentication and is meant for local use.

### Settings

Upload and import limits and the database location can be set with environment variables: `NANOPORE_DB_URL`, `NANOPORE_MAX_UPLOAD_BYTES`, `NANOPORE_ENA_MAX_DOWNLOAD_BYTES`, `NANOPORE_DISK_FREE_RESERVE_BYTES`, `NANOPORE_ENA_ALLOWED_PLATFORMS`, `NANOPORE_ENA_ALLOWED_FILE_HOSTS` and `NANOPORE_LOG_LEVEL`. All other thresholds are constants in `config/settings.py`.

## Tests and checks

```sh
python -m pytest nanopore_pipeline/tests

cd frontend
npm test              # Vitest
npm run typecheck     # tsc --noEmit
npm run lint          # ESLint
```

The tests use temporary files and mocked HTTP. They never contact ENA and do not need the reference databases or the alignment tools, although some tests are skipped when optional inputs, tools or model weights are missing.

## Protein language model experiment

`nanopore_pipeline/plm/` and the scripts `run_plm_experiment.py` and `run_plm_round2.py` hold an experiment that scores predicted proteins with protein language model embeddings (ESM) and a re-trained pLM4VF classifier, and compares the scores with the BLAST hits against VFDB. It is separate from the web application and is not imported by it. It needs the extra packages in `requirements-plm.txt` (PyTorch, fair-esm, Pyrodigal and several classifiers). The scripts under `kaggle/` run the GPU parts on Kaggle: `kaggle/plm_run.py` and `kaggle/round2/plm_round2.py` for the embeddings and `kaggle/phase2/run_phase2.py` for the second-phase evaluation. The Kaggle scripts expect their inputs in a Kaggle dataset and take their paths from the Kaggle environment. The repository contains no data, model weights or experiment outputs.

`kaggle/phase2/run_phase2.py` also imports `run_assembler_comparison`, `run_gene_recovery` and `run_abricate_check`, which are not part of this repository, so that script can be read here but not run from this repository alone.

## Repository layout

| Path | Content |
|---|---|
| `main.py`, `nanopore_pipeline/api/` | FastAPI application, REST routes, staged workflow, upload storage, ENA import |
| `nanopore_pipeline/pipeline/`, `pipeline_runner.py` | Pipeline steps and configuration |
| `nanopore_pipeline/alignment/`, `assembly/` | BLAST wrapper, hit filtering, Flye and Unicycler wrappers, assembler selection |
| `nanopore_pipeline/classifier/`, `reporter/` | Risk model and report generation |
| `nanopore_pipeline/plm/` | Protein language model experiment |
| `frontend/` | React and TypeScript web interface |
| `config/settings.py` | Paths, thresholds and limits |
| `docs/API_CONTRACT.md` | REST interface |
| `kaggle/` | Kaggle scripts of the pLM experiment |

## Licence

MIT. See [LICENSE](LICENSE).
